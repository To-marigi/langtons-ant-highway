"""Background-density sweep (PREREG_density.md).
Ant on an i.i.d. background, each cell black with probability q (colour drawn on first visit).
Highway segments: between consecutive read mismatches m < e (mismatch: r_u != r_{u-104}, u >= 104),
if e - m - 1 >= 104 and at some t in (m, e) h_t == h_{t-104} and p_t - p_{t-104} in {(+-2,+-2)},
the segment is [m - 103, e) (s-103 convention). An unfinished last segment is closed at the end.
Chaos clock tau = number of steps not in any segment. A_c(tau) counts first visits made at chaos steps
(cells first visited during a highway segment are marked visited but not counted).
Each realization runs until tau reaches 1e5 (checked online with a 210-step safety margin, labels then
finalized), capped at 1e6 total steps. Grid reused per thread and cleared over the visited bbox.
Results appended per q to density_results.jsonl (resume: finished q are skipped).
Usage: python density_sweep.py [N] [q ...]
"""
import sys, json, time, os
import numpy as np
from numba import njit, prange

G = 16384; O = G // 2; EDGE = 8000
P = 104; TAU_MAX = 100_000; TOT_CAP = 1_000_000; MARGIN = 210
GRID = np.unique(np.round(np.logspace(1, 5, 60)).astype(np.int64))
SEGCAP = 512


@njit(cache=True)
def run_one(q, seed, g, rd, nv, xs, ys, hs, hw, grid, Ac_out, A_out, segl, stats, tot_cap):
    # g: uint8 grid, bit0 = colour (1 black), bit1 = visited
    np.random.seed(seed)
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0
    mnx = 0; mxx = 0; mny = 0; mxy = 0
    m = P - 1          # last mismatch (virtual, so a fully periodic start gives segment start 0)
    poseok = False
    closed_hw = 0      # highway steps in closed segments (union counted later exactly)
    nseg = 0
    edge = 0
    u = 0
    open_start = -1
    last_closed_end = 0
    while u < tot_cap:
        xs[u] = x; ys[u] = y; hs[u] = d
        c = g[O + y, O + x]
        if (c & 2) == 0:
            c = 2 | (1 if np.random.random() < q else 0)
            nv[u] = 1
        else:
            nv[u] = 0
        col = c & 1
        rd[u] = col
        d = (d + 1) & 3 if col == 0 else (d + 3) & 3
        g[O + y, O + x] = c ^ 1
        x += DX[d]; y += DY[d]
        if x < mnx: mnx = x
        if x > mxx: mxx = x
        if y < mny: mny = y
        if y > mxy: mxy = y
        if abs(x) >= EDGE or abs(y) >= EDGE:
            edge = 1; u += 1; break
        if u >= P:
            # pose condition at time u (pose before step u): compare with u-104
            if hs[u] == hs[u - P] and abs(xs[u] - xs[u - P]) == 2 and abs(ys[u] - ys[u - P]) == 2:
                poseok = True
            if rd[u] != rd[u - P]:
                if u - m - 1 >= P and poseok:
                    a = m - (P - 1)
                    if a < last_closed_end: a = last_closed_end
                    closed_hw += u - a; last_closed_end = u
                    if nseg < SEGCAP: segl[nseg] = u - (m - (P - 1))
                    nseg += 1
                m = u; poseok = False
        u += 1
        # provisional tau
        hwp = closed_hw
        if u - m - 1 >= P and poseok:
            a = m - (P - 1)
            if a < last_closed_end: a = last_closed_end
            hwp += u - a
        if u - hwp >= TAU_MAX + MARGIN and u >= TAU_MAX:
            break
    T = u
    capped = 1 if (T >= tot_cap and edge == 0) else 0
    # close an unfinished qualifying segment
    if T - m - 1 >= P and poseok:
        if nseg < SEGCAP: segl[nseg] = T - (m - (P - 1))
        nseg += 1
    # final labels: recompute segments exactly from the stored reads/poses
    for i in range(T): hw[i] = 0
    mm = P - 1; pk = False
    for i in range(P, T + 1):
        endnow = (i == T)
        if not endnow:
            if hs[i] == hs[i - P] and abs(xs[i] - xs[i - P]) == 2 and abs(ys[i] - ys[i - P]) == 2:
                pk = True
            mis = rd[i] != rd[i - P]
        else:
            mis = True
        if mis:
            if i - mm - 1 >= P and pk:
                for j in range(max(0, mm - (P - 1)), i): hw[j] = 1
            mm = i; pk = False
    # second pass: A_c(tau), A(t), highway fraction in t < 1e5
    tau = 0; Ac = 0; A = 0; k1 = 0; k2 = 0; hwfrac = 0
    for i in range(T):
        if nv[i]: A += 1
        if hw[i] == 0:
            tau += 1
            if nv[i]: Ac += 1
            while k1 < grid.size and grid[k1] == tau:
                Ac_out[k1] = Ac; k1 += 1
        elif i < TAU_MAX:
            hwfrac += 1
        while k2 < grid.size and grid[k2] == i + 1:
            A_out[k2] = A; k2 += 1
    stats[0] = T; stats[1] = edge; stats[2] = capped; stats[3] = nseg
    stats[4] = hwfrac; stats[5] = k1  # k1 == grid.size iff tau reached 1e5
    # clear the grid over the visited bbox
    for yy in range(mny - 1, mxy + 2):
        for xx in range(mnx - 1, mxx + 2):
            g[O + yy, O + xx] = 0
    return 0


@njit(parallel=True, cache=True)
def batch(q, seeds, nthr, grid, Ac_out, A_out, segl, stats, tot_cap):
    n = seeds.size
    per = (n + nthr - 1) // nthr
    for th in prange(nthr):
        g = np.zeros((G, G), np.uint8)
        rd = np.zeros(tot_cap + 1, np.uint8); nv = np.zeros(tot_cap + 1, np.uint8)
        xs = np.zeros(tot_cap + 1, np.int32); ys = np.zeros(tot_cap + 1, np.int32)
        hs = np.zeros(tot_cap + 1, np.uint8); hw = np.zeros(tot_cap + 1, np.uint8)
        for i in range(th * per, min(n, (th + 1) * per)):
            run_one(q, seeds[i], g, rd, nv, xs, ys, hs, hw, grid, Ac_out[i], A_out[i], segl[i], stats[i], tot_cap)


def fit(t, A, lo, hi):
    msk = (t >= lo) & (t <= hi)
    return float(np.polyfit(np.log(t[msk]), np.log(A[msk]), 1)[0])


def analyse(q, Ac, A, segl, stats, rng):
    t = GRID.astype(float)
    T, edge, capped, nseg, hwf, k1 = stats.T
    full = (edge == 0) & (capped == 0) & (k1 == GRID.size)
    out = dict(q=q, N=int(len(T)), edge=int(edge.sum()), capped=int(capped.sum()), used=int(full.sum()),
               tau_short_uncapped=int(((edge == 0) & (capped == 0) & (k1 != GRID.size)).sum()),
               total_steps_median=int(np.median(T)), total_steps_max=int(T.max()))
    if full.sum() >= 10:
        Am = Ac[full].mean(0).astype(float)
        out["gamma_c"] = round(fit(t, Am, 1e3, 1e5), 4)
        bs = [fit(t, Ac[full][rng.integers(0, full.sum(), full.sum())].mean(0).astype(float), 1e3, 1e5) for _ in range(1000)]
        out["gamma_c_CI95"] = [round(float(np.quantile(bs, .025)), 4), round(float(np.quantile(bs, .975)), 4)]
        out["gamma_c_local"] = {f"[1e{a},1e{a+1}]": round(fit(t, Am, 10**a, 10**(a + 1)), 4) for a in (1, 2, 3, 4)}
        out["Ac_mean_at"] = {int(v): float(w) for v, w in zip(GRID[::10], Am[::10])}
    ok = edge == 0
    Au = A[ok].mean(0).astype(float)
    out["gamma_realtime"] = round(fit(t, Au, 1e3, 1e5), 4)
    bs = [fit(t, A[ok][rng.integers(0, ok.sum(), ok.sum())].mean(0).astype(float), 1e3, 1e5) for _ in range(1000)]
    out["gamma_realtime_CI95"] = [round(float(np.quantile(bs, .025)), 4), round(float(np.quantile(bs, .975)), 4)]
    out["gamma_realtime_local"] = {f"[1e{a},1e{a+1}]": round(fit(t, Au, 10**a, 10**(a + 1)), 4) for a in (1, 2, 3, 4)}
    out["highway_fraction_t_lt_1e5_mean"] = float((hwf[ok] / 1e5).mean())
    out["segments_per_realization_mean"] = float(nseg[ok].mean())
    L = np.concatenate([segl[i][:min(nseg[i], SEGCAP)] for i in np.nonzero(ok)[0]]) if ok.any() else np.array([])
    if L.size:
        out["segment_length_median_p90_max"] = [int(np.median(L)), int(np.quantile(L, .9)), int(L.max())]
    return out


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    qs = [float(a) for a in sys.argv[2:]] or [0.003, 0.01, 0.03, 0.1, 0.25, 0.5]
    outf = os.environ.get("DENSITY_OUT", "density_results.jsonl")
    nthr = int(os.environ.get("NUMBA_NUM_THREADS", "8"))
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            done.add(json.loads(l)["q"])
    master = np.random.default_rng(20261208)
    seeds_all = {q: master.integers(1, 2**31 - 1, N).astype(np.int64) for q in [0.003, 0.01, 0.03, 0.1, 0.25, 0.5]}
    rng = np.random.default_rng(1)
    if "control" not in done:
        # q = 0, one run to t = 1e4 (all-white ant enters the highway at 9,978)
        tc = 10_000
        Ac = np.zeros((1, GRID.size), np.int64); A = np.zeros((1, GRID.size), np.int64)
        segl = np.zeros((1, SEGCAP), np.int64); stats = np.zeros((1, 6), np.int64)
        batch(0.0, np.array([1], np.int64), 1, GRID, Ac, A, segl, stats, tc)
        t = GRID.astype(float); a = A[0].astype(float)
        res = dict(q="control", gamma_white=round(fit(t, a, 1e3, 9e3), 4),
                   local_1e2_1e3=round(fit(t, a, 1e2, 1e3), 4), A_at_9e3=int(a[np.searchsorted(GRID, 9000, 'right') - 1]),
                   first_segment_start=int(10_000 - segl[0, 0]) if stats[0, 3] else None, nseg=int(stats[0, 3]))
        print(json.dumps(res), flush=True)
        with open(outf, "a") as f:
            f.write(json.dumps(res) + "\n")
    for q in qs:
        if q in done:
            print(f"q={q} already done, skipping", flush=True); continue
        seeds = seeds_all.get(q, master.integers(1, 2**31 - 1, N).astype(np.int64))[:N]
        n = len(seeds)
        Ac = np.zeros((n, GRID.size), np.int64); A = np.zeros((n, GRID.size), np.int64)
        segl = np.zeros((n, SEGCAP), np.int64); stats = np.zeros((n, 6), np.int64)
        t0 = time.time()
        batch(q, seeds, nthr, GRID, Ac, A, segl, stats, TOT_CAP)
        res = analyse(q, Ac, A, segl, stats, rng); res["seconds"] = round(time.time() - t0, 1)
        print(json.dumps(res), flush=True)
        with open(outf, "a") as f:
            f.write(json.dumps(res) + "\n")
