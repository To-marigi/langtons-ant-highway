"""Carryover decomposition (PREREG_carryover.md).
Same dynamics, segment labels, chaos clock and A_c as density_sweep.py. Chaos steps are classified as
P (before the first highway segment, k = u) or B (after a segment [a, e), k = u - e), and B steps as
before / after return (return = the ant has stood, since e, on a cell first visited before a).
All classification statistics use chaos steps with tau <= 1e5 (and highway steps before that point).
Counterfactual clocks tau'(K), A'_c(K): B steps with k < K are treated like highway steps.
Usage: python carryover.py [N] [seed]      (seed 20261209 = judged run, 20261208 = code check)
"""
import sys, json, time, os
import numpy as np
from numba import njit, prange

G = 16384; O = G // 2; EDGE = 8000
P = 104; TAU_MAX = 100_000; TOT_CAP = 1_000_000; MARGIN = 210
GRID = np.unique(np.round(np.logspace(1, 5, 60)).astype(np.int64))
SEGCAP = 512
KS = np.array([0, 208, 1040], np.int64)
CEDGE = np.array([0, 26, 104, 208, 1000, 10000], np.int64)  # coarse k bins (last open)
NF = 60
GW = 0.749


@njit(cache=True)
def cbin(k):
    b = 0
    for j in range(1, 6):
        if k >= CEDGE[j]: b = j
    return b


@njit(cache=True)
def fbin(k):
    b = int(np.floor(np.log10(k + 1.0) * 10.0))
    return min(b, NF - 1)


@njit(cache=True)
def run_one(q, seed, g, fvg, rd, nv, fvs, xs, ys, hs, hw, grid, ks,
            Acp, cell, pfine, bfine, Csum, hwst, retk, stats, tot_cap):
    np.random.seed(seed)
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0
    mnx = 0; mxx = 0; mny = 0; mxy = 0
    m = P - 1; poseok = False; closed_hw = 0; nseg_c = 0; edge = 0; u = 0; last_closed_end = 0
    KMAX = ks[ks.size - 1]
    while u < tot_cap:
        xs[u] = x; ys[u] = y; hs[u] = d
        f = fvg[O + y, O + x]
        c = g[O + y, O + x]
        if f == 0:
            f = u + 1; fvg[O + y, O + x] = f
            c = 1 if np.random.random() < q else 0
            nv[u] = 1
        else:
            nv[u] = 0
        fvs[u] = f - 1
        rd[u] = c
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[O + y, O + x] = c ^ 1
        x += DX[d]; y += DY[d]
        if x < mnx: mnx = x
        if x > mxx: mxx = x
        if y < mny: mny = y
        if y > mxy: mxy = y
        if abs(x) >= EDGE or abs(y) >= EDGE:
            edge = 1; u += 1; break
        if u >= P:
            if hs[u] == hs[u - P] and abs(xs[u] - xs[u - P]) == 2 and abs(ys[u] - ys[u - P]) == 2:
                poseok = True
            if rd[u] != rd[u - P]:
                if u - m - 1 >= P and poseok:
                    a = m - (P - 1)
                    if a < last_closed_end: a = last_closed_end
                    closed_hw += u - a; last_closed_end = u; nseg_c += 1
                m = u; poseok = False
        u += 1
        hwp = closed_hw
        if u - m - 1 >= P and poseok:
            a = m - (P - 1)
            if a < last_closed_end: a = last_closed_end
            hwp += u - a
        if u >= TAU_MAX and u - hwp - KMAX * (nseg_c + 1) >= TAU_MAX + MARGIN:
            break
    T = u
    capped = 1 if (T >= tot_cap and edge == 0) else 0
    # final labels (same as density_sweep.py)
    for i in range(T): hw[i] = 0
    mm = P - 1; pk = False; nseg = 0
    for i in range(P, T + 1):
        if i < T:
            if hs[i] == hs[i - P] and abs(xs[i] - xs[i - P]) == 2 and abs(ys[i] - ys[i - P]) == 2:
                pk = True
            mis = rd[i] != rd[i - P]
        else:
            mis = True
        if mis:
            if i - mm - 1 >= P and pk:
                for j in range(max(0, mm - (P - 1)), i): hw[j] = 1
                nseg += 1
            mm = i; pk = False
    # pass: classification (tau <= 1e5), counterfactual clocks
    tau = 0; Ac = 0
    nk = ks.size
    taup = np.zeros(nk, np.int64); Acpv = np.zeros(nk, np.int64); kp = np.zeros(nk, np.int64)
    seen_hw = False; a_last = -1; e_last = -1; returned = False; inhw = False; seg_i = -1
    for i in range(T):
        if hw[i] == 1:
            if not inhw:
                inhw = True; a_last = i; seg_i += 1
                if seg_i < SEGCAP: retk[seg_i] = -2   # -2: B interval not (yet) entered within window
            if tau <= TAU_MAX:
                hwst[0] += 1; hwst[1] += nv[i]
            continue
        if inhw:
            inhw = False; e_last = i; returned = False; seen_hw = True
            if seg_i < SEGCAP and tau < TAU_MAX: retk[seg_i] = -1
        # chaos step
        if seen_hw:
            k = i - e_last
            if (not returned) and fvs[i] < a_last:
                returned = True
                if seg_i < SEGCAP and tau < TAU_MAX: retk[seg_i] = k
            cls = 2 if returned else 1
        else:
            k = i; cls = 0
        if tau < TAU_MAX:
            cb = cbin(k)
            cell[cls, cb, 0] += 1
            cell[cls, cb, 1] += nv[i]
            if i >= P:
                cell[cls, cb, 2] += 1
                if rd[i] == rd[i - P]: cell[cls, cb, 3] += 1
            fb = fbin(k)
            if cls == 0:
                pfine[fb, 0] += 1; pfine[fb, 1] += nv[i]
            elif cls == 1:
                bfine[cb, fb] += 1
                Csum[cb] += GW * max(Ac, 1) / max(tau, 1)
        tau += 1; Ac += nv[i]
        for j in range(nk):
            if cls != 0 and k < ks[j]:
                continue
            taup[j] += 1; Acpv[j] += nv[i]
            while kp[j] < grid.size and grid[kp[j]] == taup[j]:
                Acp[j, kp[j]] = Acpv[j]; kp[j] += 1
    stats[0] = T; stats[1] = edge; stats[2] = capped; stats[3] = nseg
    full = 1
    for j in range(nk):
        if kp[j] < grid.size: full = 0
    stats[4] = full
    for yy in range(mny - 1, mxy + 2):
        for xx in range(mnx - 1, mxx + 2):
            g[O + yy, O + xx] = 0; fvg[O + yy, O + xx] = 0
    return 0


@njit(parallel=True, cache=True)
def batch(q, seeds, nthr, grid, ks, Acp, cell, pfine, bfine, Csum, hwst, retk, stats, tot_cap):
    n = seeds.size
    per = (n + nthr - 1) // nthr
    for th in prange(nthr):
        g = np.zeros((G, G), np.uint8); fvg = np.zeros((G, G), np.int32)
        rd = np.zeros(tot_cap + 1, np.uint8); nv = np.zeros(tot_cap + 1, np.uint8)
        fvs = np.zeros(tot_cap + 1, np.int32)
        xs = np.zeros(tot_cap + 1, np.int32); ys = np.zeros(tot_cap + 1, np.int32)
        hs = np.zeros(tot_cap + 1, np.uint8); hw = np.zeros(tot_cap + 1, np.uint8)
        for i in range(th * per, min(n, (th + 1) * per)):
            run_one(q, seeds[i], g, fvg, rd, nv, fvs, xs, ys, hs, hw, grid, ks,
                    Acp[i], cell[i], pfine[i], bfine[i], Csum[i], hwst[i], retk[i], stats[i], tot_cap)


def fit(t, A, lo, hi):
    msk = (t >= lo) & (t <= hi)
    return float(np.polyfit(np.log(t[msk]), np.log(A[msk]), 1)[0])


def pooled_rp(pf):
    """P rate per fine bin; bins with < 100 steps merged with neighbours (rightwards, then leftwards)."""
    s = pf[:, 0].astype(float); v = pf[:, 1].astype(float)
    rate = np.full(NF, np.nan); i = 0
    groups = []
    while i < NF:
        j = i; ss = s[i]; vv = v[i]
        while ss < 100 and j + 1 < NF:
            j += 1; ss += s[j]; vv += v[j]
        groups.append([i, j, ss, vv]); i = j + 1
    if len(groups) > 1 and groups[-1][2] < 100:
        a = groups.pop(); groups[-1][1] = a[1]; groups[-1][2] += a[2]; groups[-1][3] += a[3]
    for i0, j0, ss, vv in groups:
        if ss > 0: rate[i0:j0 + 1] = vv / ss
    return rate


def summarize(idx, D):
    Acp, cell, pfine, bfine, Csum, hwst = D
    t = GRID.astype(float)
    out = {}
    A = Acp[idx].mean(0).astype(float)
    g = [fit(t, A[j], 1e3, 1e5) for j in range(len(KS))]
    out["gamma_c"] = g[0]; out["gamma_c_K208"] = g[1]; out["gamma_c_K1040"] = g[2]
    out["f_T_208"] = (g[0] - g[1]) / (g[0] - GW); out["f_T_1040"] = (g[0] - g[2]) / (g[0] - GW)
    C = cell[idx].sum(0).astype(float)            # (3 cls, 6 cb, 4)
    with np.errstate(invalid="ignore", divide="ignore"):
        out["rate"] = C[:, :, 1] / C[:, :, 0]
        out["match"] = C[:, :, 3] / C[:, :, 2]
    out["steps"] = C[:, :, 0]
    out["nreal"] = (cell[idx][:, :, :, 0] > 0).sum(0)
    rp = pooled_rp(pfine[idx].sum(0))
    bf = bfine[idx].sum(0).astype(float)          # (6 cb, NF)
    F = np.nansum(bf * rp[None, :], axis=1)
    Cc = Csum[idx].sum(0)
    Ob = C[1, :, 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        out["lambda"] = (Ob - Cc) / (F - Cc)
    out["F"] = F; out["Cexp"] = Cc; out["O"] = Ob
    # P-cell support for the F reference in each coarse bin
    pf = pfine[idx].sum(0)
    h = hwst[idx].sum(0)
    out["r_H"] = h[1] / h[0] if h[0] else float("nan")
    # match over B k<208 (both return states) vs P k<208
    Bm = C[1:, :3, 3].sum(); Bn = C[1:, :3, 2].sum(); Pm = C[0, :3, 3].sum(); Pn = C[0, :3, 2].sum()
    out["match_B_k<208"] = Bm / Bn if Bn else float("nan")
    out["match_P_k<208"] = Pm / Pn if Pn else float("nan")
    out["match_excess"] = out["match_B_k<208"] - out["match_P_k<208"]
    tot_s = C[:, :, 0].sum(); tot_v = C[:, :, 1].sum()
    out["share_steps"] = C[:, :, 0] / tot_s; out["share_visits"] = C[:, :, 1] / tot_v
    return out


def ci(vals):
    a = np.array(vals, float)
    return [float(np.nanquantile(a, .025, axis=0)), float(np.nanquantile(a, .975, axis=0))] if a.ndim == 1 else \
        [np.nanquantile(a, .025, axis=0).tolist(), np.nanquantile(a, .975, axis=0).tolist()]


def r4(x):
    return np.round(np.asarray(x, float), 4).tolist()


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    seed0 = int(sys.argv[2]) if len(sys.argv) > 2 else 20261209
    outf = os.environ.get("CARRY_OUT", "carryover_results.jsonl")
    nthr = int(os.environ.get("NUMBA_NUM_THREADS", "8"))
    qorder = [0.003, 0.01, 0.03, 0.1, 0.25, 0.5] if seed0 == 20261208 else [0.003, 0.01, 0.03]
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            r = json.loads(l); done.add((r["seed"], r["N"], r["q"]))
    master = np.random.default_rng(seed0)
    seeds_all = {q: master.integers(1, 2**31 - 1, N).astype(np.int64) for q in qorder}
    rng = np.random.default_rng(2)
    for q in [0.003, 0.01, 0.03]:
        if (seed0, N, q) in done:
            print(f"seed={seed0} q={q} already done, skipping", flush=True); continue
        seeds = seeds_all[q]; n = len(seeds)
        Acp = np.zeros((n, len(KS), GRID.size), np.int64)
        cell = np.zeros((n, 3, 6, 4), np.int64); pfine = np.zeros((n, NF, 2), np.int64)
        bfine = np.zeros((n, 6, NF), np.int64); Csum = np.zeros((n, 6)); hwst = np.zeros((n, 2), np.int64)
        retk = np.full((n, SEGCAP), -3, np.int64); stats = np.zeros((n, 5), np.int64)
        t0 = time.time()
        batch(q, seeds, nthr, GRID, KS, Acp, cell, pfine, bfine, Csum, hwst, retk, stats, TOT_CAP)
        T, edge, capped, nseg, full = stats.T
        use = np.nonzero((edge == 0) & (capped == 0) & (full == 1))[0]
        D = (Acp, cell, pfine, bfine, Csum, hwst)
        S = summarize(use, D)
        bs = [summarize(use[rng.integers(0, use.size, use.size)], D) for _ in range(1000)]
        res = dict(seed=seed0, N=n, q=q, edge=int(edge.sum()), capped=int(capped.sum()),
                   tau_prime_short=int(((edge == 0) & (capped == 0) & (full == 0)).sum()), used=int(use.size),
                   total_steps_max=int(T.max()), seconds=round(time.time() - t0, 1))
        for key in ("gamma_c", "gamma_c_K208", "gamma_c_K1040", "f_T_208", "f_T_1040", "r_H",
                    "match_B_k<208", "match_P_k<208", "match_excess"):
            res[key] = round(float(S[key]), 4); res[key + "_CI95"] = r4(ci([b[key] for b in bs]))
        for key in ("rate", "match", "share_steps", "share_visits"):
            res[key] = r4(S[key])
        res["rate_CI95"] = r4(ci([b["rate"] for b in bs]))
        res["lambda"] = r4(S["lambda"]); res["lambda_CI95"] = r4(ci([b["lambda"] for b in bs]))
        res["O_F_C"] = [r4(S["O"]), r4(S["F"]), r4(S["Cexp"])]
        res["steps"] = S["steps"].astype(int).tolist(); res["nreal"] = S["nreal"].astype(int).tolist()
        Pfine_steps = pfine[use].sum(0)[:, 0]
        res["P_steps_coarse"] = [int(S["steps"][0, j]) for j in range(6)]
        rk = retk[use]
        ent = rk[rk >= -1]
        res["B_intervals"] = int(ent.size); res["B_returned_frac"] = round(float((ent >= 0).mean()), 4) if ent.size else None
        if (ent >= 0).any():
            res["return_k_median_p90"] = [int(np.median(ent[ent >= 0])), int(np.quantile(ent[ent >= 0], .9))]
        print(json.dumps({k: res[k] for k in ("seed", "q", "used", "gamma_c", "gamma_c_K208", "f_T_208",
                                               "match_excess", "lambda", "seconds")}), flush=True)
        with open(outf, "a") as f:
            f.write(json.dumps(res) + "\n")
