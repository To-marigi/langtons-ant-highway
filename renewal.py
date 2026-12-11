"""Renewal-model prediction test (PREREG_renewal.md).
Simulation (same dynamics, segment labels, chaos clock and A_c as density_sweep.py) records, per realization:
  A_c on the tau grid, P-epoch first-visit counts per fine k bin, P length, and the epoch structure on the
  chaos clock (start tau of each B epoch, tau of return to the old cloud or -1).
Fresh curve a(k) from the P epochs of an independent sample; models M_cont, M0, M1 evaluated per realization
of the judged sample on its own epoch structure.
Usage: python renewal.py [N_judged] [N_fresh]
"""
import sys, json, time, os
import numpy as np
from numba import njit, prange
from carryover import fbin, pooled_rp, NF, fit

G = 16384; O = G // 2; EDGE = 8000
P = 104; TAU_MAX = 100_000; TOT_CAP = 1_000_000; MARGIN = 210
GRID = np.unique(np.round(np.logspace(1, 5, 60)).astype(np.int64))
EPCAP = 1024
QS = [0.001, 0.002, 0.003, 0.01, 0.03]
SEED_J = 20261210; SEED_F = 20261211
GW = 0.749


@njit(cache=True)
def run_one(q, seed, g, fvg, rd, nv, fvs, xs, ys, hs, hw, grid, Ac_out, pfine, eps, epr, stats, tot_cap):
    np.random.seed(seed)
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0
    mnx = 0; mxx = 0; mny = 0; mxy = 0
    m = P - 1; poseok = False; closed_hw = 0; edge = 0; u = 0; last_closed_end = 0
    while u < tot_cap:
        xs[u] = x; ys[u] = y; hs[u] = d
        f = fvg[O + y, O + x]; c = g[O + y, O + x]
        if f == 0:
            f = u + 1; fvg[O + y, O + x] = f
            c = 1 if np.random.random() < q else 0
            nv[u] = 1
        else:
            nv[u] = 0
        fvs[u] = f - 1; rd[u] = c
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
                    closed_hw += u - a; last_closed_end = u
                m = u; poseok = False
        u += 1
        hwp = closed_hw
        if u - m - 1 >= P and poseok:
            a = m - (P - 1)
            if a < last_closed_end: a = last_closed_end
            hwp += u - a
        if u - hwp >= TAU_MAX + MARGIN and u >= TAU_MAX:
            break
    T = u
    capped = 1 if (T >= tot_cap and edge == 0) else 0
    for i in range(T): hw[i] = 0
    mm = P - 1; pk = False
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
            mm = i; pk = False
    # pass on the chaos clock
    tau = 0; Ac = 0; k1 = 0
    nep = 0; inhw = False; seen_hw = False; a_last = -1; returned = False; plen = 0
    for i in range(T):
        if tau >= TAU_MAX: break
        if hw[i] == 1:
            if not inhw:
                inhw = True; a_last = i
            continue
        if inhw:
            inhw = False; seen_hw = True; returned = False
            if nep < EPCAP:
                eps[nep] = tau; epr[nep] = -1
            nep += 1
        if seen_hw:
            if (not returned) and fvs[i] < a_last:
                returned = True
                if nep - 1 < EPCAP: epr[nep - 1] = tau
        else:
            fb = fbin(i)
            pfine[fb, 0] += 1; pfine[fb, 1] += nv[i]
            plen += 1
        tau += 1; Ac += nv[i]
        while k1 < grid.size and grid[k1] == tau:
            Ac_out[k1] = Ac; k1 += 1
    stats[0] = T; stats[1] = edge; stats[2] = capped; stats[3] = nep
    stats[4] = 1 if k1 == grid.size else 0; stats[5] = plen
    for yy in range(mny - 1, mxy + 2):
        for xx in range(mnx - 1, mxx + 2):
            g[O + yy, O + xx] = 0; fvg[O + yy, O + xx] = 0
    return 0


@njit(parallel=True, cache=True)
def batch(q, seeds, nthr, grid, Ac, pfine, eps, epr, stats, tot_cap):
    n = seeds.size
    per = (n + nthr - 1) // nthr
    for th in prange(nthr):
        g = np.zeros((G, G), np.uint8); fvg = np.zeros((G, G), np.int32)
        rd = np.zeros(tot_cap + 1, np.uint8); nv = np.zeros(tot_cap + 1, np.uint8)
        fvs = np.zeros(tot_cap + 1, np.int32)
        xs = np.zeros(tot_cap + 1, np.int32); ys = np.zeros(tot_cap + 1, np.int32)
        hs = np.zeros(tot_cap + 1, np.uint8); hw = np.zeros(tot_cap + 1, np.uint8)
        for i in range(th * per, min(n, (th + 1) * per)):
            run_one(q, seeds[i], g, fvg, rd, nv, fvs, xs, ys, hs, hw, grid, Ac[i], pfine[i], eps[i], epr[i], stats[i], tot_cap)


# ---------------- fresh curve a(k) ----------------
def build_a(pf_sum, plens):
    """Returns (tab, kmax, c, g). tab[k] = a(k) for integer k = 0..kmax+1."""
    rp = pooled_rp(pf_sum)
    srt = np.sort(plens)[::-1]
    kmax = int(srt[199]) if srt.size >= 200 else int(srt[-1])
    kmax = max(kmax, 20)
    j = np.arange(kmax + 1)
    fb = np.minimum(np.floor(np.log10(j + 1.0) * 10.0).astype(np.int64), NF - 1)
    r = rp[fb]
    r = np.where(np.isnan(r), 0.0, r)
    tab = np.concatenate([[0.0], np.cumsum(r)])        # tab[k] = sum_{j<k} r(j), k = 0..kmax+1
    kb = np.unique(np.round(10 ** (np.arange(NF + 1) / 10.0) - 1).astype(np.int64))
    kb = kb[(kb >= kmax / 10) & (kb <= kmax) & (kb >= 1)]
    g = float(np.polyfit(np.log(kb), np.log(tab[kb]), 1)[0]) if kb.size >= 2 else float("nan")
    c = tab[kmax] / kmax ** g if g == g else float("nan")
    return tab, kmax, c, g


@njit(cache=True)
def a_eval(xv, tab, kmax, c, g):
    if xv <= 0: return 0.0
    if xv <= kmax:
        i = int(xv); fr = xv - i
        if i >= kmax: return tab[kmax]
        return tab[i] + (tab[i + 1] - tab[i]) * fr
    return c * xv ** g


@njit(cache=True)
def a_inv(A, tab, kmax, c, g):
    if A <= 0: return 0.0
    if A <= tab[kmax]:
        lo = 0; hi = kmax          # smallest i with tab[i] >= A
        while lo < hi:
            mid = (lo + hi) // 2
            if tab[mid] >= A: hi = mid
            else: lo = mid + 1
        i = lo
        if i == 0: return 0.0
        dt = tab[i] - tab[i - 1]
        return (i - 1) + (A - tab[i - 1]) / dt if dt > 0 else float(i)
    return (A / c) ** (1.0 / g)


@njit(cache=True)
def ext_inc(x0, x1, tab, kmax, c, g):
    if x1 <= kmax: return 0.0
    lo = x0 if x0 > kmax else float(kmax)
    return a_eval(x1, tab, kmax, c, g) - a_eval(lo, tab, kmax, c, g)


@njit(cache=True)
def predict_one(eps, epr, nep, grid, tab, kmax, c, g, out, ext):
    # out[0]=M_cont, out[1]=M0, out[2]=M1 on the grid; ext[0] = extrapolated increment of M1 up to TAU_MAX
    ne = min(nep, EPCAP) + 1
    for k in range(grid.size):
        out[0, k] = a_eval(float(grid[k]), tab, kmax, c, g)
    F0 = 0.0; F1 = 0.0; e1 = 0.0
    kg = 0
    for i in range(ne):
        if i == 0:
            s = 0; r = 0
        else:
            s = eps[i - 1]; r = epr[i - 1]
        end = eps[i] if i + 1 < ne else TAU_MAX
        if end > TAU_MAX: end = TAU_MAX
        # M1 quantities for this epoch
        if r >= 0:
            Ar = F1 + a_eval(float(r - s), tab, kmax, c, g)
            keff = a_inv(Ar, tab, kmax, c, g)
        else:
            Ar = 0.0; keff = 0.0
        while kg < grid.size and grid[kg] <= end:
            tg = grid[kg]
            out[1, kg] = F0 + a_eval(float(tg - s), tab, kmax, c, g)
            if r < 0 or tg <= r:
                out[2, kg] = F1 + a_eval(float(tg - s), tab, kmax, c, g)
            else:
                out[2, kg] = a_eval(keff + tg - r, tab, kmax, c, g)
            kg += 1
        # extrapolated increments and frozen totals at the epoch end
        if r < 0 or end <= r:
            e1 += ext_inc(0.0, float(end - s), tab, kmax, c, g)
            F1n = F1 + a_eval(float(end - s), tab, kmax, c, g)
        else:
            e1 += ext_inc(0.0, float(r - s), tab, kmax, c, g)
            e1 += ext_inc(keff, keff + end - r, tab, kmax, c, g)
            F1n = a_eval(keff + end - r, tab, kmax, c, g)
        F0 = F0 + a_eval(float(end - s), tab, kmax, c, g)
        F1 = F1n
        if end >= TAU_MAX: break
    ext[0] = e1


@njit(parallel=True, cache=True)
def predict_all(idx, eps, epr, nep, grid, tab, kmax, c, g, out, ext):
    for t in prange(idx.size):
        i = idx[t]
        predict_one(eps[i], epr[i], nep[i], grid, tab, kmax, c, g, out[t], ext[t])


def evaluate(jidx, fidx, J, Fr):
    Ac, eps, epr, nep = J
    pf, pl = Fr
    tab, kmax, c, g = build_a(pf[fidx].sum(0), pl[fidx])
    if not (g > 0):
        return None
    out = np.zeros((jidx.size, 3, GRID.size)); ext = np.zeros((jidx.size, 1))
    predict_all(jidx.astype(np.int64), eps, epr, nep, GRID, tab, kmax, c, g, out, ext)
    t = GRID.astype(float)
    A = Ac[jidx].mean(0).astype(float); M = out.mean(0)
    win = (t >= 1e3) & (t <= 1e5)
    res = dict(gamma_c=fit(t, A, 1e3, 1e5), kmax=kmax, g=g, c=c)
    for j, name in enumerate(("Mcont", "M0", "M1")):
        res["gamma_" + name] = fit(t, M[j], 1e3, 1e5)
        dev = np.log(M[j][win]) - np.log(A[win])
        res["dev_" + name] = dev
        res["maxabsdev_" + name] = float(np.abs(dev).max())
    res["ext_share_M1"] = float(ext.mean() / M[2][-1])
    return res


def ci(a):
    a = np.asarray(a, float)
    return [round(float(np.nanquantile(a, .025)), 4), round(float(np.nanquantile(a, .975)), 4)]


if __name__ == "__main__":
    NJ = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    NFr = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    NB = int(os.environ.get("RENEWAL_BOOT", "1000"))
    outf = os.environ.get("RENEWAL_OUT", "renewal_results.jsonl")
    nthr = int(os.environ.get("NUMBA_NUM_THREADS", "8"))
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            r = json.loads(l); done.add((r["NJ"], r["NF"], r["q"]))
    mj = np.random.default_rng(SEED_J); mf = np.random.default_rng(SEED_F)
    sj = {q: mj.integers(1, 2**31 - 1, NJ).astype(np.int64) for q in QS}
    sf = {q: mf.integers(1, 2**31 - 1, NFr).astype(np.int64) for q in QS}
    rng = np.random.default_rng(3)
    t = GRID.astype(float)
    for q in QS:
        if (NJ, NFr, q) in done:
            print(f"q={q} already done, skipping", flush=True); continue
        t0 = time.time()
        def sim(seeds):
            n = seeds.size
            Ac = np.zeros((n, GRID.size), np.int64); pf = np.zeros((n, NF, 2), np.int64)
            eps = np.zeros((n, EPCAP), np.int64); epr = np.full((n, EPCAP), -1, np.int64)
            st = np.zeros((n, 6), np.int64)
            batch(q, seeds, nthr, GRID, Ac, pf, eps, epr, st, TOT_CAP)
            return Ac, pf, eps, epr, st
        AcJ, _, epsJ, eprJ, stJ = sim(sj[q])
        _, pfF, _, _, stF = sim(sf[q])
        okJ = np.nonzero((stJ[:, 1] == 0) & (stJ[:, 2] == 0) & (stJ[:, 4] == 1))[0]
        okF = np.nonzero((stF[:, 1] == 0) & (stF[:, 2] == 0))[0]
        J = (AcJ, epsJ, eprJ, stJ[:, 3].copy()); Fr = (pfF, stF[:, 5].copy())
        R = evaluate(okJ, okF, J, Fr)
        res = dict(q=q, NJ=NJ, NF=NFr, edge_J=int(stJ[:, 1].sum()), capped_J=int(stJ[:, 2].sum()),
                   short_J=int(((stJ[:, 1] == 0) & (stJ[:, 2] == 0) & (stJ[:, 4] == 0)).sum()),
                   edge_F=int(stF[:, 1].sum()), capped_F=int(stF[:, 2].sum()), used_J=int(okJ.size), used_F=int(okF.size),
                   epoch_overflow=int((stJ[:, 3] > EPCAP).sum()), mean_B_epochs=float(stJ[okJ, 3].mean()),
                   returned_frac=float((eprJ[okJ] >= 0).sum() / max(1, np.minimum(stJ[okJ, 3], EPCAP).sum())))
        if R is None:
            res["verdict_note"] = "g <= 0: undetermined"
        else:
            for k in ("gamma_c", "gamma_Mcont", "gamma_M0", "gamma_M1", "maxabsdev_Mcont", "maxabsdev_M0", "maxabsdev_M1",
                      "ext_share_M1", "kmax", "g", "c"):
                res[k] = round(float(R[k]), 4) if k != "kmax" else int(R[k])
            for nm in ("Mcont", "M0", "M1"):
                res["dev_" + nm] = np.round(R["dev_" + nm], 4).tolist()
            res["tau_win"] = t[(t >= 1e3) & (t <= 1e5)].astype(int).tolist()
            bs = []
            for _ in range(NB):
                bj = okJ[rng.integers(0, okJ.size, okJ.size)]; bf = okF[rng.integers(0, okF.size, okF.size)]
                b = evaluate(bj, bf, J, Fr)
                if b is not None: bs.append(b)
            res["boot_n"] = len(bs)
            for k in ("gamma_c", "gamma_Mcont", "gamma_M0", "gamma_M1", "maxabsdev_M1", "ext_share_M1", "g"):
                res[k + "_CI95"] = ci([b[k] for b in bs])
            res["dgamma_M1_CI95"] = ci([b["gamma_M1"] - b["gamma_c"] for b in bs])
            res["dgamma_Mcont_CI95"] = ci([b["gamma_Mcont"] - b["gamma_c"] for b in bs])
            dg1 = res["gamma_M1"] - res["gamma_c"]; dgc = res["gamma_Mcont"] - res["gamma_c"]
            res["R2_counts"] = bool(abs(dgc) > 0.05)
            res["R1_holds"] = bool(abs(dg1) <= 0.02 and res["maxabsdev_M1"] <= 0.05)
        res["seconds"] = round(time.time() - t0, 1)
        print(json.dumps({k: res.get(k) for k in ("q", "used_J", "used_F", "kmax", "g", "gamma_c", "gamma_Mcont", "gamma_M0",
                                                   "gamma_M1", "maxabsdev_M1", "ext_share_M1", "R1_holds", "R2_counts", "seconds")}), flush=True)
        with open(outf, "a") as f:
            f.write(json.dumps(res) + "\n")
