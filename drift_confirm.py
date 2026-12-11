"""PREREG_drift.md: selection vs environment for the drift (step 2).
  python drift_confirm.py check : code check on the s5 sample (seed 11, 200,000 configurations); no verdict
  python drift_confirm.py run   : judged run, seed 20261215, 1,000,000 configurations (chunks of 100,000)
Per orbit, every good-entrance run (frozen G of PREREG_fate.md, word start lastv - 8) reaching length 22 and
starting at t <= T + 50 is recorded: A_birth, l_end (failure length or 114), and at the run start (t = lastv + 1,
before that step's read) the number of visited cells and of visited black cells in the 11 x 11 box centred on the ant.
"""
import json, os, sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables, member

CAP = 160; NCH = 256; SEED = 20261215; M_RUN = 1_000_000; CHUNK = 100_000; RAW = "drift_confirm_raw"
EDGES = [1000, 1500, 2000, 2500, 3000, 4000, 6000]; COH = [1000, 2000, 3000, 4000, 6000, 10**9]


@njit(cache=True)
def one(cfg, T, legal, good, G, g, lastt, runs, nr, acap):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; a_birth = 0; slot = -1
    vis = 0; blk = 0
    mask = np.uint64((1 << 30) - 1)
    for t in range(T + 300):
        if t == lastv + 1:
            a_birth = area; slot = -1; vis = -1; blk = -1
            if t <= T + 50:
                vis = 0; blk = 0
                for dy in range(-5, 6):
                    for dx in range(-5, 6):
                        if lastt[o + y + dy, o + x + dx] >= 0:
                            vis += 1; blk += g[o + y + dy, o + x + dx]
        if t == T: acap[0] = area
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0: area += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21:
                code = np.int64((h >> np.uint64(1)) & mask)
                if member(code, good) and lastv + 1 <= T + 50:
                    if nr[0] < CAP:
                        slot = nr[0]; runs[slot, 0] = a_birth; runs[slot, 1] = -1
                        runs[slot, 2] = vis; runs[slot, 3] = blk
                    nr[0] += 1
            if not ill and l == 113 and slot >= 0 and runs[slot, 1] < 0:
                runs[slot, 1] = 114
            if ill:
                if slot >= 0 and runs[slot, 1] < 0: runs[slot, 1] = l
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40: acap[1] = 1; return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, G, runs, nr, acap):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, G, g, lastt, runs[i], nr[i], acap[i])


def simulate(cf, Ts, good, legal):
    M = cf.size
    runs = np.full((M, CAP, 4), -2, np.int32); nr = np.zeros((M, 1), np.int64); acap = np.zeros((M, 2), np.int64)
    batch(cf, Ts, legal, good, 1024, runs, nr, acap)
    return dict(runs=runs, nr=nr[:, 0], acap=acap)


def summarize(z, fam, nboot=1000, seed=1):
    runs = z["runs"]; acap = z["acap"][:, 0]; M = runs.shape[0]
    oi, si = np.nonzero(runs[:, :, 0] != -2)
    R = runs[oi, si].astype(np.int64)
    A = R[:, 0].astype(float); L = R[:, 1]; vis = R[:, 2]; blk = R[:, 3]
    gap = acap[oi] - A; bins = np.digitize(A, EDGES) - 1; inS = (bins >= 0) & (bins < 6)
    fu, finv = np.unique(fam, return_inverse=True); F = fu.size
    rng = np.random.default_rng(seed)
    W = [np.ones(F)] + [np.bincount(rng.integers(0, F, F), minlength=F).astype(float) for _ in range(nboot)]
    q = lambda v: [float(np.quantile(v, .025)), float(np.quantile(v, .975))]

    def design(m, yv):
        """per-family sufficient statistics for the pooled and within-orbit slopes"""
        x = np.log(A[m]); y = yv.astype(float); g = oi[m]; fr = finv[g]
        c = np.bincount(g, minlength=M); k = c[g] >= 2
        xw = x - (np.bincount(g, x, M) / np.maximum(c, 1))[g]; yw = y - (np.bincount(g, y, M) / np.maximum(c, 1))[g]
        st = np.zeros((F, 7))
        for j, v in enumerate((np.ones_like(x), x, y, x * x, x * y)): st[:, j] = np.bincount(fr, v, F)
        st[:, 5] = np.bincount(fr[k], (xw * yw)[k], F); st[:, 6] = np.bincount(fr[k], (xw * xw)[k], F)
        return st, int(m.sum()), int(np.unique(g[k]).size)

    def est(st, w):
        n, sx, sy, sxx, sxy, wxy, wxx = w @ st
        bp = (sxy - sx * sy / n) / (sxx - sx * sx / n); bw = wxy / wxx
        return bp, bw, bw / bp

    def analysis(G0, thr, boot):
        m = inS & (gap >= G0); y = (L[m] < thr)
        st, n, no = design(m, y)
        E = np.array([est(st, w) for w in (W if boot else W[:1])])
        out = dict(gap_min=G0, thr=thr, n_runs=n, orbits_ge2=no, reached114=int((m & (L == 114)).sum()),
                   b_pool=float(E[0, 0]), b_within=float(E[0, 1]), rho=float(E[0, 2]),
                   P_e_by_bin=[float(y[bins[m] == b].mean()) for b in range(6)],
                   n_by_bin=[int((bins[m] == b).sum()) for b in range(6)])
        if boot:
            out.update(b_pool_ci=q(E[1:, 0]), b_within_ci=q(E[1:, 1]), rho_ci=q(E[1:, 2]))
        return out

    res = {"totals": dict(orbits=int(M), good_runs_22=int(len(A)), in_1000_6000=int(inS.sum()),
                          reached114=int((L == 114).sum()), unfinished=int((L < 0).sum()),
                          overflow=int((z["nr"] > CAP).sum()), edge=int(z["acap"][:, 1].sum()),
                          max_runs=int(z["nr"].max()))}
    main = analysis(1000, 30, True)
    bp, bw = main["b_pool_ci"], main["b_within_ci"]; rc = main["rho_ci"]
    if bp[0] <= 0 <= bp[1]: verdict = "判定不能"
    elif bw[0] > 0 and rc[0] > 0.5: verdict = "環境"
    elif rc[1] < 0.5: verdict = "選別"
    else: verdict = "決められない"
    main["verdict"] = verdict; res["main"] = main
    res["robust"] = [analysis(G0, thr, True) for G0, thr in ((500, 30), (2000, 30), (1000, 26), (1000, 40))]
    # failure depth (failed runs only), report only
    fd = []
    for G0 in (200, 500, 1000, 2000):
        m = inS & (gap >= G0) & (L < 114)
        st, n, no = design(m, L[m]); e = est(st, W[0])
        fd.append(dict(gap_min=G0, n=n, b_pool=float(e[0]), b_within=float(e[1]), ratio=float(e[2])))
    res["failure_depth"] = fd
    early = (L >= 0) & (L < 30)
    m = inS & (gap >= 1000)
    res["cohort_x_bin"] = {f"{COH[c]}-{COH[c+1]}": [
        (float(early[mm].mean()), int(mm.sum())) if mm.sum() >= 100 else None
        for mm in (m & (bins == b) & (acap[oi] >= COH[c]) & (acap[oi] < COH[c + 1]) for b in range(6))]
        for c in range(len(COH) - 1)}
    res["gapband_x_bin"] = {f"{lo}-{hi}": [
        (float(early[mm].mean()), int(mm.sum())) if mm.sum() >= 100 else None
        for mm in (inS & (bins == b) & (gap >= lo) & (gap < hi) for b in range(6))]
        for lo, hi in ((0, 200), (200, 500), (500, 1000), (1000, 2000), (2000, 10**9))}
    res["gapband"] = [dict(gap=f"{lo}-{hi}", n=int(mm.sum()), P_e=float(early[mm].mean()), reached114=int((mm & (L == 114)).sum()))
                      for lo, hi in ((0, 25), (25, 50), (50, 100), (100, 200), (200, 500), (500, 1000), (1000, 2000), (2000, 10**9))
                      for mm in [inS & (gap >= lo) & (gap < hi)]]
    # survival curves by bin (all good runs reaching 22 with A_birth in [1000, 6000))
    ells = np.arange(22, 115)
    S = np.array([[(L[inS & (bins == b)] >= l).mean() for l in ells] for b in range(6)])
    dl = np.log(S[5]) - np.log(S[0])
    res["survival"] = dict(S_by_bin_at=[{int(l): float(S[b][l - 22]) for l in (30, 50, 70, 90, 100, 114)} for b in range(6)],
                           logS6_minus_logS1_total=float(dl[-1]), at_30=float(dl[8]), share_by_30=float(dl[8] / dl[-1]))
    # environment covariates (report only), on S (gap >= 1000)
    m = inS & (gap >= 1000) & (vis >= 0)
    fv = vis[m] / 121.0; fb = np.where(vis[m] > 0, blk[m] / np.maximum(vis[m], 1), np.nan); e = early[m].astype(float); g = oi[m]
    def corr(a, b, within):
        ok = ~np.isnan(a) & ~np.isnan(b); a = a[ok]; b = b[ok]; gg = g[ok]
        if within:
            c = np.bincount(gg, minlength=M); k = c[gg] >= 2
            a = (a - (np.bincount(gg, a, M) / np.maximum(c, 1))[gg])[k]; b = (b - (np.bincount(gg, b, M) / np.maximum(c, 1))[gg])[k]
        else:
            a = a - a.mean(); b = b - b.mean()
        return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
    res["covariates"] = dict(
        visited_frac_by_bin=[float(fv[bins[m] == b].mean()) for b in range(6)],
        black_frac_by_bin=[float(np.nanmean(fb[bins[m] == b])) for b in range(6)],
        corr_e_visited=dict(pooled=corr(e, fv, False), within=corr(e, fv, True)),
        corr_e_black=dict(pooled=corr(e, fb, False), within=corr(e, fb, True)),
        corr_logA_visited=dict(pooled=corr(np.log(A[m]), fv, False), within=corr(np.log(A[m]), fv, True)),
        corr_logA_black=dict(pooled=corr(np.log(A[m]), fb, False), within=corr(np.log(A[m]), fb, True)))
    return res


def check():
    legal, good, bad, known = tables()
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    t0 = time.time(); z = simulate(cf, T[cf], good, legal); print(f"simulated {cf.size} in {time.time() - t0:.0f}s", flush=True)
    res = summarize(z, np.load("family_n5.npy")[cf], nboot=200)
    print("expected (exploratory): good_runs_22 597816, S 17667, b_pool 0.076, b_within 0.067, rho 0.874")
    print(json.dumps(res["totals"])); print(json.dumps(res["main"]))
    json.dump(res, open("drift_confirm_check.json", "w", encoding="utf-8"), indent=1)


def sample():
    T = np.load("trans_n5.npy").astype(np.int64); fam_all = np.load("family_n5.npy")
    old3 = np.concatenate([np.load("attempts_200000.npz")["cfg"], np.load("area_sample_n5.npy")[0],
                           np.load("attempts_heterogeneity.npz")["cfg"]]).astype(np.int64)
    b3 = np.zeros(fam_all.max() + 1, np.bool_); b3[fam_all[old3]] = True
    s13 = np.random.default_rng(20261214).choice(np.nonzero(~b3[fam_all])[0], 1_000_000, replace=False)  # §13 sample, as in fate_confirm.run
    badf = b3.copy(); badf[fam_all[s13]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    return T, fam_all, cf, cand, badf, s13


def run(n_chunks=None):
    legal, good, bad, known = tables()
    T, fam_all, cf, cand, badf, s13 = sample()
    k0 = "fate_confirm_raw_v2_0.npz"
    if os.path.exists(k0): assert np.array_equal(np.load(k0)["cfg"], s13[:CHUNK]), "s13 sample not reproduced"
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}", flush=True)
    nck = M_RUN // CHUNK
    for k in range(nck if n_chunks is None else n_chunks):
        fn = f"{RAW}_{k}.npz"
        if os.path.exists(fn): continue
        c = cf[k * CHUNK:(k + 1) * CHUNK]; t0 = time.time()
        z = simulate(c, T[c], good, legal)
        np.savez_compressed(fn + ".tmp.npz", cfg=c, **z); os.replace(fn + ".tmp.npz", fn)
        print(f"chunk {k}: {time.time() - t0:.0f}s, edge {int(z['acap'][:, 1].sum())}, overflow {int((z['nr'] > CAP).sum())}", flush=True)
    if n_chunks is not None: return
    parts = [np.load(f"{RAW}_{k}.npz") for k in range(nck)]
    z = {k: np.concatenate([p[k] for p in parts]) for k in ("runs", "nr", "acap")}
    assert np.array_equal(np.concatenate([p["cfg"] for p in parts]), cf)
    res = summarize(z, fam_all[cf], nboot=1000)
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("drift_confirm_results.json", "w", encoding="utf-8"), indent=1)
    print(json.dumps(res["totals"])); print(json.dumps(res["main"]))


if __name__ == "__main__":
    if sys.argv[1] == "run" and len(sys.argv) > 2: run(int(sys.argv[2]))   # partial run, for the kill/resume test
    else: {"check": check, "run": run}[sys.argv[1]]()
