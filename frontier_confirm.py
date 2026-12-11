"""PREREG_frontier.md: frontier intervals and fresh-ahead attempts.
  python frontier_confirm.py check [L] : code check on the s5 sample (seed 11, 200,000 configurations); no verdict
                                         (with L: compute at most L missing chunks and stop, for the kill / resume test)
  python frontier_confirm.py sample    : reproduce the judged sample and check the family exclusion (no simulation)
  python frontier_confirm.py run [L]   : judged run, seed SEED, M_RUN configurations in chunks of CS
Recorder: explore_frontier.py (= direction_confirm.py's target runs and columns 0-15, plus interval / d_BB / d_ray
columns). Class C: target runs whose highway path cell p + 2v (two cells ahead along the highway direction v from the
ant's position p right after the rel-22 read) has never been visited, i.e. d_ray_hole <= 1 (row column 22).
Intervals: extensions of the visited bounding box (initial 5x5 box included); intervals that start while a target run
born earlier is in progress (birth < t <= end of that run) are merged into the interval of that run's birth.
"""
import json, os, sys, time
import numpy as np
from numba import njit
from explore_frontier import simulate

SEED = 20261220; M_RUN = 2_000_000; CS = 100_000; SUB = 20_000; RAW = "frontier_confirm_raw"
DELTA = 0.01; BINS = [1000, 1500, 2000, 3000, 6000]
# row columns (col 0 = cfg, then the recorder's columns shifted by one)
C_ENT, C_A, C_LEND, C_COS = 1, 2, 3, 6; C_IVB, C_DBB, C_KBOX, C_KEX, C_KHOLE, C_TEND, C_TB = 17, 19, 20, 21, 22, 23, 24


@njit(cache=True)
def groups(niv, ivt, iva, orb, ostart, ocount, ivb, tb, te, isC, edge):
    """Per orbit: merge intervals; emit merged groups and raw intervals that are at risk with A_start >= 1000."""
    M = niv.size; cap = 0
    for i in range(M): cap += min(niv[i], ivt.shape[1])
    G = np.zeros((cap, 6), np.int64); Rw = np.zeros((cap, 3), np.int64); ng = 0; nr = 0
    for i in range(M):
        if edge[i]: continue
        n = min(niv[i], ivt.shape[1]); grp = np.arange(n)
        r0 = ostart[i]; r1 = r0 + ocount[i]
        for r in range(r0, r1):
            tend = te[r] if te[r] >= 0 else (1 << 60)
            for k in range(ivb[r] + 1, n):
                if ivt[i, k] > tb[r] and ivt[i, k] <= tend: grp[k] = grp[ivb[r]]
                elif ivt[i, k] > tend: break
        nG = np.zeros(n, np.int64); nC = np.zeros(n, np.int64); rawC = np.zeros(n, np.int64)
        for r in range(r0, r1):
            nG[grp[ivb[r]]] += 1
            if isC[r]: nC[grp[ivb[r]]] += 1; rawC[ivb[r]] = 1
        capb = orb[i, 0] + 1
        for k in range(n):
            if ivt[i, k] <= capb and iva[i, k] >= 1000:
                Rw[nr, 0] = i; Rw[nr, 1] = iva[i, k]; Rw[nr, 2] = rawC[k]; nr += 1
            if grp[k] != k: continue
            kn = k + 1
            while kn < n and grp[kn] != kn: kn += 1
            tnext = ivt[i, kn] if kn < n else (1 << 60)
            if ivt[i, k] <= capb and iva[i, k] >= 1000:
                G[ng, 0] = i; G[ng, 1] = iva[i, k]; G[ng, 2] = nG[k]; G[ng, 3] = nC[k]
                G[ng, 4] = 1 if (capb >= ivt[i, k] and capb < tnext) else 0
                G[ng, 5] = (iva[i, kn] if kn < n else orb[i, 3]) - iva[i, k]
                ng += 1
    return G[:ng], Rw[:nr]


def chunk_records(cf, T):
    rows_l, G_l, R_l = [], [], []; over = dict(overflow=0, edge=0, iv_overflow=0, bbox_fail=0)
    for s in range(0, cf.size, SUB):
        c = simulate(cf[s:s + SUB], T[cf[s:s + SUB]])
        rows = c["rows"].astype(np.int64)
        pos = np.searchsorted(np.sort(c["cfg"]), rows[:, 0]); srt = np.argsort(c["cfg"])
        oi = srt[pos]
        assert (c["cfg"][oi] == rows[:, 0]).all()
        order = np.argsort(oi, kind="stable"); oi_s = oi[order]; rs = rows[order]
        ostart = np.searchsorted(oi_s, np.arange(c["cfg"].size)); ocount = np.bincount(oi_s, minlength=c["cfg"].size)
        edge = np.zeros(c["cfg"].size, np.int64)
        Gt, Rt = groups(c["niv"].astype(np.int64), c["ivt"].astype(np.int64), c["iva"].astype(np.int64), c["orb"],
                        ostart, ocount, rs[:, C_IVB], rs[:, C_TB], rs[:, C_TEND], (rs[:, C_KHOLE] <= 1).astype(np.int64), edge)
        Gt[:, 0] = c["cfg"][Gt[:, 0]]; Rt[:, 0] = c["cfg"][Rt[:, 0]]
        rows_l.append(rows); G_l.append(Gt); R_l.append(Rt)
        over["overflow"] += int(c["overflow"]); over["edge"] += int(c["edge"]); over["iv_overflow"] += int(c["iv_overflow"])
        over["bbox_fail"] += int((c["orb"][:, 1] != c["orb"][:, 2]).sum())
    return dict(rows=np.concatenate(rows_l), groups=np.concatenate(G_l), rawint=np.concatenate(R_l), **{k: np.int64(v) for k, v in over.items()})


def run_all(cf, T, tag, limit=None):
    parts = []; done = 0
    for k in range((cf.size + CS - 1) // CS):
        fn = f"{RAW}_{tag}_{k}.npz"
        if not os.path.exists(fn):
            if limit is not None and done >= limit:
                print(f"stopped after {done} new chunk(s) (limit)"); return None
            done += 1; t0 = time.time()
            c = chunk_records(cf[k * CS:(k + 1) * CS], T)
            np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
            print(f"{fn}: {time.time() - t0:.0f}s rows {len(c['rows'])} groups {len(c['groups'])} overflow {int(c['overflow'])} "
                  f"edge {int(c['edge'])} iv_overflow {int(c['iv_overflow'])} bbox_fail {int(c['bbox_fail'])}", flush=True)
        parts.append(dict(np.load(fn)))
    out = {k: np.concatenate([p[k] for p in parts]) for k in ("rows", "groups", "rawint")}
    out.update({k: int(sum(int(p[k]) for p in parts)) for k in ("overflow", "edge", "iv_overflow", "bbox_fail")})
    return out


# ------------------------------------------------------------------ statistics
def fe_slope(y, x, gi, m, w):
    ww = w[m]; xx = x[m]; yy = y[m]; gg = gi[m]; n = int(gg.max()) + 1 if gg.size else 1
    sw = np.maximum(np.bincount(gg, ww, n), 1e-300)
    dx = xx - (np.bincount(gg, ww * xx, n) / sw)[gg]; dy = yy - (np.bincount(gg, ww * yy, n) / sw)[gg]
    return float((ww * dx * dy).sum() / (ww * dx * dx).sum())


def fe_diff(y, c, g, m):
    num = den = 0.0
    for e in np.unique(g[m]):
        s = m & (g == e); a = s & c; b = s & ~c
        if a.any() and b.any():
            wt = s.sum(); num += wt * (y[a].mean() - y[b].mean()); den += wt
    return num / den if den else float("nan")


class Boot:
    """family bootstrap; replicate b uses default_rng([seed, b]) (weights regenerated per call to save memory)"""
    def __init__(self, famv_runs, famv_groups, famv_raw, nb, seed):
        fu = np.unique(np.concatenate([famv_runs, famv_groups, famv_raw])); self.F = fu.size
        self.idx = {"runs": np.searchsorted(fu, famv_runs), "groups": np.searchsorted(fu, famv_groups),
                    "raw": np.searchsorted(fu, famv_raw)}
        self.nb = nb; self.seed = seed

    def ci(self, fn, on):
        idx = self.idx[on]; est = fn(np.ones(idx.size)); bs = []
        for b in range(self.nb):
            rng = np.random.default_rng([self.seed, b])
            w = np.bincount(rng.integers(0, self.F, self.F), minlength=self.F).astype(float)
            bs.append(fn(w[idx]))
        return dict(est=float(est), lo=float(np.quantile(bs, .025)), hi=float(np.quantile(bs, .975)))


def verdict(e):
    if e["lo"] > -DELTA: return "下がらない"
    if e["hi"] < -DELTA: return "下がる"
    return "決まらない"


def summarize(out, fam_all, nboot=1000, nboot_rep=200):
    rows, G, Rw = out["rows"], out["groups"], out["rawint"]
    ent = rows[:, C_ENT]; A = rows[:, C_A].astype(float); succ = (rows[:, C_LEND] == 114).astype(float)
    kh = rows[:, C_KHOLE]; kb = rows[:, C_KBOX]; kx = rows[:, C_KEX]; dbb = rows[:, C_DBB]; inw = rows[:, C_COS] > 0
    C = kh <= 1; x = np.log(np.maximum(A, 1)); W = (A >= 1000) & (A < 6000)
    GA = G[:, 1].astype(float); gx = np.log(GA); gw = GA < 6000; hasC = (G[:, 3] > 0).astype(float)
    RA = Rw[:, 1].astype(float); rx = np.log(RA); rwin = RA < 6000
    zg = np.zeros(len(G), np.int64); zr = np.zeros(len(Rw), np.int64)
    B = Boot(fam_all[rows[:, 0]], fam_all[G[:, 0]], fam_all[Rw[:, 0]], nboot, 1)
    res = {"n": dict(target_runs=int(len(rows)), in_window=int(W.sum()), C_in_window=int((W & C).sum()),
                     groups_in_window=int(gw.sum()), orbits_with_groups_in_window=int(np.unique(G[gw, 0]).size),
                     raw_intervals_in_window=int(rwin.sum()))}
    t0 = time.time()
    F1 = B.ci(lambda w: fe_slope(succ, x, ent, W & C, w), "runs")
    F2 = B.ci(lambda w: fe_slope(hasC, gx, zg, gw, w), "groups")
    res["F1"] = F1; res["F2"] = F2
    res["verdict"] = dict(F1=verdict(F1), F2=verdict(F2))
    res["joint"] = ("区間ごとの機会に A に依らない下限があることと整合する" if res["verdict"]["F1"] == res["verdict"]["F2"] == "下がらない"
                    else ("「ほぼすべて」版は壁の記述のまま" if "下がる" in res["verdict"].values() else "決まらない"))
    print(f"  main bootstrap {time.time() - t0:.0f}s", flush=True)
    B2 = Boot(fam_all[rows[:, 0]], fam_all[G[:, 0]], fam_all[Rw[:, 0]], nboot_rep, 2)
    rep = {}
    # separation and alternatives
    rep["separation"] = {nm: dict(share=float(c[W].mean()), succ_in=float(succ[W & c].mean()), succ_out=float(succ[W & ~c].mean()),
                                  within_entrance_diff=fe_diff(succ, c, ent, W))
                         for nm, c in (("C_hole<=1", C), ("box<=1", kb <= 1), ("kexit<=11", kx <= 11), ("dBB<=0", dbb <= 0), ("outward", ~inw))}
    rep["C_x_direction"] = {f"C={a},outward={b}": dict(n=int((W & (C == a) & (~inw == b)).sum()), succ=float(succ[W & (C == a) & (~inw == b)].mean()))
                            for a in (True, False) for b in (True, False)}
    rep["F1_alternatives"] = {nm: B2.ci(lambda w, c=c: fe_slope(succ, x, ent, W & c, w), "runs")
                              for nm, c in (("box<=1", kb <= 1), ("outward", ~inw), ("all_target_runs", np.ones(len(rows), bool)))}
    rawC = Rw[:, 2].astype(float)
    rep["F2_unmerged"] = B2.ci(lambda w: fe_slope(rawC, rx, zr, rwin, w), "raw")
    # bin tables
    tab = {}
    for lo, hi in list(zip(BINS[:-1], BINS[1:])) + [(6000, 10 ** 9)]:
        s = (GA >= lo) & (GA < hi); r = (A >= lo) & (A < hi); ru = (RA >= lo) & (RA < hi)
        tab[f"{lo}-{hi}"] = dict(groups=int(s.sum()), share_C=float(hasC[s].mean()) if s.any() else None,
                                 share_C_unmerged=float(rawC[ru].mean()) if ru.any() else None,
                                 q=float(G[s, 4].mean()) if s.any() else None, mean_NG=float(G[s, 2].mean()) if s.any() else None,
                                 P_NG0=float((G[s, 2] == 0).mean()) if s.any() else None,
                                 median_dA=float(np.median(G[s, 5])) if s.any() else None,
                                 runs=int(r.sum()), C_share=float(C[r].mean()) if r.any() else None,
                                 succ_C=float(succ[r & C].mean()) if (r & C).any() else None)
    rep["bins"] = tab
    # within-interval correlation (merged groups: rows -> group by (cfg, interval of birth) is recomputed through birth order)
    key = rows[:, 0] * 10_000 + rows[:, C_IVB]
    o = np.lexsort((rows[:, C_TB], key)); first = np.zeros(len(rows), bool); ks = key[o]
    first[o[np.r_[True, ks[1:] != ks[:-1]]]] = True
    strata = ent * 100 + np.digitize(A, BINS) * 10 + np.minimum(kb, 9)
    rep["p1_vs_p2plus"] = dict(note="grouped by the raw birth interval", p1=float(succ[W & first].mean()), p2plus=float(succ[W & ~first].mean()),
                               matched_diff=fe_diff(succ, first, strata, W))
    rep["distributions"] = {nm: np.percentile(v[W], [10, 50, 90]).tolist() for nm, v in
                            (("dBB", dbb), ("d_ray_box", kb), ("d_ray_kexit", kx), ("d_ray_hole", kh))}
    res["report"] = rep
    return res


def s5_cf():
    T = np.load("trans_n5.npy").astype(np.int64)
    return T, np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)


def check(limit=None):
    global CS
    CS = 50_000
    T, cf = s5_cf(); fam_all = np.load("family_n5.npy")
    out = run_all(cf, T, "check", limit)
    if out is None: return
    res = {k: out[k] for k in ("overflow", "edge", "iv_overflow", "bbox_fail")}
    import glob
    E = np.concatenate([np.load(f)["rows"] for f in sorted(glob.glob("explore_frontier_raw_200000_*.npz"),
                                                            key=lambda f: int(f.split("_")[-1].split(".")[0]))]).astype(np.int64)
    res["vs_explore_frontier"] = dict(rows_new=int(len(out["rows"])), rows_old=int(len(E)), identical=bool(np.array_equal(out["rows"], E)))
    D = np.concatenate([np.load(f"direction_confirm_raw_check_{k}.npz")["rows"] for k in (0, 1)])
    a = out["rows"][:, :17]; res["vs_direction_check_cols0_15"] = bool(np.array_equal(a[np.lexsort(a.T[::-1])], D[np.lexsort(D.T[::-1])][:, :17]))
    res.update(summarize(out, fam_all, nboot=200, nboot_rep=50))
    res["preanalysis_values"] = dict(F1=-0.0061, F2=0.0303, groups_in_window=761303, C_in_window=105190, in_window=120731)
    json.dump(res, open("frontier_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res)


def show(res):
    keys = ("overflow", "edge", "iv_overflow", "bbox_fail", "valid", "vs_explore_frontier", "vs_direction_check_cols0_15", "n", "F1", "F2",
            "verdict", "joint", "preanalysis_values")
    print(json.dumps({k: res[k] for k in keys if k in res}, ensure_ascii=False, indent=1))


def sample():
    from direction_confirm import sample as s19, SEED as SEED19, M_RUN as M19
    T, fam_all, cf19_prev, cand19, badf19 = s19()           # reproduces s19's own checks (s18 and earlier)
    cf19 = np.random.default_rng(SEED19).choice(cand19, M19, replace=False).astype(np.int64)
    assert np.array_equal(cf19, cf19_prev)
    r19 = json.load(open("direction_confirm_results.json", encoding="utf-8"))
    assert int(np.unique(fam_all[cf19]).size) == r19["families"], "s19 sample not reproduced (families)"
    assert int(badf19.sum()) == r19["excluded_families"], "s19 exclusion not reproduced"
    badf = badf19.copy(); badf[fam_all[cf19]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    assert not np.isin(fam_all[cf], fam_all[cf19]).any(), "family overlap with the s19 sample"
    assert not badf[fam_all[cf]].any(), "excluded family in the sample"
    return T, fam_all, cf, cand, badf


def run(limit=None):
    T, fam_all, cf, cand, badf = sample()
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}", flush=True)
    out = run_all(cf, T, "run", limit)
    if out is None: return
    res = {k: out[k] for k in ("overflow", "edge", "iv_overflow", "bbox_fail")}
    res["valid"] = bool(out["bbox_fail"] == 0 and out["overflow"] == 0 and out["edge"] == 0 and out["iv_overflow"] == 0)
    res.update(summarize(out, fam_all))
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("frontier_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res); print("valid:", res["valid"])


if __name__ == "__main__":
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    if sys.argv[1] == "run": run(lim)
    elif sys.argv[1] == "sample":
        T, fam_all, cf, cand, badf = sample()
        print(f"samples reproduced; candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}")
    else: check(lim)
