"""PREREG_frontier2.md: follow-up of PREREG_frontier (F§26) on a fresh, larger sample.
  python frontier2_confirm.py check [L] : code check on the s5 sample (seed 11, 200,000 configurations); no verdict
                                          (with L: compute at most L missing chunks and stop, for the kill / resume test)
  python frontier2_confirm.py sample    : reproduce the judged sample and check the family exclusion (no simulation)
  python frontier2_confirm.py run [L]   : judged run, seed SEED, M_RUN configurations in chunks of CS
Recorder: explore_frontier.py, unchanged (as frozen for PREREG_frontier). Classes, per target run at the rel-22 read:
  C : the cell p + 2v (one highway period ahead along the highway path) has never been visited (d_ray_hole <= 1)
  Z : no mine on the main path (recorder column 3 = 0, the definition of F§23 / F§25)
Intervals and merging as in PREREG_frontier (frontier_confirm.groups).
Memory: per chunk only target runs with A_birth >= 1000 are kept, plus counts for the Z <-> success identity over all
target runs. Bootstrap by aggregating sufficient statistics per (family, fixed-effect group) cell.
"""
import json, os, sys, time
import numpy as np
from explore_frontier import simulate
from frontier_confirm import groups, C_ENT, C_A, C_LEND, C_COS, C_IVB, C_DBB, C_KBOX, C_KEX, C_KHOLE, C_TEND, C_TB

SEED = 20261221; M_RUN = 8_000_000; CS = 100_000; SUB = 20_000; RAW = "frontier2_confirm_raw"
DELTA_F1 = 0.01; DELTA_F2 = 0.01; DELTA_Z = 0.004; ID_MAX = 1e-4
BINS = [1000, 1500, 2000, 3000, 6000]
C_MINES = 4


def chunk_records(cf, T):
    rows_l, G_l, R_l = [], [], []
    acc = dict(overflow=0, edge=0, iv_overflow=0, bbox_fail=0, runs_all=0, z_fail=0, notz_succ=0, notz=0, z=0)
    for s in range(0, cf.size, SUB):
        c = simulate(cf[s:s + SUB], T[cf[s:s + SUB]])
        rows = c["rows"].astype(np.int64)
        srt = np.argsort(c["cfg"]); oi = srt[np.searchsorted(c["cfg"][srt], rows[:, 0])]
        assert (c["cfg"][oi] == rows[:, 0]).all()
        order = np.argsort(oi, kind="stable"); oi_s = oi[order]; rs = rows[order]
        ost = np.searchsorted(oi_s, np.arange(c["cfg"].size)); oc = np.bincount(oi_s, minlength=c["cfg"].size)
        args = (c["niv"].astype(np.int64), c["ivt"].astype(np.int64), c["iva"].astype(np.int64), c["orb"], ost, oc,
                rs[:, C_IVB], rs[:, C_TB], rs[:, C_TEND])
        e = np.zeros(c["cfg"].size, np.int64)
        gC, rC = groups(*args, (rs[:, C_KHOLE] <= 1).astype(np.int64), e)
        gZ, _ = groups(*args, (rs[:, C_MINES] == 0).astype(np.int64), e)
        assert (gC[:, [0, 1, 2, 4, 5]] == gZ[:, [0, 1, 2, 4, 5]]).all()
        G = np.column_stack([c["cfg"][gC[:, 0]], gC[:, 1:], gZ[:, 3]])     # cfg, A_start, N_G, n_C, cap_in, dA, n_Z
        rC[:, 0] = c["cfg"][rC[:, 0]]
        succ = rows[:, C_LEND] == 114; Z = rows[:, C_MINES] == 0
        acc["runs_all"] += len(rows); acc["z_fail"] += int((Z & ~succ).sum()); acc["notz_succ"] += int((~Z & succ).sum())
        acc["notz"] += int((~Z).sum()); acc["z"] += int(Z.sum())
        rows_l.append(rows[rows[:, C_A] >= 1000].astype(np.int32)); G_l.append(G.astype(np.int64)); R_l.append(rC.astype(np.int64))
        acc["overflow"] += int(c["overflow"]); acc["edge"] += int(c["edge"]); acc["iv_overflow"] += int(c["iv_overflow"])
        acc["bbox_fail"] += int((c["orb"][:, 1] != c["orb"][:, 2]).sum())
    return dict(rows=np.concatenate(rows_l), groups=np.concatenate(G_l), rawint=np.concatenate(R_l),
                **{k: np.int64(v) for k, v in acc.items()})


CNT = ("overflow", "edge", "iv_overflow", "bbox_fail", "runs_all", "z_fail", "notz_succ", "notz", "z")


def run_all(cf, T, tag, limit=None, cs=None):
    cs = cs or CS; parts = []; done = 0
    for k in range((cf.size + cs - 1) // cs):
        fn = f"{RAW}_{tag}_{k}.npz"
        if not os.path.exists(fn):
            if limit is not None and done >= limit:
                print(f"stopped after {done} new chunk(s) (limit)", flush=True); return None
            done += 1; t0 = time.time()
            c = chunk_records(cf[k * cs:(k + 1) * cs], T)
            np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
            print(f"{fn}: {time.time() - t0:.0f}s rows(A>=1000) {len(c['rows'])} groups {len(c['groups'])} "
                  + " ".join(f"{k2} {int(c[k2])}" for k2 in CNT), flush=True)
        parts.append(dict(np.load(fn)))
    out = {k: np.concatenate([p[k] for p in parts]) for k in ("rows", "groups", "rawint")}
    out.update({k: int(sum(int(p[k]) for p in parts)) for k in CNT})
    return out


# ------------------------------------------------------------------ aggregated family bootstrap
class Slope:
    """within-group OLS slope of y on x over rows m; sufficient statistics per (family, group) cell"""
    def __init__(self, y, x, g, fam, m, fu):
        y = y[m].astype(float); x = x[m].astype(float); g = g[m].astype(np.int64); f = np.searchsorted(fu, fam[m])
        key = f.astype(np.int64) * (int(g.max()) + 1 if g.size else 1) + g
        uk, ci = np.unique(key, return_inverse=True)
        self.cf = (uk // (int(g.max()) + 1 if g.size else 1)).astype(np.int64)
        self.cg = np.unique(uk % (int(g.max()) + 1 if g.size else 1), return_inverse=True)[1]
        nc = uk.size
        self.S = np.vstack([np.bincount(ci, None, nc), np.bincount(ci, x, nc), np.bincount(ci, y, nc),
                            np.bincount(ci, x * x, nc), np.bincount(ci, x * y, nc)])
        self.ng = int(self.cg.max()) + 1

    def __call__(self, wf=None):
        w = np.ones(self.cf.size) if wf is None else wf[self.cf]
        T = np.vstack([np.bincount(self.cg, w * s, self.ng) for s in self.S])
        n, sx, sy, sxx, sxy = T; ok = n > 0
        num = (sxy[ok] - sx[ok] * sy[ok] / n[ok]).sum(); den = (sxx[ok] - sx[ok] ** 2 / n[ok]).sum()
        return float(num / den)


def boot(stats, F, nb, seed):
    est = {k: s() for k, s in stats.items()}; bs = {k: [] for k in stats}
    for b in range(nb):
        rng = np.random.default_rng([seed, b])
        wf = np.bincount(rng.integers(0, F, F), minlength=F).astype(float)
        for k, s in stats.items(): bs[k].append(s(wf))
    return {k: dict(est=est[k], lo=float(np.quantile(bs[k], .025)), hi=float(np.quantile(bs[k], .975))) for k in stats}


def eqv(e, d):
    return "下がらない" if e["lo"] > -d else ("下がる" if e["hi"] < -d else "決まらない")


def fe_diff(y, c, g, m):
    num = den = 0.0
    for e in np.unique(g[m]):
        s = m & (g == e); a = s & c; b = s & ~c
        if a.any() and b.any():
            wt = s.sum(); num += wt * (y[a].mean() - y[b].mean()); den += wt
    return num / den if den else float("nan")


def summarize(out, fam_all, nboot=1000, nboot_rep=200):
    rows = out["rows"].astype(np.int64); G = out["groups"]; Rw = out["rawint"]
    ent = rows[:, C_ENT]; A = rows[:, C_A].astype(float); succ = (rows[:, C_LEND] == 114).astype(float)
    kh = rows[:, C_KHOLE]; kb = rows[:, C_KBOX]; inw = rows[:, C_COS] > 0; mines = rows[:, C_MINES].astype(float)
    C = kh <= 1; Z = rows[:, C_MINES] == 0; x = np.log(np.maximum(A, 1)); W = (A >= 1000) & (A < 6000)
    GA = G[:, 1].astype(float); gx = np.log(GA); gw = GA < 6000
    RA = Rw[:, 1].astype(float); rx = np.log(RA); rw = RA < 6000
    famr = fam_all[rows[:, 0]]; famg = fam_all[G[:, 0]]; famw = fam_all[Rw[:, 0]]
    fu = np.unique(np.concatenate([famr[W], famg[gw], famw[rw]])); F = fu.size
    z0g = np.zeros(len(G), np.int64); z0r = np.zeros(len(Rw), np.int64)
    ident = dict(z_fail=out["z_fail"], notz_succ=out["notz_succ"], notz=out["notz"], z=out["z"],
                 notz_succ_rate=out["notz_succ"] / max(out["notz"], 1))
    res = {"n": dict(target_runs_all=out["runs_all"], in_window=int(W.sum()), C_in_window=int((W & C).sum()),
                     Z_in_window=int((W & Z).sum()), groups_in_window=int(gw.sum()),
                     orbits_with_groups_in_window=int(np.unique(G[gw, 0]).size), families_bootstrap=int(F)),
           "identity": ident}
    t0 = time.time()
    main = {"F1": Slope(succ, x, ent, famr, W & C, fu),
            "F2": Slope((G[:, 3] > 0).astype(float), gx, z0g, famg, gw, fu),
            "Z2": Slope((G[:, 6] > 0).astype(float), gx, z0g, famg, gw, fu)}
    h = boot(main, F, nboot, 1); res.update(h)
    v = dict(Z1="支持" if (ident["z_fail"] == 0 and ident["notz_succ_rate"] < ID_MAX) else "支持せず",
             F1=eqv(h["F1"], DELTA_F1), F2=eqv(h["F2"], DELTA_F2), Z2=eqv(h["Z2"], DELTA_Z))
    res["verdict"] = v
    res["joint_C"] = ("区間ごとの機会に A に依らない下限があることと（この範囲で）整合する" if v["F1"] == v["F2"] == "下がらない"
                      else ("「ほぼすべて」版は壁の記述のまま" if "下がる" in (v["F1"], v["F2"]) else "決まらない"))
    print(f"  main bootstrap {time.time() - t0:.0f}s", flush=True)
    rep = {}
    alt = {"F1_all_target_runs": Slope(succ, x, ent, famr, W, fu), "F1_outward": Slope(succ, x, ent, famr, W & ~inw, fu),
           "F1_box<=1": Slope(succ, x, ent, famr, W & (kb <= 1), fu),
           "P(Z|C)_slope": Slope(Z.astype(float), x, ent, famr, W & C, fu),
           "mines|C_slope": Slope(mines, x, ent, famr, W & C, fu),
           "mines|C,~Z_slope": Slope(mines, x, ent, famr, W & C & ~Z, fu),
           "q_capture_in_interval": Slope(G[:, 4].astype(float), gx, z0g, famg, gw, fu),
           "F2_unmerged": Slope(Rw[:, 2].astype(float), rx, z0r, famw, rw, fu)}
    rep["slopes"] = boot(alt, F, nboot_rep, 2)
    rep["separation"] = {nm: dict(share=float(c[W].mean()), succ_in=float(succ[W & c].mean()), succ_out=float(succ[W & ~c].mean()),
                                  within_entrance_diff=fe_diff(succ, c, ent, W))
                         for nm, c in (("C", C), ("Z", Z), ("box<=1", kb <= 1), ("outward", ~inw))}
    rep["C_x_direction"] = {f"C={a},outward={b}": dict(n=int((W & (C == a) & (~inw == b)).sum()),
                                                       succ=float(succ[W & (C == a) & (~inw == b)].mean()))
                            for a in (True, False) for b in (True, False)}
    tab = {}
    for lo, hi in list(zip(BINS[:-1], BINS[1:])) + [(6000, 10 ** 9)]:
        s = (GA >= lo) & (GA < hi); r = (A >= lo) & (A < hi)
        tab[f"{lo}-{hi}"] = dict(groups=int(s.sum()), share_C=float((G[s, 3] > 0).mean()) if s.any() else None,
                                 share_Z=float((G[s, 6] > 0).mean()) if s.any() else None,
                                 q=float(G[s, 4].mean()) if s.any() else None, mean_NG=float(G[s, 2].mean()) if s.any() else None,
                                 mean_dA=float(G[s, 5].mean()) if s.any() else None, median_dA=float(np.median(G[s, 5])) if s.any() else None,
                                 runs=int(r.sum()), C_share=float(C[r].mean()) if r.any() else None,
                                 succ_C=float(succ[r & C].mean()) if (r & C).any() else None,
                                 mean_mines_C=float(mines[r & C].mean()) if (r & C).any() else None)
    rep["bins"] = tab
    res["report"] = rep
    return res


def s5_cf():
    T = np.load("trans_n5.npy").astype(np.int64)
    return T, np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)


def check(limit=None):
    T, cf = s5_cf(); fam_all = np.load("family_n5.npy")
    out = run_all(cf, T, "check", limit, cs=50_000)
    if out is None: return
    res = {k: out[k] for k in CNT}
    import glob
    E = np.concatenate([np.load(f)["rows"] for f in sorted(glob.glob("explore_frontier_raw_200000_*.npz"),
                                                            key=lambda f: int(f.split("_")[-1].split(".")[0]))]).astype(np.int64)
    E = E[E[:, C_A] >= 1000]
    res["vs_explore_frontier_A>=1000"] = bool(np.array_equal(out["rows"].astype(np.int64), E))
    G1 = np.concatenate([np.load(f"frontier_confirm_raw_check_{k}.npz")["groups"] for k in range(4)])
    res["groups_vs_frontier_confirm_check"] = bool(np.array_equal(out["groups"][:, :6], G1))
    res.update(summarize(out, fam_all, nboot=200, nboot_rep=50))
    res["reference"] = dict(F1=-0.006057, F2=0.030251, Z2_explore=0.016298, identity="Z&fail 0, notZ&succ 3 of 383147")
    json.dump(res, open("frontier2_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res)


def show(res):
    keys = ("overflow", "edge", "iv_overflow", "bbox_fail", "valid", "vs_explore_frontier_A>=1000", "groups_vs_frontier_confirm_check",
            "n", "identity", "F1", "F2", "Z2", "verdict", "joint_C", "reference")
    print(json.dumps({k: res[k] for k in keys if k in res}, ensure_ascii=False, indent=1))


def sample():
    from frontier_confirm import sample as s20, SEED as SEED20, M_RUN as M20
    T, fam_all, cf20, cand20, badf20 = s20()
    r20 = json.load(open("frontier_confirm_results.json", encoding="utf-8"))
    assert int(np.unique(fam_all[cf20]).size) == r20["families"], "s20 sample not reproduced (families)"
    assert int(badf20.sum()) == r20["excluded_families"], "s20 exclusion not reproduced"
    assert int(cand20.size) == r20["n_candidates"], "s20 candidates not reproduced"
    badf = badf20.copy(); badf[fam_all[cf20]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    assert not np.isin(fam_all[cf], fam_all[cf20]).any(), "family overlap with the s20 sample"
    assert not badf[fam_all[cf]].any(), "excluded family in the sample"
    return T, fam_all, cf, cand, badf


def run(limit=None):
    T, fam_all, cf, cand, badf = sample()
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}", flush=True)
    out = run_all(cf, T, "run", limit)
    if out is None: return
    res = {k: out[k] for k in CNT}
    res["valid"] = bool(out["bbox_fail"] == 0 and out["overflow"] == 0 and out["edge"] == 0 and out["iv_overflow"] == 0)
    res.update(summarize(out, fam_all))
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("frontier2_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res); print("valid:", res["valid"], flush=True)


if __name__ == "__main__":
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    if sys.argv[1] == "run": run(lim)
    elif sys.argv[1] == "sample":
        T, fam_all, cf, cand, badf = sample()
        print(f"samples reproduced; candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}")
    else: check(lim)
