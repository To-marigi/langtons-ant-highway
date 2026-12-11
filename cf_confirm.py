"""PREREG_counterfactual.md: which read decides a run (counterfactual flips at the run start), step 3.
  python cf_confirm.py check : code check on the s5 sample (seed 11; B part on all 200,000, G part on the first 10,000)
  python cf_confirm.py run   : judged run, seed 20261216, 1,000,000 configurations
                                (B part in chunks of 50,000; G part on the first 100,000 in chunks of 10,000)
  python cf_confirm.py run K : compute at most K missing chunks and stop (for the kill / resume test)
The simulation is explore_counterfactual.simulate (exploratory code, unchanged); only the target records are kept.
"""
import json, os, sys, time
import numpy as np
from explore_counterfactual import simulate

SEED = 20261216; M_RUN = 1_000_000; CB = 50_000; NG = 100_000; CG = 10_000; RAW = "cf_confirm_raw"


def compact(z, cfg, cls):
    """keep the runs of class cls that are targets (B: reached 100; G: all) and their flip records"""
    R = z["runs"]; fl = z["fl"]; nfl = np.minimum(z["nfl"], fl.shape[1]); M = R.shape[0]
    sel = (R[:, :, 5] != -2) & (R[:, :, 1] == cls)
    oi, si = np.nonzero(sel)
    key = np.full(R.shape[:2], -1, np.int64); key[oi, si] = np.arange(len(oi))
    fo = np.repeat(np.arange(M), nfl); fi = np.concatenate([np.arange(n) for n in nfl]) if nfl.sum() else np.zeros(0, np.int64)
    F = fl[fo, fi]; k = key[fo, F[:, 0]]; ok = k >= 0
    F = F[ok].copy(); F[:, 0] = k[ok]
    return dict(runs=R[oi, si], cfg_run=cfg[oi], grd=z["grd"][oi, si], flips=F,
                edge=np.int64(z["acap"][:, 1].sum()), run_over=np.int64((z["nr"] > R.shape[1]).sum()),
                tgt_over=np.int64((z["ntg"] >= 64).sum()), flip_over=np.int64((z["nfl"] > fl.shape[1]).sum()))


def chunk(fn, cfg, T, mode):
    if os.path.exists(fn): return np.load(fn)
    t0 = time.time(); z = simulate(cfg, T[cfg], mode)
    c = compact(z, cfg, 1 if mode == 1 else 0); del z
    np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
    print(f"{fn}: {time.time() - t0:.0f}s, edge {int(c['edge'])}, run/target/flip overflow {int(c['run_over'])}/{int(c['tgt_over'])}/{int(c['flip_over'])}", flush=True)
    return np.load(fn)


def merge(parts):
    runs, cfgr, grd, flips = [], [], [], []; base = 0; over = 0
    for p in parts:
        F = p["flips"].copy(); F[:, 0] += base
        runs.append(p["runs"]); cfgr.append(p["cfg_run"]); grd.append(p["grd"]); flips.append(F); base += len(p["runs"])
        over += int(p["edge"]) + int(p["run_over"]) + int(p["tgt_over"]) + int(p["flip_over"])
    return np.concatenate(runs), np.concatenate(cfgr), np.concatenate(grd), np.concatenate(flips), over


def summarize_B(r, cfgr, F, fam_all, nboot=1000, seed=1):
    lend = r[:, 3]
    tg = (lend >= 100) & (lend < 113) & (r[:, 4] == 1)
    r = r[tg]; cfgr = cfgr[tg]
    newidx = np.full(len(tg), -1, np.int64); newidx[np.nonzero(tg)[0]] = np.arange(tg.sum())
    F = F[newidx[F[:, 0]] >= 0].copy(); F[:, 0] = newidx[F[:, 0]]
    n = len(r); idx = F[:, 0]; D = F[:, 1]; s = F[:, 2]; isf = F[:, 4]; lf = F[:, 5]
    resc = lf == 114
    h1 = np.zeros(n); h1[idx[resc & (isf == 1)]] = 1
    nres = np.bincount(idx[resc], minlength=n); ngood = np.bincount(idx[resc & (isf == 1) & (s >= 22)], minlength=n)
    has = nres > 0; h2 = np.where(has, ngood / np.maximum(nres, 1), 0.0)
    single = r[:, 8] > 0; pair = (~single) & (r[:, 11] == 1)
    three = (~single) & (r[:, 11] == 0) & (r[:, 9] == 3)
    h3 = (single | pair).astype(float)
    fu, finv = np.unique(fam_all[cfgr], return_inverse=True); Fm = fu.size
    S = np.zeros((Fm, 5))
    for j, v in enumerate((np.ones(n), h1, has.astype(float), h2, h3)): S[:, j] = np.bincount(finv, v, Fm)
    rng = np.random.default_rng(seed)
    est = lambda w: (w @ S[:, 1] / (w @ S[:, 0]), w @ S[:, 3] / (w @ S[:, 2]), w @ S[:, 4] / (w @ S[:, 0]))
    E0 = est(np.ones(Fm)); B = np.array([est(np.bincount(rng.integers(0, Fm, Fm), minlength=Fm).astype(float)) for _ in range(nboot)])
    q = lambda v: [float(np.quantile(v, .025)), float(np.quantile(v, .975))]
    def verdict(p, ci, lo, hi):
        return "支持" if ci[0] >= lo else ("支持せず" if ci[1] < hi else "部分的")
    res = {"n_target": int(n), "families": int(Fm)}
    for j, (nm, lo, hi) in enumerate((("H1", 0.80, 0.50), ("H2", 0.90, 0.50), ("H3", 0.95, 0.80))):
        ci = q(B[:, j]); res[nm] = dict(estimate=float(E0[j]), ci=ci, verdict=verdict(E0[j], ci, lo, hi))
    res["H2"]["runs_with_rescue"] = int(has.sum())
    fr = resc & (isf == 1)
    v, c = np.unique(np.where(D[fr] < 0, -1, D[fr]), return_counts=True); o = np.argsort(-c)[:8]
    res["rescuing_failing_cell_D_top"] = [(int(v[i]), float(c[i] / c.sum())) for i in o]
    v, c = np.unique(s[fr], return_counts=True); o = np.argsort(-c)[:6]
    res["rescuing_failing_cell_first_read_step_top"] = [(int(v[i]), float(c[i] / c.sum())) for i in o]
    rs = r[:, 10] != -2
    res["legal_to_400"] = dict(n=int(rs.sum()), share=float((r[rs, 10] == 400).mean()))
    res["min_flips"] = {"1": int(single.sum()), "2": int(pair.sum()), "3": int(three.sum()),
                        "3+ unresolved": int(n - single.sum() - pair.sum() - three.sum())}
    res["counts"] = dict(single_rescuable=int(single.sum()), pair_found=int(pair.sum()))
    return res


def summarize_G(r, F):
    lend = r[:, 3]; idx = F[:, 0]; D = F[:, 1]; s = F[:, 2]; isf = F[:, 4]; lf = F[:, 5]
    out = {"n_runs": int(len(r)), "replay_mismatch": int((r[:, 5] != r[:, 3]).sum()), "bands": {}}
    for nm, lo, hi in (("22-29", 22, 30), ("30-99", 30, 100), ("100-112", 100, 113)):
        rm = (lend >= lo) & (lend < hi); m = rm[idx]; resc = m & (lf == 114)
        e = {"runs": int(rm.sum()), "single_rescuable": float((r[rm, 8] > 0).mean()) if rm.any() else None,
             "rescuers": int(resc.sum()), "rescuers_change_entrance": int((resc & (s <= 21)).sum()),
             "rescuers_failing_cell_share": float(isf[resc].mean()) if resc.any() else None,
             "failing_cell_rescue_rate": float((lf[m & (isf == 1)] == 114).mean()) if rm.any() else None}
        if resc.any():
            v, c = np.unique(np.where(D[resc] < 0, -1, D[resc]), return_counts=True); o = np.argsort(-c)[:6]
            e["rescuer_D_top"] = [(int(v[i]), float(c[i] / c.sum())) for i in o]
            v, c = np.unique(s[resc], return_counts=True); o = np.argsort(-c)[:6]
            e["rescuer_first_read_step_top"] = [(int(v[i]), float(c[i] / c.sum())) for i in o]
        out["bands"][nm] = e
    m = lend[idx] < 30; ear = {}
    for nm, mm in (("failing cell", m & (isf == 1)), ("other cells first read 22-29", m & (isf == 0) & (s >= 22)),
                   ("cells first read 1-21", m & (s <= 21))):
        ear[nm] = dict(flips=int(mm.sum()), P_end_ge_30=float((lf[mm] >= 30).mean()), P_114=float((lf[mm] == 114).mean()))
    out["early_failures"] = ear
    return out


def run_all(cf, T, fam_all, nB, nG, cbs, cgs, tag, limit=None):
    done = 0
    fnB = [f"{RAW}_{tag}_B_{k}.npz" for k in range((nB + cbs - 1) // cbs)]
    fnG = [f"{RAW}_{tag}_G_{k}.npz" for k in range((nG + cgs - 1) // cgs)]
    parts = {}
    for kind, fns, cs, mode in (("B", fnB, cbs, 1), ("G", fnG, cgs, 0)):
        for k, fn in enumerate(fns):
            if limit is not None and not os.path.exists(fn):
                if done >= limit: return None
                done += 1
            parts.setdefault(kind, []).append(chunk(fn, cf[k * cs:(k + 1) * cs], T, mode))
    rB, cB, gB, FB, oB = merge(parts["B"]); rG, cG, gG, FG, oG = merge(parts["G"])
    res = {"B": summarize_B(rB, cB, FB, fam_all), "G": summarize_G(rG, FG),
           "overflow_or_edge_total": oB + oG, "replay_mismatch_B": int((rB[:, 5] != rB[:, 3]).sum())}
    return res


def check():
    T = np.load("trans_n5.npy").astype(np.int64); fam_all = np.load("family_n5.npy")
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    res = run_all(cf, T, fam_all, 200000, 10000, CB, CG, "check")
    print("expected (exploratory): B targets 9631, single 8806, pair 652, legal400 0.9967; H1 0.911 H2 0.996 H3 0.982")
    print(json.dumps(res["B"], ensure_ascii=False)[:2000])
    json.dump(res, open("cf_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def sample():
    from drift_confirm import sample as s14
    T, fam_all, cf14, cand14, badf14, s13 = s14()
    badf = badf14.copy(); badf[fam_all[cf14]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    return T, fam_all, cf, cand, badf, cf14


def run(limit=None):
    T, fam_all, cf, cand, badf, cf14 = sample()
    k0 = "drift_confirm_raw_0.npz"
    if os.path.exists(k0): assert np.array_equal(np.load(k0)["cfg"], cf14[:100_000]), "s14 sample not reproduced"
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}", flush=True)
    res = run_all(cf, T, fam_all, M_RUN, NG, CB, CG, "run", limit)
    if res is None: return
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("cf_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(res["B"], ensure_ascii=False)[:3000])


if __name__ == "__main__":
    if sys.argv[1] == "run": run(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    else: check()
