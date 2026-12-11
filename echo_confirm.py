"""PREREG_echo.md (Stage 1 + Stage 2): one-cell memory perturbation at the run start and the orbit-level capture time.
  python echo_confirm.py check5    : code check, reproduces the exploratory values on the first 50,000 s5 orbits
  python echo_confirm.py check15   : code check against the s15 flip record (first 200,000 configurations of the s15
                                     sample; failing-read cell flips with Delta <= K must give tau == 0 iff they reached 114)
  python echo_confirm.py run [L]   : judged run, seed 20261218, 1,000,000 configurations in chunks of 10,000
                                     (with L: compute at most L missing chunks and stop, for the kill / resume test)
The simulation is explore_echo.simulate (exploratory code, unchanged); only compact records are kept.
"""
import json, os, sys, time
import numpy as np
from explore_echo import simulate, K, CAPR, CAPT
from geom_confirm import boot

SEED = 20261218; M_RUN = 1_000_000; CS = 10_000; RAW = "echo_confirm_raw"
FLIP_COLS = ("run", "delta", "right", "fwd", "s_r", "end", "tau", "l400")


def compact(z, cfg):
    runs, tg, rec = z["runs"], z["tg"], z["rec"]; nr = z["nr"]; ntg = np.minimum(z["ntg"], CAPT)
    M = cfg.size
    oi, ki = np.nonzero(np.arange(CAPT)[None, :] < ntg[:, None])
    R = runs[oi, tg[oi, ki]]                                      # t0, cls, A_birth, end, -, tau_base, end_replay, l400
    run_tab = np.column_stack([cfg[oi], R[:, [0, 1, 2, 3, 5, 6, 7]]]).astype(np.int64)
    F = rec[oi, ki]                                              # (n_run, K+1, NV)
    ri, di = np.nonzero(F[:, :, 9] == 1)
    f = F[ri, di]
    flips = dict(run=ri.astype(np.int32), delta=f[:, 0].astype(np.int8), right=f[:, 1].astype(np.int16),
                 fwd=f[:, 2].astype(np.int16), s_r=f[:, 3].astype(np.int32), end=f[:, 4].astype(np.int16),
                 tau=f[:, 5].astype(np.int32), l400=f[:, 6].astype(np.int8))
    nat, n113 = [], [0, 0, 0]
    for i in range(M):
        rr = runs[i, :min(nr[i], CAPR)]
        for a in range(len(rr)):
            if rr[a, 3] == 113: n113[min(rr[a, 1] + 1, 2)] += 1     # index 0 other, 1 G, 2 B
            if 100 <= rr[a, 3] < 114:
                nx = rr[a + 1:, 0][rr[a + 1:, 3] == 114]
                if nx.size: nat.append((cfg[i], rr[a, 2], nx[0] - (rr[a, 0] + rr[a, 3])))
    nat = np.array(nat, np.int64).reshape(-1, 3)
    return dict(runs=run_tab, nat=nat, n113=np.array(n113, np.int64), edge=np.int64(z["edge"].sum()),
                run_over=np.int64((nr > CAPR).sum()), tgt_over=np.int64((z["ntg"] > CAPT).sum()),
                flip_edge=np.int64((flips["tau"] == -2).sum()), **{"f_" + k: v for k, v in flips.items()})


def chunk(fn, cfg, T):
    if os.path.exists(fn): return dict(np.load(fn))
    t0 = time.time(); z = simulate(cfg, T[cfg]); c = compact(z, cfg); del z
    np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
    print(f"{fn}: {time.time() - t0:.0f}s, edge {int(c['edge'])}, run/target overflow {int(c['run_over'])}/{int(c['tgt_over'])}, "
          f"flip edge {int(c['flip_edge'])}", flush=True)
    return dict(np.load(fn))


def merge(parts):
    runs, nat, fl = [], [], {k: [] for k in FLIP_COLS}; base = 0
    for p in parts:
        runs.append(p["runs"]); nat.append(p["nat"])
        for k in FLIP_COLS:
            fl[k].append(p["f_" + k].astype(np.int64) + (base if k == "run" else 0))
        base += len(p["runs"])
    over = {k: int(sum(int(p[k]) for p in parts)) for k in ("edge", "run_over", "tgt_over", "flip_edge")}
    n113 = np.sum([p["n113"] for p in parts], axis=0)
    return np.concatenate(runs), np.concatenate(nat), {k: np.concatenate(v) for k, v in fl.items()}, over, n113


def run_all(cf, T, tag, limit=None):
    parts = []; done = 0
    for k in range((cf.size + CS - 1) // CS):
        fn = f"{RAW}_{tag}_{k}.npz"
        if limit is not None and not os.path.exists(fn):
            if done >= limit: return None
            done += 1
        parts.append(chunk(fn, cf[k * CS:(k + 1) * CS], T))
    return merge(parts)


def verdict(est, sup_lo=None, sup_hi=None, sup_hi_strict=False, no_hi=None, no_lo=None):
    m, lo, hi = est
    if sup_lo is not None:
        return "支持" if lo >= sup_lo else ("支持せず" if hi < no_hi else "部分的")
    ok = hi < sup_hi if sup_hi_strict else hi <= sup_hi
    return "支持" if ok else ("支持せず" if lo > no_lo else "部分的")


def layers(R, fl):
    be = R[fl["run"], 4]; sr = fl["s_r"]; last = np.where(be == 114, 114, be + 1)  # last read of the run
    lay = np.full(sr.size, 3, np.int8)                                         # 0 E, 1 R, 2 P, 3 N
    lay[(sr >= 1) & (sr <= 21)] = 0; lay[(sr >= 22) & (sr <= last)] = 1; lay[sr > last] = 2
    return lay


def summarize(R, nat, fl, over, n113, fam_all):
    # R: cfg, t0, cls, A_birth, end, tau_base, end_replay, l400_replay
    res = {}
    run = fl["run"]; cls = R[run, 2]; be = R[run, 4]; tb = R[run, 5]; tau = fl["tau"]; end = fl["end"]; D = fl["delta"]
    fam = fam_all[R[run, 0]]; lay = layers(R, fl)
    gs_run = (R[:, 2] == 0) & (R[:, 4] == 114); bf_run = (R[:, 2] == 1) & (R[:, 4] >= 100) & (R[:, 4] <= 112)
    gs = gs_run[run]; bf = bf_run[run]
    nore = fl["s_r"] < 0; late = nore | (lay == 2)
    res["code"] = {
        "replay_end_mismatch": int((R[:, 4] != R[:, 6]).sum()),
        "success_tau_base_nonzero": int((R[R[:, 4] == 114, 5] != 0).sum()),
        "failure_tau_base_zero": int((R[R[:, 4] < 114, 5] == 0).sum()),
        "baseline_censored_or_edge": int((R[:, 5] < 0).sum()),
        "no_reread_tau_ne_tau_base": int((tau[nore] != tb[nore]).sum()), "no_reread_n": int(nore.sum()),
        "late_end_ne_base": int((end[late] != be[late]).sum()), "late_n": int(late.sum()),
        "flip_censored": int((tau == -1).sum()), "flip_edge": int((tau == -2).sum()),
        "G_success_R_not_broken": int((gs & (lay == 1) & (end == 114)).sum())}
    res["overflow"] = over
    res["condition_zero_overflow_edge_censor"] = (sum(over.values()) == 0 and res["code"]["flip_censored"] == 0
                                                  and res["code"]["baseline_censored_or_edge"] == 0)
    res["n_runs"] = {"G_success": int(gs_run.sum()), "B_fail_100_112": int(bf_run.sum()),
                     "B_success": int(((R[:, 2] == 1) & (R[:, 4] == 114)).sum()),
                     "G_fail": int(((R[:, 2] == 0) & (R[:, 4] < 114)).sum())}
    res["failed_at_113_reach100"] = {"other": int(n113[0]), "G": int(n113[1]), "B": int(n113[2])}
    # H1
    m1 = gs & (lay == 1) & (end < 114) & (tau >= 0)
    rec = tau[m1] - end[m1]
    h1 = boot((rec < 200).astype(float), fam[m1])
    res["H1"] = dict(zip(("est", "lo", "hi"), h1), num=int((rec < 200).sum()), den=int(m1.sum()),
                     verdict=verdict(h1, sup_hi=0.40, sup_hi_strict=True, no_lo=0.60))
    # H2
    m2 = bf & (lay == 1) & (tau == 0)
    x2 = np.isin(D[m2], (9, 13, 17)).astype(float)
    h2 = boot(x2, fam[m2])
    res["H2"] = dict(zip(("est", "lo", "hi"), h2), num=int(x2.sum()), den=int(m2.sum()), verdict=verdict(h2, sup_lo=0.85, no_hi=0.60))
    # H3
    m3 = gs & (D >= 9) & (D <= 13)
    x3 = (lay[m3] == 1).astype(float)
    h3 = boot(x3, fam[m3])
    res["H3"] = dict(zip(("est", "lo", "hi"), h3), num=int(x3.sum()), den=int(m3.sum()), verdict=verdict(h3, sup_hi=0.01, no_lo=0.05))
    res["H3_E_share"] = float((lay[m3] == 0).mean()) if m3.any() else None
    # reports
    rep = {}
    for nm, m in (("G_success", gs), ("B_fail", bf)):
        d = {"layers_EPRN": [int((m & (lay == j)).sum()) for j in (0, 1, 2, 3)]}
        for j, ln in ((0, "E"), (1, "R")):
            w = m & (lay == j) & (tau >= 0)
            if not w.any(): continue
            dl = tau[w] - tb[w]
            d[ln] = {"n": int(w.sum()), "tau0": float((tau[w] == 0).mean()), "tau_median": float(np.median(tau[w])),
                     "tau_p90": float(np.percentile(tau[w], 90)), "delta_lt0": float((dl < 0).mean()),
                     "delta_eq0": float((dl == 0).mean()), "delta_gt0": float((dl > 0).mean())}
        bins = {}
        for lo, hi in ((0, 9), (9, 14), (14, 21), (21, 31), (31, 46), (46, 61)):
            w = m & (D >= lo) & (D < hi)
            bins[f"{lo}-{hi - 1}"] = {"n": int(w.sum()), "E": float((lay[w] == 0).mean()) if w.any() else None,
                                      "R": float((lay[w] == 1).mean()) if w.any() else None}
        d["delta_bins"] = bins
        rep[nm] = d
    w = bf & (lay == 1)
    rep["B_fail_R_tau0_by_delta"] = {int(v): {"n": int((w & (D == v)).sum()), "tau0": float((tau[w & (D == v)] == 0).mean())}
                                     for v in np.unique(D[w]) if (w & (D == v)).sum() >= 30}
    rep["recovery_median_by_A_birth"] = {}
    ab = R[run[m1], 3]
    for lo, hi in ((0, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 10**9)):
        a = (ab >= lo) & (ab < hi); b = (nat[:, 1] >= lo) & (nat[:, 1] < hi)
        rep["recovery_median_by_A_birth"][f"{lo}-{hi}"] = {
            "broken_G_n": int(a.sum()), "broken_G_median": float(np.median(rec[a])) if a.any() else None,
            "natural_n": int(b.sum()), "natural_median": float(np.median(nat[b, 2])) if b.any() else None}
    rep["recovery_quantiles"] = {q: float(np.percentile(rec, q)) for q in (10, 25, 50, 75, 90)} if rec.size else None
    p = gs & (lay == 2)
    rep["G_success_P_layer"] = {"n": int(p.sum()), "l400_legal": float((fl["l400"][p] == 1).mean()) if p.any() else None}
    res["report"] = rep
    res["runs_families"] = int(np.unique(fam_all[R[:, 0]]).size)
    return res, (lay, gs, bf)


def save_map(fn, R, fl, lay, gs, bf, r=15):
    """relative-position maps: counts of candidates, R-layer and tau==0 per cell (right, fwd in [-r, r])"""
    x = fl["right"].astype(np.int64) + r; y = fl["fwd"].astype(np.int64) + r
    ok = (x >= 0) & (x <= 2 * r) & (y >= 0) & (y <= 2 * r)
    out = {}
    for nm, m in (("G_success", gs), ("B_fail", bf)):
        for q, sel in (("cand", m), ("R", m & (lay == 1)), ("tau0", m & (fl["tau"] == 0))):
            s = sel & ok
            out[f"{nm}_{q}"] = np.bincount(y[s] * (2 * r + 1) + x[s], minlength=(2 * r + 1) ** 2).reshape(2 * r + 1, 2 * r + 1)
    np.savez_compressed(fn, **out)


def s5_cf():
    T = np.load("trans_n5.npy").astype(np.int64)
    return T, np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)


def check5():
    T, cf = s5_cf(); fam_all = np.load("family_n5.npy")
    R, nat, fl, over, n113 = run_all(cf[:50_000], T, "check5")
    res, _ = summarize(R, nat, fl, over, n113, fam_all)
    print("expected (exploratory): H1 55,715 / 229,417; H2 1,765 / 1,852; H3 412 / 162,185; G success 49,934, B fail 2,298;"
          " all code checks 0, G success R not broken 1")
    print(json.dumps({k: res[k] for k in ("code", "overflow", "n_runs", "H1", "H2", "H3")}, ensure_ascii=False, indent=1))
    json.dump(res, open("echo_confirm_check5.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def check15():
    from cf_confirm import sample as s15
    T, fam_all, cf15 = s15()[:3]
    R, nat, fl, over, n113 = run_all(cf15[:200_000], T, "check15")
    key = {(int(R[i, 0]), int(R[i, 1])): i for i in range(len(R))}
    vv = {(int(a), int(b)): int(c) for a, b, c in zip(fl["run"], fl["delta"], fl["tau"])}
    n = mis = notcand = missing = 0
    for k in range(4):
        z = np.load(f"cf_confirm_raw_run_B_{k}.npz"); runs = z["runs"]; cr = z["cfg_run"]; F = z["flips"]
        for f in F[F[:, 4] == 1]:
            r = int(f[0]); D = int(f[1]); lf = int(f[5]); end = int(runs[r, 3])
            if not (100 <= end <= 112): continue
            q = key.get((int(cr[r]), int(runs[r, 0])))
            if q is None: missing += 1; continue
            if D < 0 or D > K or (q, D) not in vv: notcand += 1; continue
            n += 1; mis += int((vv[(q, D)] == 0) != (lf == 114))
    out = {"compared": n, "mismatches": mis, "failing_cell_not_candidate": notcand, "s15_run_missing_here": missing}
    print(json.dumps(out, indent=1))
    json.dump(out, open("echo_confirm_check15.json", "w", encoding="utf-8"), indent=1)


def sample():
    from geom_confirm import sample as s17
    T, fam_all, cf17, cand17, badf17 = s17()
    badf = badf17.copy(); badf[fam_all[cf17]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    return T, fam_all, cf, cand, badf, cf17


def run(limit=None):
    T, fam_all, cf, cand, badf, cf17 = sample()
    r17 = json.load(open("geom_confirm_results.json", encoding="utf-8"))
    assert int(np.unique(fam_all[cf17]).size) == r17["families"], "s17 sample not reproduced (families)"
    assert np.isin(np.load("geom_confirm_raw_run_B_0.npz")["cfg_run"], cf17[:50_000]).all(), "s17 sample not reproduced (chunk 0)"
    assert not np.isin(fam_all[cf], fam_all[cf17]).any(), "family overlap with the s17 sample"
    assert not badf[fam_all[cf]].any(), "excluded family in the sample"
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}", flush=True)
    out = run_all(cf, T, "run", limit)
    if out is None: return
    R, nat, fl, over, n113 = out
    res, (lay, gs, bf) = summarize(R, nat, fl, over, n113, fam_all)
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("echo_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    save_map("echo_confirm_map.npz", R, fl, lay, gs, bf)
    print(json.dumps({k: v for k, v in res.items() if k != "report"}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "run": run(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif sys.argv[1] == "check15": check15()
    else: check5()
