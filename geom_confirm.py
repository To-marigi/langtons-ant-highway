"""PREREG_geometry.md: re-reads of cells whose history lies before the word (confirmation of F§16 results 1-2).
  python geom_confirm.py check : code check on the s5 sample (seed 11; B part on all 200,000, G part on the first 20,000)
  python geom_confirm.py run   : judged run, seed 20261217, 1,000,000 configurations
                                 (B part in chunks of 50,000; G part on the first 100,000 in chunks of 10,000)
  python geom_confirm.py run K : compute at most K missing chunks and stop (for the kill / resume test)
The recorder is explore_entrance_geometry.batch (exploratory code, unchanged). Per chunk only runs reaching length 100
are kept (their letters); the chunk file is written atomically and never recomputed.
"""
import json, os, sys, time
import numpy as np
from explore_entrance_geometry import batch, PRE, MAXL
from fate_confirm import tables

SEED = 20261217; M_RUN = 1_000_000; CB = 50_000; NG = 100_000; CG = 10_000; RAW = "geom_confirm_raw"
CAPB = 32; CAPG = 48
E1 = "RLRLLRRRRLLRRRRLLRLLRRRRLLRLLR"
E9 = ("LLRLLRRRRLLRRRRLLRLLRRRRLLRLLR", "LLRLLRRRRLLRRRRLLRLLRRRRLLRLRR")
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)


def code(e): return int(e.replace("R", "1").replace("L", "0"), 2)


def chunk(fn, cfg, T, isG, legal, good, bad):
    if os.path.exists(fn): return np.load(fn)
    t0 = time.time(); M = cfg.size; cap = CAPG if isG else CAPB
    runs = np.full((M, cap, 5), -3, np.int32); lets = np.full((M, cap, MAXL), 9, np.uint8); nr = np.zeros((M, 1), np.int64)
    batch(cfg, T[cfg], legal, good, bad, 1024, runs, lets, nr, M if isG else 0)
    cls = 0 if isG else 1
    oi, si = np.nonzero((runs[:, :, 0] == cls) & (runs[:, :, 1] >= 100))
    n22 = int((runs[:, :, 0] == cls).sum())
    # E1 runs reaching 22: letter at rel -13 (reported)
    e1 = (runs[:, :, 0] == cls) & (((runs[:, :, 3].astype(np.int64) << 15) | runs[:, :, 4]) == code(E1))
    c = dict(orbit=oi + 0, cfg_run=cfg[oi], runs=runs[oi, si], lets=lets[oi, si], n22=np.int64(n22),
             e1_22=np.int64(e1.sum()), e1_22_R13=np.int64((lets[:, :, PRE - 13][e1] == 1).sum()),
             over=np.int64((nr[:, 0] >= cap).sum()), unfinished=np.int64(((runs[:, :, 0] == cls) & (runs[:, :, 1] < 0)).sum()))
    np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
    print(f"{fn}: {time.time() - t0:.0f}s, runs>=100 {len(oi)}, overflow orbits {int(c['over'])}", flush=True)
    return np.load(fn)


def features(r, le):
    """path from letters; per run: consistency count, late exposed read, return at 107 to rel -13 / -9, letters"""
    lend = int(r[1]); n = PRE + lend + 2 if lend < 114 else PRE + 115
    le = le[:n]; x = y = d = 0; last = {}; pv = np.full(n, -1, np.int64)
    for i in range(n):
        p = (x, y); pv[i] = last.get(p, -1); last[p] = i
        d = (d + 1) & 3 if le[i] == 1 else (d + 3) & 3
        x += DX[d]; y += DY[d]
    m = pv >= 0; bad = int(((1 - le[m]) != le[pv[m]]).sum())
    late = any(pv[i] >= 0 and pv[i] - PRE <= -9 for i in range(PRE + 100, n))      # prev visit rel in [-60, -9]
    i107 = PRE + 107
    ret13 = i107 < n and pv[i107] == PRE - 13
    ret9 = i107 < n and pv[i107] == PRE - 9
    ifl = PRE + lend + 1
    failx = lend < 114 and pv[ifl] >= 0 and pv[ifl] - PRE <= -9                    # failing read re-reads a pre-word cell
    return bad, int(m.sum()), late, ret13, ret9, int(le[PRE - 13]), int(le[PRE - 9]), failx


def table(parts, cls):
    rows = []
    for p in parts:
        for k in range(len(p["runs"])):
            r = p["runs"][k]
            rows.append((int(p["cfg_run"][k]), (int(r[3]) << 15) | int(r[4]), int(r[1]), int(r[2])) + features(r, p["lets"][k]))
    return np.array(rows, np.int64).reshape(-1, 12)
# columns: 0 cfg, 1 entrance, 2 l_end, 3 D_fail, 4 inconsistent, 5 rereads, 6 late, 7 ret13, 8 ret9, 9 letter-13, 10 letter-9, 11 failing read exposed


def boot(x, fam, nboot=1000, seed=1):
    """family bootstrap of a mean; returns (mean, lo, hi)"""
    x = np.asarray(x, float)
    if x.size == 0: return (float("nan"),) * 3
    n = x.size                                       # degenerate case: exact two-sided 95% Clopper-Pearson bound on runs
    if (x == 0).all(): return 0.0, 0.0, float(1 - 0.025 ** (1 / n))
    if (x == 1).all(): return 1.0, float(0.025 ** (1 / n)), 1.0
    u, inv = np.unique(fam, return_inverse=True)
    s = np.bincount(inv, x, u.size); c = np.bincount(inv, minlength=u.size).astype(float)
    rng = np.random.default_rng(seed); est = np.empty(nboot)
    for b in range(nboot):
        w = np.bincount(rng.integers(0, u.size, u.size), minlength=u.size)
        est[b] = (w * s).sum() / max((w * c).sum(), 1)
    return float(x.mean()), float(np.quantile(est, 0.025)), float(np.quantile(est, 0.975))


def verdict(est, sup_lo=None, sup_hi=None, no_hi=None, no_lo=None):
    m, lo, hi = est
    if sup_lo is not None:
        return "支持" if lo >= sup_lo else ("支持せず" if hi < no_hi else "部分的")
    return "支持" if hi <= sup_hi else ("支持せず" if lo > no_lo else "部分的")


def summarize(B, G, fam_all, partsB, partsG):
    res = {}
    fB = fam_all[B[:, 0]]; fG = fam_all[G[:, 0]]
    res["code"] = {"inconsistent_rereads": int(B[:, 4].sum() + G[:, 4].sum()), "rereads": int(B[:, 5].sum() + G[:, 5].sum())}
    res["n_reach100"] = {"B": int(len(B)), "G": int(len(G))}
    res["success_reach100"] = {"B": float((B[:, 2] == 114).mean()), "G": float((G[:, 2] == 114).mean())}
    h1b = boot(B[:, 6], fB); h1g = boot(G[:, 6], fG)
    res["H1_B"] = dict(zip(("est", "lo", "hi"), h1b), verdict=verdict(h1b, sup_lo=0.80, no_hi=0.50))
    res["H1_G"] = dict(zip(("est", "lo", "hi"), h1g), count=int(G[:, 6].sum()), verdict=verdict(h1g, sup_hi=0.005, no_lo=0.05))
    res["H1"] = "支持" if res["H1_B"]["verdict"] == res["H1_G"]["verdict"] == "支持" else (
        "支持せず" if "支持せず" in (res["H1_B"]["verdict"], res["H1_G"]["verdict"]) else "部分的")
    e1 = (B[:, 1] == code(E1)) & (B[:, 2] >= 106)                          # E1 runs that reach the read at step 107
    h2a = boot(B[e1, 7], fB[e1])
    res["H2a"] = dict(zip(("est", "lo", "hi"), h2a), n=int(e1.sum()), verdict=verdict(h2a, sup_lo=0.70, no_hi=0.50))
    mR = e1 & (B[:, 7] == 1) & (B[:, 9] == 1)
    h2b = boot(B[mR, 2] == 114, fB[mR])
    res["H2b"] = dict(zip(("est", "lo", "hi"), h2b), n=int(mR.sum()), verdict=verdict(h2b, sup_lo=0.95, no_hi=0.80))
    mL = e1 & (B[:, 7] == 1) & (B[:, 9] == 0)
    res["H2_identity_L_fail_at_107"] = {"n": int(mL.sum()), "fail_at_107": int((B[mL, 2] == 106).sum())}
    mr = e1 & (B[:, 7] == 1)
    res["report"] = {
        "E1_R_at_-13_share": {"reach22": None, "reach107": float((B[e1, 9] == 1).mean()) if e1.any() else None,
                              "returners": float((B[mr, 9] == 1).mean()) if mr.any() else None},
        "E1_no_return_success": float((B[e1 & (B[:, 7] == 0), 2] == 114).mean()) if (e1 & (B[:, 7] == 0)).any() else None,
        "E1_reach22": int(sum(int(p["e1_22"]) for p in partsB)),
        "E1_reach22_R_at_-13": int(sum(int(p["e1_22_R13"]) for p in partsB)),
        "B_overflow_orbits": int(sum(int(p["over"]) for p in partsB)), "G_overflow_orbits": int(sum(int(p["over"]) for p in partsG)),
        "unfinished": int(sum(int(p["unfinished"]) for p in partsB + partsG)),
        "B_failed_reach100_failing_read_exposed": float(B[B[:, 2] < 114, 11].mean())}
    for e in E9:
        m = B[:, 1] == code(e)
        res["report"][e] = {"n_reach100": int(m.sum()), "success": int((B[m, 2] == 114).sum()),
                            "return107_to_-9": int(B[m, 8].sum()), "letter_-9_R": int((B[m, 10] == 1).sum())}
    per = {}
    for nm, X in (("B", B), ("G", G)):
        for e in np.unique(X[:, 1]):
            m = X[:, 1] == e
            if m.sum() < 30: continue
            per[f"{nm} {np.binary_repr(e, 30).replace('1', 'R').replace('0', 'L')}"] = {
                "n": int(m.sum()), "success": float((X[m, 2] == 114).mean()), "late": float(X[m, 6].mean()),
                "failed": int((m & (X[:, 2] < 114)).sum()),
                "failing_read_exposed": float(X[m & (X[:, 2] < 114), 11].mean()) if (m & (X[:, 2] < 114)).any() else None}
    res["per_entrance"] = per
    return res


def run_all(cf, T, fam_all, nB, nG, tag, limit=None):
    legal, good, bad, known = tables(); done = 0; parts = {"B": [], "G": []}
    for kind, n, cs, isG in (("B", nB, CB, False), ("G", nG, CG, True)):
        for k in range((n + cs - 1) // cs):
            fn = f"{RAW}_{tag}_{kind}_{k}.npz"
            if limit is not None and not os.path.exists(fn):
                if done >= limit: return None
                done += 1
            parts[kind].append(chunk(fn, cf[k * cs:min((k + 1) * cs, n)], T, isG, legal, good, bad))
    B = table(parts["B"], 1); G = table(parts["G"], 0)
    res = summarize(B, G, fam_all, parts["B"], parts["G"])
    n22 = res["report"]["E1_reach22"]
    res["report"]["E1_R_at_-13_share"]["reach22"] = res["report"]["E1_reach22_R_at_-13"] / n22 if n22 else None
    over = res["report"]["B_overflow_orbits"] + res["report"]["G_overflow_orbits"] + res["report"]["unfinished"]
    res["condition_zero_overflow_and_unfinished"] = (over == 0)
    return res


def check():
    T = np.load("trans_n5.npy").astype(np.int64); fam_all = np.load("family_n5.npy")
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    res = run_all(cf, T, fam_all, 200000, 20000, "check")
    print("expected (exploratory, B cap 8 there): H1_B 0.876 (10,150 runs), H1_G 0/20,020, H2a 0.811 (8,177), H2b 407/407")
    print(json.dumps({k: v for k, v in res.items() if k != "per_entrance"}, ensure_ascii=False, indent=1))
    json.dump(res, open("geom_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def sample():
    from cf_confirm import sample as s15
    T, fam_all, cf15, cand15, badf15, cf14 = s15()
    badf = badf15.copy(); badf[fam_all[cf15]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    return T, fam_all, cf, cand, badf


def run(limit=None):
    T, fam_all, cf, cand, badf = sample()
    from cf_confirm import sample as s15
    cf15 = s15()[2]
    r15 = json.load(open("cf_confirm_results.json", encoding="utf-8"))
    assert int(np.unique(fam_all[cf15]).size) == r15["families"], "s15 sample not reproduced (families)"
    assert np.isin(np.load("cf_confirm_raw_run_B_0.npz")["cfg_run"], cf15[:50_000]).all(), "s15 sample not reproduced (chunk 0)"
    assert not np.isin(fam_all[cf], fam_all[cf15]).any(), "family overlap with the s15 sample"
    assert not badf[fam_all[cf]].any(), "excluded family in the sample"
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}", flush=True)
    res = run_all(cf, T, fam_all, M_RUN, NG, "run", limit)
    if res is None: return
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("geom_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps({k: v for k, v in res.items() if k != "per_entrance"}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "run": run(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    else: check()
