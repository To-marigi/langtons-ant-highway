"""PREREG_sparse.md: success of clear-path runs over explored areas up to tens of thousands, on sparse 401 x 401 boxes.
  python sparse_confirm.py check [L] : code check, reproduces the exploratory pass (seed 4242, 2,000 orbits); no verdict
  python sparse_confirm.py run [L]   : judged run, seed SEED, N_RUN orbits
Recorder: explore_bigbox2.one / batch (unchanged). Orbits in chunks of 500, board RNG default_rng(seed * 1000 + chunk).
Chunks are saved atomically and skipped on rerun (with L: compute at most L missing chunks, then stop).
"""
import json, os, sys, time
import numpy as np
import explore_bigbox2 as bb

L_BOX = 401; RHO = 0.01; SEED = 20261222; N_RUN = 20_000; CH = 500; RAW = "sparse_confirm_raw"
DELTA = 0.01; LO = (2000, 8000); HI = (8000, 64000)


def run_all(seed, n, tag, limit=None):
    parts = []; done = 0
    for k in range((n + CH - 1) // CH):
        fn = f"{RAW}_{tag}_{k}.npz"
        if not os.path.exists(fn):
            if limit is not None and done >= limit:
                print(f"stopped after {done} new chunk(s) (limit)", flush=True); return None
            done += 1; t0 = time.time()
            r, o, ov = bb.simulate(L_BOX, RHO, min(CH, n - k * CH), seed * 1000 + k)
            r[:, 0] += k * CH
            np.savez_compressed(fn + ".tmp.npz", rows=r, out=o, overflow=ov); os.replace(fn + ".tmp.npz", fn)
            print(f"{fn}: {time.time() - t0:.0f}s runs {len(r)} overflow {ov} edge {int((o[:, 2] == -1).sum())} "
                  f"tmax {int((o[:, 2] == 0).sum())}", flush=True)
        parts.append(dict(np.load(fn)))
    return dict(rows=np.concatenate([p["rows"] for p in parts]).astype(np.int64), out=np.concatenate([p["out"] for p in parts]),
                overflow=int(sum(int(p["overflow"]) for p in parts)))


def slope(y, x, g, m, w):
    ww = w[m]; xx = x[m]; yy = y[m]; gg = np.unique(g[m], return_inverse=True)[1]; n = gg.max() + 1
    sw = np.bincount(gg, ww, n); sw[sw == 0] = 1
    dx = xx - (np.bincount(gg, ww * xx, n) / sw)[gg]; dy = yy - (np.bincount(gg, ww * yy, n) / sw)[gg]
    return float((ww * dx * dy).sum() / (ww * dx * dx).sum())


def summarize(D, nboot=1000, nrep=200):
    R = D["rows"]; out = D["out"]; no = out.shape[0]
    orb = R[:, 0]; ent = R[:, 1]; A = R[:, 2].astype(float); s = (R[:, 3] == 114).astype(float)
    C = R[:, 5] == 0; Z = R[:, 4] == 0; x = np.log(A)
    lo = (A >= LO[0]) & (A < LO[1]); hi = (A >= HI[0]) & (A < HI[1])
    stats = {"E1_hi": lambda w: slope(s, x, ent, hi & C, w), "E2_lo": lambda w: slope(s, x, ent, lo & C, w)}
    stats["E2_diff"] = lambda w: stats["E1_hi"](w) - stats["E2_lo"](w)
    rep = {"F1_all_range": lambda w: slope(s, x, ent, (lo | hi) & C, w), "all_runs_hi": lambda w: slope(s, x, ent, hi, w),
           "all_runs_lo": lambda w: slope(s, x, ent, lo, w), "C_share_hi": lambda w: slope(C.astype(float), x, ent, hi, w),
           "C_share_lo": lambda w: slope(C.astype(float), x, ent, lo, w), "Z_given_C_hi": lambda w: slope(Z.astype(float), x, ent, hi & C, w)}
    def boot(st, nb, seed):
        est = {k: f(np.ones(len(R))) for k, f in st.items()}; bs = {k: [] for k in st}
        for b in range(nb):
            w = np.bincount(np.random.default_rng([seed, b]).integers(0, no, no), minlength=no).astype(float)[orb]
            for k, f in st.items(): bs[k].append(f(w))
        return {k: dict(est=est[k], lo=float(np.quantile(bs[k], .025)), hi=float(np.quantile(bs[k], .975))) for k in st}
    res = {"n": dict(orbits=int(no), captured=int((out[:, 2] == 1).sum()), stopped_tmax=int((out[:, 2] == 0).sum()),
                     edge=int((out[:, 2] == -1).sum()), runs=int(len(R)), runs_lo_C=int((lo & C).sum()), runs_hi_C=int((hi & C).sum()),
                     orbits_hi=int(np.unique(orb[hi]).size), A_cap_pct_10_50_90=np.percentile(out[out[:, 2] == 1, 1], [10, 50, 90]).tolist()),
           "overflow": D["overflow"]}
    h = boot(stats, nboot, 1); res.update(h)
    e1 = h["E1_hi"]
    res["verdict"] = dict(E1="下がらない" if e1["lo"] > -DELTA else ("下がる" if e1["hi"] < -DELTA else "決まらない"),
                          E2="支持" if h["E2_diff"]["lo"] > 0 else ("支持せず" if h["E2_diff"]["hi"] < 0 else "部分的"))
    r = {"slopes": boot(rep, nrep, 2)}
    E = [2000, 4000, 8000, 16000, 32000, 64000, 10 ** 9]
    r["bins"] = {f"{a}-{b}": dict(runs=int(((A >= a) & (A < b)).sum()), C_runs=int(((A >= a) & (A < b) & C).sum()),
                                  succ_C=float(s[(A >= a) & (A < b) & C].mean()) if ((A >= a) & (A < b) & C).any() else None,
                                  succ_notC=float(s[(A >= a) & (A < b) & ~C].mean()) if ((A >= a) & (A < b) & ~C).any() else None,
                                  C_share=float(C[(A >= a) & (A < b)].mean()) if ((A >= a) & (A < b)).any() else None,
                                  succ_all=float(s[(A >= a) & (A < b)].mean()) if ((A >= a) & (A < b)).any() else None)
                 for a, b in zip(E[:-1], E[1:])}
    r["identity"] = dict(Z_fail=int((Z & (s == 0)).sum()), notZ_succ=int((~Z & (s == 1)).sum()), notZ=int((~Z).sum()))
    r["outward_share_hi"] = float((R[hi, 6] == 1).mean()); r["outside_box_share_hi"] = float((R[hi, 7] == 1).mean())
    res["report"] = r
    return res


def show(res):
    print(json.dumps({k: res[k] for k in ("n", "overflow", "valid", "E1_hi", "E2_lo", "E2_diff", "verdict", "reference") if k in res},
                     ensure_ascii=False, indent=1), flush=True)


def check(limit=None):
    D = run_all(4242, 2000, "check", limit)
    if D is None: return
    z = np.load("explore_sparse_401_0.01_4242.npz")
    res = {"vs_explore_sparse": bool(np.array_equal(D["rows"], z["rows"].astype(np.int64)) and np.array_equal(D["out"], z["out"]))}
    res.update(summarize(D, nboot=200, nrep=50))
    res["reference"] = dict(E1_hi=0.0007, E2_lo=-0.0201)
    json.dump(res, open("sparse_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print("vs_explore_sparse", res["vs_explore_sparse"]); show(res)


def run(limit=None):
    D = run_all(SEED, N_RUN, "run", limit)
    if D is None: return
    res = summarize(D)
    res["valid"] = bool(D["overflow"] == 0 and res["n"]["edge"] == 0)
    res.update(seed=SEED, orbits=N_RUN, L=L_BOX, rho=RHO)
    json.dump(res, open("sparse_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res); print("valid:", res["valid"], flush=True)


if __name__ == "__main__":
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    run(lim) if sys.argv[1] == "run" else check(lim)
