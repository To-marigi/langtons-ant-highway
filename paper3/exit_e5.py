"""E5 (PREREG_exit.md): floor of true capture chances per growth interval, 11x11 k=6 population.
  python paper3/exit_e5.py check [N] : code check on the first N s5 configs: the recorder's per-orbit interval statistics are
                                       recomputed independently from explore_frontier's interval starts (ivt, iva) and the
                                       recorder's target-run rows (t22, mines); no verdict
  python paper3/exit_e5.py run [L]   : judged run (seed SEED, M_RUN ranks); with L: compute at most L missing chunks, then stop
Chunks of CS orbits are saved atomically and skipped on rerun.
"""
import glob, json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.getcwd())
from paper3.exit_rec import simulate, KS, NK, LCAP, ALO, AHI, C_T22, C_M0, C_TBIRTH, C_LEN114, C_FINAL, C_ABIRTH
from paper3.exit_run import s5, cells5, MAIN
SEED = 20261212; M_RUN = 2_000_000; CS = 100_000; RAW = "paper3/e5/e5_run"; DELTA = 0.004; KMAIN = NK - 1   # K = 520
ID_MAX = 1e-3


def ranks_cells(seed, n):
    from ant_sparse import unrank
    tot = math.comb(121, 6); rng = np.random.default_rng(seed)
    r = np.unique(rng.integers(0, tot, int(n * 1.01)))
    r = rng.permutation(r)[:n]
    cells = []
    for q in r:
        c = unrank(int(q), 6, 121); cells.append((np.array([p % 11 - 5 for p in c], np.int64), np.array([p // 11 - 5 for p in c], np.int64)))
    return r, cells


def check(n):
    cf, T = s5(); cf = cf[:n]; T = T[:n]
    R, o, e5, ov, ivo = simulate([cells5(c) for c in cf], 2, ivlog=4096)
    z = [np.load(f) for f in sorted(glob.glob(f"{MAIN}/explore_frontier_raw_200000_*.npz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))]
    zi = np.concatenate([q["ivt"] for q in z]); za = np.concatenate([q["iva"] for q in z]); zc = np.concatenate([q["cfg"] for q in z])
    pos = {int(c): i for i, c in enumerate(zc)}
    bad_iv = 0; ref = np.zeros_like(e5)
    for i, c in enumerate(cf):
        j = pos[int(c)]; m = min((zi[j] >= 0).sum(), 1024)
        if not (np.array_equal(ivo[i, :m, 0], zi[j, :m]) and np.array_equal(ivo[i, :m, 1], za[j, :m])): bad_iv += 1
        # independent recomputation from the recorder's own interval log (validated above) and its rows
        st = ivo[i, :o[i, 6], 0]; sa = ivo[i, :o[i, 6], 1]; tcap = o[i, 1]
        rr = R[R[:, 0] == i]
        for q in range(len(st)):
            if st[q] > tcap: break
            if not (ALO <= sa[q] < AHI): continue
            t1 = st[q + 1] if q + 1 < len(st) else 1 << 62
            inq = rr[(rr[:, 1 + C_T22] >= st[q]) & (rr[:, 1 + C_T22] < t1)]
            x = math.log(sa[q])
            for k in range(NK + 1):
                y = float(len(inq) > 0) if k == NK else float((inq[:, 1 + C_M0 + k] == 0).any())
                ref[i, k] += [1.0, x, y, x * x, x * y]
    ok = bool(np.allclose(ref, e5, rtol=1e-12, atol=1e-9))
    print(f"check: {n} configs; interval starts vs explore_frontier mismatching orbits {bad_iv}; e5 statistics recomputed == recorder: {ok}; "
          f"status {np.unique(o[:, 0], return_counts=True)}; overflow {ov}")
    return bad_iv == 0 and ok


def run_all(limit=None):
    os.makedirs(os.path.dirname(RAW), exist_ok=True)
    r, cells = ranks_cells(SEED, M_RUN); done = 0; parts = []
    for k in range((M_RUN + CS - 1) // CS):
        fn = f"{RAW}_{k}.npz"
        if not os.path.exists(fn):
            if limit is not None and done >= limit:
                print(f"stopped after {done} new chunk(s) (limit)", flush=True); return None
            done += 1; t0 = time.time(); sl = slice(k * CS, (k + 1) * CS)
            R, o, e5, ov = simulate(cells[sl], 5, rcap=400)
            pre = R[R[:, 1 + C_TBIRTH] <= o[R[:, 0], 1]]; capd = pre[:, 1 + C_FINAL] == LCAP
            ident = np.array([[int(((pre[:, 1 + C_M0 + kk] == 0) & ~capd).sum()), int(((pre[:, 1 + C_M0 + kk] > 0) & capd).sum()),
                               int((pre[:, 1 + C_M0 + kk] == 0).sum())] for kk in range(NK)], np.int64)
            r114 = pre[pre[:, 1 + C_LEN114] == 114]
            np.savez_compressed(fn + ".tmp.npz", ranks=r[sl], out=o, e5=e5, overflow=ov, ident=ident,
                                exit_rows=r114[:, [1 + C_ABIRTH, 1 + C_FINAL]])
            os.replace(fn + ".tmp.npz", fn)
            print(f"{fn}: {time.time() - t0:.0f}s status {dict(zip(*[a.tolist() for a in np.unique(o[:, 0], return_counts=True)]))} "
                  f"overflow {ov} LCAP-run broke later {(o[:, 7] > o[:, 1] + LCAP).sum()}", flush=True)
        parts.append(dict(np.load(fn)))
    return parts


def slope_stats(S, w=None):
    w = np.ones(S.shape[0]) if w is None else w
    n, sx, sy, sxx, sxy = (w[:, None] * S).sum(0)
    return (sxy - sx * sy / n) / (sxx - sx * sx / n)


def summarize(parts, nboot=1000):
    O = np.concatenate([p["out"] for p in parts]); E = np.concatenate([p["e5"] for p in parts]); I = sum(p["ident"] for p in parts)
    X = np.concatenate([p["exit_rows"] for p in parts])
    res = {"n": dict(orbits=int(len(O)), status={int(a): int(b) for a, b in zip(*np.unique(O[:, 0], return_counts=True))},
                     overflow=int(sum(int(p["overflow"]) for p in parts)), lcap_run_broke_later=int((O[:, 7] > O[:, 1] + LCAP).sum()),
                     orbits_with_intervals=int((E[:, 0, 0] > 0).sum()), intervals=float(E[:, 0, 0].sum()))}
    res["identity"] = {f"K={int(KS[k])}": dict(Z_not_captured=int(I[k, 0]), notZ_captured=int(I[k, 1]), Z=int(I[k, 2]),
                                               Z_not_captured_rate=float(I[k, 0] / max(I[k, 2], 1))) for k in range(NK)}
    keep = E[:, 0, 0] > 0; Ek = E[keep]; no = Ek.shape[0]
    est = {("any" if k == NK else f"K={int(KS[k])}"): slope_stats(Ek[:, k]) for k in range(NK + 1)}
    bs = {kk: [] for kk in est}
    for b in range(nboot):
        w = np.bincount(np.random.default_rng([1, b]).integers(0, no, no), minlength=no).astype(float)
        for k in range(NK + 1): bs["any" if k == NK else f"K={int(KS[k])}"].append(slope_stats(Ek[:, k], w))
    res["slopes"] = {kk: dict(est=float(est[kk]), lo=float(np.quantile(bs[kk], .025)), hi=float(np.quantile(bs[kk], .975))) for kk in est}
    main = res["slopes"][f"K={int(KS[KMAIN])}"]
    res["verdict"] = "下がらない" if main["lo"] > -DELTA else ("下がる" if main["hi"] < -DELTA else "決まらない")
    idk = res["identity"][f"K={int(KS[KMAIN])}"]
    res["valid"] = bool(res["n"]["lcap_run_broke_later"] == 0 and res["n"]["overflow"] == 0 and set(res["n"]["status"]) == {1})
    res["identity_holds"] = bool(idk["notZ_captured"] == 0 and idk["Z_not_captured_rate"] <= ID_MAX)
    res["shares"] = {k2: float(Ek[:, k, 2].sum() / Ek[:, k, 0].sum()) for k, k2 in [(k, "any" if k == NK else f"K={int(KS[k])}") for k in range(NK + 1)]}
    A = X[:, 0]; nc = X[:, 1] != LCAP
    res["exit_failure_by_A_birth"] = {f"{a}-{b}": dict(reached114=int(((A >= a) & (A < b)).sum()), not_captured=int((nc & (A >= a) & (A < b)).sum()))
                                      for a, b in ((0, 1000), (1000, 2000), (2000, 4000), (4000, 8000), (8000, 10 ** 9))}
    return res


if __name__ == "__main__":
    if sys.argv[1] == "check": sys.exit(0 if check(int(sys.argv[2]) if len(sys.argv) > 2 else 20000) else 1)
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    parts = run_all(lim)
    if parts is None: sys.exit(0)
    res = summarize(parts); res.update(seed=SEED, M=M_RUN, delta=DELTA, K_main=int(KS[KMAIN]))
    json.dump(res, open("paper3/e5/e5_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps({k: res[k] for k in ("n", "valid", "identity_holds", "slopes", "verdict", "shares")}, ensure_ascii=False, indent=1))
