"""E6: are long transients made by the same mechanism as typical ones? (exploratory; GOALS_exit.md E6)
  python paper3/exit_e6.py n5   : 5x5 census tail (trans_n5.npy, T >= 77,000), baseline = s5 sample
  python paper3/exit_e6.py k6   : 11x11 k=6 census tail (paper3/census_long ranks, T >= 131,072), baseline = k6s sample
Long orbits are recorded with exit_rec (same definitions as E1-E3) -> paper3/exit/<pop>long_*.npz, then compared with the
baseline at the same explored area. Selection on not being captured is removed by comparing *failed* attempts only:
  (a) among failed pre-capture target runs, the share that failed at the exit stage (reached 114, not captured),
      and their composition (C share, outward share, mines up to 114), by A_birth bin;
  (b) failed target runs per 1,000 new cells before capture, by A bin (capture run excluded);
  (c) A at capture against T: residual from the baseline fit log A_T = a + b log T (baseline orbits with T >= 5,000).
"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from paper3.exit_rec import *
from paper3.exit_run import chunks, cells5, MAIN
BINS = [0, 1000, 2000, 4000, 8000, 16000, 10 ** 9]


def load(pop):
    z = [np.load(f) for f in sorted(glob.glob(f"paper3/exit/{pop}_*.npz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))]
    return np.concatenate([q["rows"] for q in z]).astype(np.int64), np.concatenate([q["out"] for q in z]), np.concatenate([q["T"] for q in z])


def per_bin(R, O):
    c = lambda X, k: X[:, 1 + k]
    pre = R[(c(R, C_TBIRTH) <= O[R[:, 0], 1]) & (c(R, C_FINAL) != LCAP)]          # failed pre-capture target runs
    A = c(pre, C_ABIRTH); ex = c(pre, C_LEN114) == 114
    out = {}
    for a, b in zip(BINS[:-1], BINS[1:]):
        m = (A >= a) & (A < b)
        if m.sum() == 0: continue
        newc = np.clip(O[:, 2], a, b) - a                                                 # new cells in [a, b) before capture
        allr = pre[m]                                                                    # failed runs only (capture run excluded)
        out[f"{a}-{b}"] = dict(failed=int(m.sum()), exit_fail=int((m & ex).sum()), exit_share=float((m & ex).sum() / m.sum()),
                               C_share=float((c(pre[m], C_P2V) == 0).mean()), outward=float((c(pre[m], C_OUT) == 1).mean()),
                               mines_median=float(np.median(c(pre[m], C_M0))), failed_runs_per_1000_new=float(1000 * len(allr) / max(newc.sum(), 1)))
    return out


def fit(O, T):
    m = T >= 5000
    b, a = np.polyfit(np.log(T[m]), np.log(O[m, 2]), 1)
    return a, b


def main(which):
    if which == "n5":
        Tn = np.load(f"{MAIN}/trans_n5.npy").astype(np.int64); idx = np.nonzero(Tn >= 77000)[0]
        chunks("n5long", [cells5(c) for c in idx], 2, Tn[idx], 2000)
        base, longp = "s5", "n5long"
    else:
        from ant_sparse import unrank
        z = np.load("paper3/census_long/census_long_m11_k6_L131072_ranks.npz"); o = np.argsort(z["rank"])
        rk = z["rank"][o]; Tk = z["T"][o].astype(np.int64)
        if True:
            cells = []
            for r in rk:
                cc = unrank(int(r), 6, 121); cells.append((np.array([p % 11 - 5 for p in cc], np.int64), np.array([p // 11 - 5 for p in cc], np.int64)))
            chunks("k6long", cells, 5, Tk, 2000)
        base, longp = "k6s", "k6long"
    Rb, Ob, Tb = load(base); Rl, Ol, Tl = load(longp)
    res = {"long": dict(orbits=int(len(Ol)), T_min=int(Tl.min()), T_max=int(Tl.max()), inline_T_mismatch=int((Ol[:, 3] - 103 != Tl).sum()),
                        status={int(a): int(b) for a, b in zip(*np.unique(Ol[:, 0], return_counts=True))},
                        lcap_run_broke_later=int((Ol[:, 7] > Ol[:, 1] + LCAP).sum()), overflow=int((Ol[:, 5] > RCAP).sum())),
           "baseline": dict(population=base, orbits=int(len(Ob)))}
    res["failed_attempts_by_A"] = {"long": per_bin(Rl, Ol), "baseline": per_bin(Rb, Ob)}
    a, b = fit(Ob, Tb); rl = np.log(Ol[:, 2]) - (a + b * np.log(Tl)); m = Tb >= 5000; rb = np.log(Ob[m, 2]) - (a + b * np.log(Tb[m]))
    res["A_vs_T"] = dict(fit_a=float(a), fit_b=float(b), baseline_resid_pct_10_50_90=np.percentile(rb, [10, 50, 90]).tolist(),
                         long_resid_pct_10_50_90=np.percentile(rl, [10, 50, 90]).tolist(),
                         long_A_over_fit_median=float(np.exp(np.median(rl))))
    c = lambda X, k: X[:, 1 + k]
    pl = Rl[c(Rl, C_TBIRTH) <= Ol[Rl[:, 0], 1]]
    res["long_orbit_totals"] = dict(target_runs=int(len(pl)), reached114=int((c(pl, C_LEN114) == 114).sum()),
                                    exit_failures=int(((c(pl, C_LEN114) == 114) & (c(pl, C_FINAL) != LCAP)).sum()),
                                    exit_fail_per_target_run=float(((c(pl, C_LEN114) == 114) & (c(pl, C_FINAL) != LCAP)).mean()),
                                    decoys=int(((c(pl, C_LEN114) == 114) & (c(pl, C_M0) > 0)).sum()))
    json.dump(res, open(f"paper3/exit_e6_{which}.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
