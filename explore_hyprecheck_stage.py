"""Post-hoc re-aggregation (not preregistered) of the F§14 records (drift_confirm_raw_*.npz, seed 20261215,
1,000,000 configurations): stage-wise survival of good-entrance runs by A_birth bin, for hypotheses 3-5 / 3-6 / 3-8.
Stages: S1 = P(l_end >= 30 | reached 22), S2 = P(l_end >= 100 | >= 30), S3 = P(114 | >= 100).
Slopes vs log A_birth over [1000, 6000) with a family bootstrap (1000).  Two populations: all runs (as F§13's P_b),
and runs with gap = A_cap - A_birth >= 1000 (as F§14, removes capture-adjacent runs).
"""
import numpy as np

EDGES = [1000, 1500, 2000, 2500, 3000, 4000, 6000]
R = []; A_CAP = []
cfgs = []
for k in range(10):
    z = np.load(f"drift_confirm_raw_{k}.npz")
    runs = z["runs"]; oi, si = np.nonzero(runs[:, :, 0] != -2)
    r = runs[oi, si].astype(np.int64)
    R.append(np.c_[r, z["acap"][oi, 0], z["cfg"][oi]])
R = np.concatenate(R)
A = R[:, 0].astype(float); L = R[:, 1]; vis = R[:, 2]; acap = R[:, 4]; cfg = R[:, 5]
fam_all = np.load("family_n5.npy"); fam = fam_all[cfg]
gap = acap - A
b = np.digitize(A, EDGES) - 1; inS = (b >= 0) & (b < 6)
print(f"runs {len(A)}, in [1000,6000): {inS.sum()}, unfinished l_end<0: {(L < 0).sum()}")
fu, finv = np.unique(fam, return_inverse=True); F = fu.size
rng = np.random.default_rng(1)
WB = [np.bincount(rng.integers(0, F, F), minlength=F).astype(float) for _ in range(1000)]


def stage_table(m, name):
    print(f"\n== {name}: {m.sum()} runs ==")
    print("bin        n       S1(>=30|22)  S2(>=100|30)  S3(114|100)  P(114|22)  early(22-99)  vis11")
    for k in range(6):
        mk = m & (b == k); n = mk.sum()
        s1 = (L[mk] >= 30).mean(); n30 = (mk & (L >= 30)).sum(); s2 = (mk & (L >= 100)).sum() / n30
        n100 = (mk & (L >= 100)).sum(); s3 = (mk & (L == 114)).sum() / n100
        print(f"{EDGES[k]}-{EDGES[k+1]}  {n:7d}  {s1:.4f}       {s2:.4f}        {s3:.4f}       {(L[mk]==114).mean():.4f}     "
              f"{((L[mk] < 100)).mean():.4f}      {vis[mk].mean()/121:.3f}")
    x = np.log(A[m]); fi = finv[m]
    ys = {"logS1": (L[m] >= 30), "logS2": (L[m] >= 100), "logS3": (L[m] == 114)}
    # slope of log stage survival vs log A: fit on bin-level log survival via weighted LS of indicator-based
    # conditional rates; use per-family sums for a quick bootstrap of the bin rates
    def slopes(w):
        out = {}
        num = {}; den = {}
        for k in range(6):
            mk = (b[m] == k); ww = w[fi[mk]]
            n22 = ww.sum(); n30 = (ww * (L[m][mk] >= 30)).sum(); n100 = (ww * (L[m][mk] >= 100)).sum()
            n114 = (ww * (L[m][mk] == 114)).sum()
            num[k] = (n22, n30, n100, n114)
        xb = np.array([np.average(x[b[m] == k], weights=None) for k in range(6)])
        for nm, (i, j) in {"S1": (0, 1), "S2": (1, 2), "S3": (2, 3), "P": (0, 3), "E": (0, 2)}.items():
            yb = np.array([np.log(num[k][j] / num[k][i]) if nm != "E" else (1 - num[k][j] / num[k][i]) for k in range(6)])
            wt = np.array([num[k][i] for k in range(6)])
            out[nm] = np.polyfit(xb, yb, 1, w=np.sqrt(wt))[0]
        return out
    est = slopes(np.ones(F)); bs = [slopes(w) for w in WB[:300]]
    for nm in ["S1", "S2", "S3", "P", "E"]:
        v = np.array([d[nm] for d in bs])
        lab = {"S1": "b(log S1: 22->30)", "S2": "b(log S2: 30->100)", "S3": "b(log S3: 100->114)",
               "P": "b(log P(114|22))", "E": "b(early-fail prob 22-99, linear)"}[nm]
        print(f"  {lab:34s} {est[nm]:+.4f}  [{np.quantile(v,.025):+.4f}, {np.quantile(v,.975):+.4f}]")
    tot = est["S1"] + est["S2"] + est["S3"]
    print(f"  shares of b(log P): S1 {est['S1']/tot:.2f}, S2 {est['S2']/tot:.2f}, S3 {est['S3']/tot:.2f}")


stage_table(inS, "all runs (F§13 P_b population)")
stage_table(inS & (gap >= 1000), "gap >= 1000 (F§14 population)")
# 3-8: local visited fraction vs A, finer bins incl. A >= 6000
print("\n== 3-8: 11x11 visited fraction at the run start vs A (all runs) ==")
for lo, hi in [(0, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 6000), (6000, 10**9)]:
    mk = (A >= lo) & (A < hi) & (vis >= 0)
    print(f"  A {lo}-{hi}: n {mk.sum():8d} vis {vis[mk].mean()/121:.3f}  early(22-99) {(L[mk]<100).mean():.4f}")
