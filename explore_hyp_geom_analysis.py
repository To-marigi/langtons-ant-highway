"""Analysis of explore_hyp_geom_200000.npz (exploratory, s5): hypotheses 3-3, 3-4, 3-8.
Population: G runs on the main path at 22, A in [1000, 6000).  Linear probability with entrance fixed effects;
orbit bootstrap (300).  Question for each covariate z: (i) does z predict failure? (ii) does z rise with log A?
(iii) how much of the log-A slope of success remains after controlling z (and all covariates jointly)?
"""
import numpy as np

z = np.load("explore_hyp_geom_200000.npz"); RR = z["runs"]; N = RR.shape[0]
orb = np.repeat(np.arange(N), RR.shape[1]); R = RR.reshape(-1, 12); k = R[:, 0] >= 0; R = R[k]; orb = orb[k]
j, A, lend, nmis, fq, cosv, dist, fa, ba, per, v21, rg = R.T
succ = (lend == 114).astype(float)
S = (A >= 1000) & (A < 6000)
X = {"logA": np.log(A.astype(float)), "inward cos": cosv / 1000, "fwd-box visited": fa / 225., "back-box visited": ba / 225.,
     "fwd-back": (fa - ba) / 225., "roughness P/(2 sqrt(pi A))": per / (2 * np.sqrt(np.pi * A)),
     "21x21 visited": v21 / 441., "dist/Rg": dist / 1000, "Rg/sqrt(A/pi)": (rg / 1000) / np.sqrt(A / np.pi)}
print(f"runs {len(R)}, in S {S.sum()}, success {succ[S].mean():.4f}")
uo, oi = np.unique(orb[S], return_inverse=True); NO = uo.size
rng = np.random.default_rng(3); WB = [rng.multinomial(NO, np.ones(NO) / NO).astype(float) for _ in range(300)]
jj = j[S]; y = succ[S]


def fe_ols(cols, w):
    """OLS of y on cols with entrance fixed effects (within-entrance demeaning), weights w per run"""
    M = np.column_stack([X[c][S] for c in cols]); yy = y.copy()
    sw = np.bincount(jj, w); Md = M.copy()
    for i in range(M.shape[1]):
        Md[:, i] = M[:, i] - (np.bincount(jj, w * M[:, i]) / sw)[jj]
    yd = yy - (np.bincount(jj, w * yy) / sw)[jj]
    WM = Md * w[:, None]
    return np.linalg.solve(Md.T @ WM, WM.T @ yd)


def show(cols, label):
    e = fe_ols(cols, np.ones(S.sum())); bs = np.array([fe_ols(cols, w[oi]) for w in WB])
    s = "; ".join(f"{c} {e[i]:+.4f} [{np.quantile(bs[:, i], .025):+.4f},{np.quantile(bs[:, i], .975):+.4f}]" for i, c in enumerate(cols))
    print(f"  {label:28s} {s}")
    return e[0]


print("\nmeans by A bin [1000,1500,2000,3000,6000):")
b = np.digitize(A, [1000, 1500, 2000, 3000, 6000]) - 1
for c in X:
    if c == "logA": continue
    print(f"  {c:28s}", [round(float(X[c][S & (b == q)].mean()), 3) for q in range(4)])
print("  success                     ", [round(float(succ[S & (b == q)].mean()), 3) for q in range(4)])

print("\n(i) success on z (entrance FE), (ii) z on logA (entrance FE):")
yy0 = y
for c in X:
    if c == "logA": continue
    show([c], f"success ~ {c}")
print()
for c in X:
    if c == "logA": continue
    y = X[c][S]; show(["logA"], f"{c} ~ logA")
y = yy0
print("\n(iii) logA slope of success, alone and with controls:")
b0 = show(["logA"], "alone")
for c in X:
    if c == "logA": continue
    bc = show(["logA", c], f"+ {c}"); print(f"      -> logA slope kept: {bc / b0:.2f}")
ball = show(["logA"] + [c for c in X if c not in ("logA", "fwd-back")], "+ all"); print(f"      -> logA slope kept: {ball / b0:.2f}")
# share of runs whose highway direction points into the debris (cos > 0)
print(f"\nP(inward cos > 0) = {(cosv[S] > 0).mean():.3f};  success | cos>0 {succ[S][cosv[S] > 0].mean():.4f}, | cos<=0 {succ[S][cosv[S] <= 0].mean():.4f}")
