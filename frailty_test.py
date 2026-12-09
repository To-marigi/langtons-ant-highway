"""Frailty test on the explored-cell clock (area_sample_n5.npy: 200k random 5x5 configs, A_cap).
Left-truncate at a0 (survivors with A > a0), x = A - a0. Fit by maximum likelihood:
  exponential:      S(x) = exp(-lam x)                          (constant hazard)
  gamma frailty:    S(x) = (1 + th lam x)^(-1/th)               (Lomax; hazard lam/(1+th lam x))
  Weibull (aging):  S(x) = exp(-(x/s)^k)                         (hazard varies with x, same for all)
Compare log-likelihoods, and observed vs predicted hazard per 1000 new cells in bins."""
import numpy as np, json, sys
from scipy.optimize import minimize
A = np.load("area_sample_n5.npy")[2].astype(float)
res = {}
for a0 in [1000, 1600]:
    x = A[A > a0] - a0; n = len(x)
    def nll_exp(p): l = np.exp(p[0]); return -(n*np.log(l) - l*x.sum())
    def nll_lomax(p):
        l, th = np.exp(p)
        return -(n*np.log(l) - (1/th + 1)*np.log1p(th*l*x).sum())
    def nll_weib(p):
        s, k = np.exp(p)
        z = x/s
        return -(n*np.log(k/s) + (k-1)*np.log(np.maximum(z,1e-300)).sum() - (z**k).sum())
    e = minimize(nll_exp, [np.log(1/x.mean())], method="Nelder-Mead")
    lo = minimize(nll_lomax, [np.log(1/x.mean()), np.log(0.1)], method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-10, maxiter=4000))
    we = minimize(nll_weib, [np.log(x.mean()), 0.0], method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-10, maxiter=4000))
    lamE = np.exp(e.x[0]); lamL, th = np.exp(lo.x); sW, kW = np.exp(we.x)
    # binned hazard per 1000 new cells: events in bin / exposure in bin
    edges = np.array([0, 300, 600, 1000, 1500, 2000, 3000, 5000]) 
    rows = []
    for b0, b1 in zip(edges[:-1], edges[1:]):
        at = x > b0
        if at.sum() < 30: break
        ev = ((x > b0) & (x <= b1)).sum()
        expo = np.clip(x[at], b0, b1).sum() - b0*at.sum()
        h = ev/expo*1e3; se = np.sqrt(ev)/expo*1e3
        mid = (b0+b1)/2
        # model hazards averaged over bin by -dlnS
        def avg(Sfun): return (np.log(Sfun(b0)) - np.log(Sfun(b1)))/(b1-b0)*1e3
        hL = avg(lambda u: (1+th*lamL*u)**(-1/th)); hW = avg(lambda u: np.exp(-(u/sW)**kW))
        rows.append(dict(bin=[int(a0+b0), int(a0+b1)], at_risk=int(at.sum()), events=int(ev),
                         obs=round(h,3), se=round(se,3), exp=round(lamE*1e3,3), gamma=round(hL,3), weibull=round(hW,3)))
    res[a0] = dict(n=n, exp=dict(lam=lamE*1e3, nll=e.fun), gamma=dict(lam=lamL*1e3, theta=th, nll=lo.fun),
                   weibull=dict(scale=sW, k=kW, nll=we.fun),
                   LR_gamma_vs_exp=2*(e.fun-lo.fun), LR_weib_vs_exp=2*(e.fun-we.fun), bins=rows)
    print(f"a0={a0}: n={n}  exp lam={lamE*1e3:.3f}/1000  | gamma lam={lamL*1e3:.3f} theta={th:.3f} "
          f"(LR vs exp {2*(e.fun-lo.fun):.1f}) | weibull k={kW:.3f} (LR vs exp {2*(e.fun-we.fun):.1f})")
    for r in rows: print("   ", r)
json.dump(res, open("frailty_test.json", "w"), indent=1, default=float)
