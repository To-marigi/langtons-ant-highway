"""Parameter closure for the stretched exponential.
For each time t on a grid, sample survivors (configs with transient T > t) and measure the mean
number of distinct visited cells A(t). Then test  -ln S(t) = lam * Abar(t) + const  and compare
lam with the A-clock hazard measured directly (~1.35e-3); fit Abar = a t^alpha and assemble
tau = (lam a)^(-1/alpha) for comparison with the fitted tau ~ 2900, beta ~ 0.654."""
import numpy as np
from numba import njit, prange
from nucleation_area import area_at

@njit(parallel=True, cache=True)
def areas(cfgs, t, n, G):
    out = np.zeros(cfgs.size, np.int64)
    for i in prange(cfgs.size):
        out[i] = area_at(cfgs[i], n, t, G)
    return out

T = np.load("trans_n5.npy").astype(np.int64)
Ts = np.sort(T); N = Ts.size
def S(x): return (N - np.searchsorted(Ts, x, side="right")) / N
rng = np.random.default_rng(11)
grid = np.array([3000, 5000, 7000, 10000, 14000, 20000, 28000, 40000, 56000, 80000, 110000])
M = 400
Abar = []; Ase = []
for t in grid:
    surv = np.nonzero(T > t)[0]
    pick = rng.choice(surv, min(M, surv.size), replace=False).astype(np.int64)
    A = areas(pick, int(t), 5, 1024)
    Abar.append(A.mean()); Ase.append(A.std() / np.sqrt(A.size))
    print(f"t={t:6d} survivors={surv.size:9d} S={S(t):.3e}  Abar={A.mean():8.1f} +- {A.std()/np.sqrt(A.size):5.1f}", flush=True)
Abar = np.array(Abar); y = -np.log(np.array([S(t) for t in grid]))
print("\nlocal slope d(-lnS)/dAbar  (compare A-clock hazard ~1.32-1.40e-3):")
for i in range(len(grid) - 1):
    print(f"  {grid[i]:6d}-{grid[i+1]:6d}: {(y[i+1]-y[i])/(Abar[i+1]-Abar[i]):.3e}")
m = grid >= 10000
lam, c0 = np.polyfit(Abar[m], y[m], 1)
alpha, lna = np.polyfit(np.log(grid[m]), np.log(Abar[m]), 1)
a = np.exp(lna)
tau_pred = (lam * a) ** (-1 / alpha)
print(f"\nfit t>=10k:  -lnS = {lam:.3e} * Abar + {c0:.3f}")
print(f"Abar ~ {a:.3f} * t^{alpha:.3f}")
print(f"assembled: beta_pred = alpha = {alpha:.3f}  (fitted beta 0.654)")
print(f"assembled: tau_pred = (lam*a)^(-1/alpha) = {tau_pred:.0f}  (fitted tau ~2926; constant offset c0 ignored)")
# with offset: -lnS = lam*a*t^alpha + c0  -> compare at t=10k..110k
pred = lam * a * grid ** alpha + c0
print("check -lnS: t, measured, assembled:", [(int(g), round(float(u), 3), round(float(p), 3)) for g, u, p in zip(grid, y, pred)])
