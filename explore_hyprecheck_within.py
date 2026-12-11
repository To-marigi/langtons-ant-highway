"""Exploratory (s5, explore_mines_200000.npz): within-orbit trend of #mines and of P(>=1 mine) over successive G attempts,
EXCLUDING each orbit's successful (final) run, which by construction has no mine and the largest A (terminal bias).
For 1-3 (does a lower-level quantity decrease from attempt to attempt?).  Orbit bootstrap (300)."""
import numpy as np
z = np.load("explore_mines_200000.npz"); RR = z["runs"]; N = RR.shape[0]
orb = np.repeat(np.arange(N), RR.shape[1]); R = RR.reshape(-1, 24); k = (R[:, 0] >= 0) & (R[:, 23] == 1); R = R[k]; orb = orb[k]
j, A, lend, nmis = R[:, 0], R[:, 1].astype(float), R[:, 2], R[:, 5].astype(float)
keep = lend != 114; j, A, nmis, orb = j[keep], A[keep], nmis[keep], orb[keep]
uo, oi = np.unique(orb, return_inverse=True); cnt = np.bincount(oi); m = cnt[oi] >= 3
x = np.log(A); cell = np.unique(oi * 64 + j, return_inverse=True)[1]
rng = np.random.default_rng(4); WB = [rng.multinomial(uo.size, np.ones(uo.size) / uo.size).astype(float) for _ in range(300)]
def sl(y, w, g):
    ww = w[oi[m]]; xx = x[m]; yy = y[m]; gg = g[m]; G = gg.max() + 1
    sw = np.bincount(gg, ww, G); ok = sw > 0; sw = np.where(ok, sw, 1)
    dx = xx - (np.bincount(gg, ww * xx, G) / sw)[gg]; dy = yy - (np.bincount(gg, ww * yy, G) / sw)[gg]
    return (ww * dx * dy).sum() / (ww * dx * dx).sum()
print(f"failed G runs in orbits with >= 3 failed G runs: {m.sum()}")
for nm, y in (("#mines", nmis), ("P(>=2 mines)", (nmis >= 2).astype(float))):
    for gn, g in (("within orbit", oi), ("within orbit x entrance", cell)):
        e = sl(y, np.ones(uo.size), g); bs = np.array([sl(y, w, g) for w in WB])
        print(f"  {nm} vs log A, {gn}: {e:+.4f} [{np.quantile(bs,.025):+.4f},{np.quantile(bs,.975):+.4f}]")
