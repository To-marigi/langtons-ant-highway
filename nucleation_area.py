"""Prediction B': is the number of distinct visited cells at capture exponentially distributed?
For a random sample of n=5 configurations, count distinct cells visited during [0, transient)."""
import numpy as np
from numba import njit, prange

@njit(cache=True)
def area_at(cfg, n, T, G):
    g = np.zeros((G, G), np.uint8); vis = np.zeros((G, G), np.uint8)
    o = G // 2; h = n // 2
    for i in range(n * n):
        if (cfg >> i) & 1:
            g[o + i // n - h, o + i % n - h] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; a = 0
    for t in range(T):
        if vis[o + y, o + x] == 0:
            vis[o + y, o + x] = 1; a += 1
        c = g[o + y, o + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        x += DX[d]; y += DY[d]
    return a

@njit(parallel=True, cache=True)
def batch(cfgs, Ts, n, G):
    out = np.zeros(cfgs.size, np.int64)
    for i in prange(cfgs.size):
        out[i] = area_at(cfgs[i], n, Ts[i], G)
    return out

if __name__ == "__main__":
    t = np.load("trans_n5.npy").astype(np.int64)
    rng = np.random.default_rng(7)
    M = 200_000
    cfg = rng.choice(t.size, M, replace=False)
    # add the 200 longest transients too, flagged separately
    A = batch(cfg.astype(np.int64), t[cfg], 5, 1024)
    np.save("area_sample_n5.npy", np.stack([cfg, t[cfg], A]))
    As = np.sort(A); N = As.size
    def S(x): return (N - np.searchsorted(As, x, side="right")) / N
    print("area quantiles 50/90/99/99.9:", [int(np.quantile(A, q)) for q in (.5, .9, .99, .999)], "max", A.max())
    print("   a        S(a)      local rate dlnS/da*1e3     local loglog slope")
    grid = [200, 400, 600, 800, 1000, 1300, 1600, 2000, 2500, 3000, 3500, 4000, 5000]
    for a, b in zip(grid[:-1], grid[1:]):
        sa, sb = S(a), S(b)
        if sb == 0: break
        print(f"{a:6d} {sa:.3e}   {(np.log(sb)-np.log(sa))/(b-a)*1e3:8.3f}        {(np.log(sb)-np.log(sa))/(np.log(b)-np.log(a)):7.2f}")
    # same-shape check for time, on the same sample
    Ts = np.sort(t[cfg])
    print("corr(log T, log A) =", np.corrcoef(np.log(t[cfg]), np.log(A))[0, 1])
    b, a0 = np.polyfit(np.log(t[cfg][t[cfg] > 5000]), np.log(A[t[cfg] > 5000]), 1)
    print("A ~ T^%.3f across configs (T>5000)" % b)
