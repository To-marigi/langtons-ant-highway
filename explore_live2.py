"""Exploratory: rate of long re-reads (gap > 116) and of fresh reads per step, by time before capture T
(windows of 100 steps ending at T - lag), on the first N s5 orbits with T >= 6000; uncensored by the future."""
import sys
import numpy as np
from numba import njit, prange
GAP = 116; W = 100
LAGS = np.array([-200, -100, 0, 100, 200, 300, 500, 1000, 1500, 2000, 3000, 4000, 5000], np.int64)

@njit(cache=True)
def one(cfg, T, G, lr, fr):
    o = G // 2; n = T + 300
    g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32)
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    lng = np.zeros(n, np.int8); fre = np.zeros(n, np.int8)
    x = 0; y = 0; d = 0
    for t in range(n):
        s = lastt[o + y, o + x]
        if s < 0: fre[t] = 1
        elif t - s > GAP: lng[t] = 1
        c = g[o + y, o + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        x += DX[d]; y += DY[d]
    for k in range(LAGS.size):
        e = T - LAGS[k]; b = e - W
        lr[k] = lng[b:e].sum(); fr[k] = fre[b:e].sum()

@njit(parallel=True, cache=True)
def batch(cf, Ts, lr, fr):
    for i in prange(cf.size): one(cf[i], Ts[i], 2048, lr[i], fr[i])

T = np.load("trans_n5.npy").astype(np.int64)
cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:int(sys.argv[1])]
cf = cf[T[cf] >= 6000]; Ts = T[cf]
lr = np.zeros((cf.size, LAGS.size), np.int64); fr = np.zeros_like(lr)
batch(cf, Ts, lr, fr)
print(f"orbits with T >= 6000: {cf.size}; per-step rates in the 100-step window ending at T - lag")
for k, lag in enumerate(LAGS):
    print(f"   lag {lag:5d}: long re-reads {lr[:, k].mean() / W:.3f}  (orbits with none {np.mean(lr[:, k] == 0):.3f}),  fresh reads {fr[:, k].mean() / W:.3f}")
