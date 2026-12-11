"""Exploratory (not preregistered): live long-term memory along an orbit.

By reversibility the board holds the whole past; once captured, the highway re-reads only cells it wrote at most
116 steps before (highway_gaps.py: re-read gaps 4..116). Call a re-read with gap > 116 a *long re-read*: the ant
consults the record left by the chaos. At time t, the *live record* L(t) is the number of cells that are older than
116 steps at t and will be read again later (a function of the state, since the future is determined by it).
Capture means L stays 0. We measure, on the first N orbits of the s5 sample (run to T + 300):
  * t_last - T: time of the last long re-read relative to the capture time T (trans_n5.npy);
  * L(t) at fixed lags before T, and the share of orbits with L = 0 there;
  * L(t) / A(t) at fractions of T; the share of chaos time (t < T) with L = 0.
Usage: python explore_live.py N
"""
import sys
import numpy as np
from numba import njit, prange

GAP = 116
LAGS = np.array([0, 25, 50, 100, 200, 500, 1000, 2000, 5000], np.int64)
FR = np.array([0.1, 0.25, 0.5, 0.75, 0.9, 1.0])


@njit(cache=True)
def one(cfg, T, G, out_l, out_lf, out_af, out):
    o = G // 2; n = T + 300
    g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32)
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    diff = np.zeros(n + 2, np.int64); area = np.zeros(n + 1, np.int64)
    x = 0; y = 0; d = 0; a = 0; tlast = -1
    for t in range(n):
        s = lastt[o + y, o + x]
        if s < 0: a += 1
        elif t - s > GAP:
            diff[s + GAP + 1] += 1; diff[t] -= 1; tlast = t     # old and pending on [s + GAP + 1, t)
        area[t] = a
        c = g[o + y, o + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 2 or abs(y) > o - 2: out[0] = -9; return
    L = np.cumsum(diff)
    for k in range(LAGS.size):
        t = T - LAGS[k]
        out_l[k] = L[t] if t >= 0 else -1
    for k in range(FR.size):
        t = min(int(FR[k] * T), n - 1)
        out_lf[k] = L[t]; out_af[k] = area[t]
    z = 0
    for t in range(T):
        if L[t] == 0: z += 1
    out[0] = tlast; out[1] = z; out[2] = L[:T].max() if T > 0 else 0


@njit(parallel=True, cache=True)
def batch(cf, Ts, G, out_l, out_lf, out_af, out):
    for i in prange(cf.size):
        one(cf[i], Ts[i], G, out_l[i], out_lf[i], out_af[i], out[i])


def main(N):
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    Ts = T[cf]
    out_l = np.zeros((N, LAGS.size), np.int64); out_lf = np.zeros((N, FR.size), np.int64)
    out_af = np.zeros((N, FR.size), np.int64); out = np.zeros((N, 3), np.int64)
    batch(cf, Ts, 2048, out_l, out_lf, out_af, out)
    ok = out[:, 0] != -9
    print(f"orbits {N}, edge {int((~ok).sum())}; T median {np.median(Ts):.0f}")
    dl = out[ok, 0] - Ts[ok]
    print("t_last - T: quantiles 0/1/50/99/100 %:", [int(np.percentile(dl, q)) for q in (0, 1, 50, 99, 100)],
          f"; share <= 0: {np.mean(dl <= 0):.4f}; share in [-120, 0]: {np.mean((dl >= -120) & (dl <= 0)):.4f}")
    big = ok & (Ts >= 3000)
    print(f"L(T - lag) (orbits with T >= 3000: {int(big.sum())}): lag -> median, mean, share L == 0")
    for k, lag in enumerate(LAGS):
        v = out_l[big, k]
        print(f"   {lag:5d}: median {np.median(v):.0f}, mean {v.mean():.1f}, L==0 {np.mean(v == 0):.3f}")
    print("L / A at fractions of T (orbits with T >= 3000): fraction -> median L, median A, median L/A")
    for k, f in enumerate(FR):
        Lk = out_lf[big, k]; Ak = out_af[big, k]
        print(f"   {f:.2f}: L {np.median(Lk):.0f}, A {np.median(Ak):.0f}, L/A {np.median(Lk / np.maximum(Ak, 1)):.3f}")
    zf = out[big, 1] / Ts[big]
    print(f"share of chaos time with L == 0: median {np.median(zf):.3f}, mean {zf.mean():.3f}; max L over chaos: median {np.median(out[big, 2]):.0f}")
    np.savez_compressed(f"explore_live_{N}.npz", cfg=cf, T=Ts, out_l=out_l, out_lf=out_lf, out_af=out_af, out=out)


if __name__ == "__main__":
    main(int(sys.argv[1]))
