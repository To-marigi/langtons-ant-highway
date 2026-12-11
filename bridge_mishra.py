"""Bridge measurement (PREREG_bridge.md): A(t) for the ant on an i.i.d. random background,
each cell black with probability q = r/(1+r) (Mishra et al. CR configuration, left rotator = black).
The colour of a cell is drawn on its first visit (equivalent to an i.i.d. field).
Unconditional mean <A(t)> over N realizations per r; fit log<A> vs log t on [1e3, 1e5]."""
import sys, json, time
import numpy as np
from numba import njit, prange

G = 2048; O = G // 2; EDGE = 1000; TMAX = 100_000
TS = np.unique(np.round(np.logspace(1, 5, 60)).astype(np.int64))


@njit(cache=True)
def one(q, seed, ts, out):
    np.random.seed(seed)
    col = np.zeros((G, G), np.uint8); vis = np.zeros((G, G), np.uint8)
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; a = 0; k = 0
    for t in range(1, ts[-1] + 1):
        if vis[O + y, O + x] == 0:
            vis[O + y, O + x] = 1; a += 1
            col[O + y, O + x] = 1 if np.random.random() < q else 0
        c = col[O + y, O + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        col[O + y, O + x] = 1 - c
        x += DX[d]; y += DY[d]
        if abs(x) >= EDGE or abs(y) >= EDGE:
            return 1
        while k < ts.size and ts[k] == t:
            out[k] = a; k += 1
    return 0


@njit(parallel=True, cache=True)
def batch(q, seeds, ts, out, edge):
    for i in prange(seeds.size):
        edge[i] = one(q, seeds[i], ts, out[i])


def fit(t, A, lo, hi):
    m = (t >= lo) & (t <= hi)
    return np.polyfit(np.log(t[m]), np.log(A[m]), 1)[0]


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    rng = np.random.default_rng(20261207)
    res = {}
    for name, r in (("r=0 (control)", 0.0), ("r=1/8", 1/8), ("r=1/3", 1/3), ("r=1", 1.0)):
        q = r / (1 + r)
        n = 1 if r == 0 else N
        seeds = rng.integers(1, 2**31 - 1, n).astype(np.int64)
        out = np.zeros((n, TS.size), np.int64); edge = np.zeros(n, np.int64)
        t0 = time.time(); batch(q, seeds, TS, out, edge); sec = time.time() - t0
        A = out.mean(0).astype(float); t = TS.astype(float)
        g = fit(t, A, 1e3, 1e5)
        loc = {f"[1e{a},1e{a+1}]": round(fit(t, A, 10**a, 10**(a+1)), 4) for a in (1, 2, 3, 4)}
        entry = dict(r=r, q=q, N=n, edge=int(edge.sum()), seconds=round(sec, 1), gamma_1e3_1e5=round(g, 4),
                     local_slopes=loc, A_mean_at=dict(zip([int(v) for v in TS[::10]], [float(v) for v in A[::10]])))
        if n > 1:
            bs = []
            for _ in range(1000):
                s = rng.integers(0, n, n)
                bs.append(fit(t, out[s].mean(0).astype(float), 1e3, 1e5))
            entry["gamma_CI95"] = [round(float(np.quantile(bs, .025)), 4), round(float(np.quantile(bs, .975)), 4)]
            entry["in_[0.845,0.905]"] = bool(0.845 <= g <= 0.905)
        res[name] = entry
        print(name, json.dumps(entry), flush=True)
    json.dump(res, open("bridge_mishra.json", "w"), indent=1)
