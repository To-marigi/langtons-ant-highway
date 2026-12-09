"""Orbit families over the WHOLE 5x5 census.
For each configuration A record only its FIRST forward hit (smallest t >= 1 whose state is a
5x5-window configuration B up to translation + rotation). That suffices for connectivity: every
later hit of A is a hit of B, because B's orbit is A's orbit from time t.
Families = connected components of the graph A -> first_hit(A).
Grids are reused per thread (cleared over the visited bbox).
Output: firsthit_n5.npz (hit cfg or -1, shift t), family_n5.npy (root id per cfg), stats json.
"""
import sys, json, time
import numpy as np
from numba import njit, prange
from orbit_family import canon, N, H, G, O


@njit(parallel=True, cache=True)
def first_hits(T, nthr, hitc, hitt, edge):
    total = T.shape[0]
    per = (total + nthr - 1) // nthr
    for th in prange(nthr):
        g = np.zeros((G, G), np.uint8)
        DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
        lo = th * per; hi = min(total, lo + per)
        for cfg in range(lo, hi):
            nb = 0
            for i in range(N * N):
                if (cfg >> i) & 1:
                    g[O + i // N - H, O + i % N - H] = 1; nb += 1
            x = 0; y = 0; d = 0
            mnx = -H; mxx = H; mny = -H; mxy = H
            hitc[cfg] = -1; hitt[cfg] = 0
            tmax = T[cfg] + 104
            for t in range(1, tmax + 1):
                c = g[O + y, O + x]
                d = (d + 1) & 3 if c == 0 else (d + 3) & 3
                g[O + y, O + x] = 1 - c
                nb += 1 if c == 0 else -1
                x += DX[d]; y += DY[d]
                if x < mnx: mnx = x
                if x > mxx: mxx = x
                if y < mny: mny = y
                if y > mxy: mxy = y
                if abs(x) > O - 8 or abs(y) > O - 8:
                    edge[cfg] = 1; break
                if nb <= N * N:
                    k = 0
                    for dy in range(-H, H + 1):
                        for dx in range(-H, H + 1):
                            k += g[O + y + dy, O + x + dx]
                    if k == nb:
                        hitc[cfg] = canon(g, x, y, d); hitt[cfg] = t
                        break
            for yy in range(mny - 1, mxy + 2):
                for xx in range(mnx - 1, mxx + 2):
                    g[O + yy, O + xx] = 0
    return 0


def roots(hitc):
    n = hitc.shape[0]
    p = np.arange(n, dtype=np.int64)
    # parent pointer = first hit; follow to the end of the chain (a config with no hit)
    par = np.where(hitc >= 0, hitc, np.arange(n)).astype(np.int64)
    # pointer jumping
    for _ in range(64):
        nxt = par[par]
        if np.array_equal(nxt, par): break
        par = nxt
    return par


if __name__ == "__main__":
    T = np.load("trans_n5.npy").astype(np.int64)
    n = T.shape[0]
    hitc = np.empty(n, np.int64); hitt = np.empty(n, np.int64); edge = np.zeros(n, np.uint8)
    t0 = time.time()
    first_hits(T, int(sys.argv[1]) if len(sys.argv) > 1 else 64, hitc, hitt, edge)
    sec = time.time() - t0
    print(f"first hits computed in {sec:.0f}s; edge aborts {int(edge.sum())}", flush=True)
    has = hitc >= 0
    bad = int((T[hitc[has]] != T[has] - hitt[has]).sum())
    print(f"configs with a hit: {int(has.sum())}; consistency violations: {bad}", flush=True)
    np.savez_compressed("firsthit_n5.npz", hitc=hitc, hitt=hitt)
    # a chain A -> B -> ... ends at a config without a hit; cycles are impossible
    # (T strictly decreases along edges: T[B] = T[A] - t < T[A]); so the root is well defined
    root = roots(hitc)
    np.save("family_n5.npy", root)
    fam_ids, fam_size = np.unique(root, return_counts=True)
    res = dict(n=n, seconds=round(sec), n_hit=int(has.sum()), consistency_bad=bad,
               n_families=int(len(fam_ids)), largest=int(fam_size.max()),
               size_hist={int(k): int(v) for k, v in zip(*np.unique(fam_size, return_counts=True))})
    # effective sample size in the tail: distinct families among configs with T > t
    tail = {}
    for t in [10000, 20000, 50000, 100000, 150000, 200000]:
        m = T > t
        tail[t] = dict(configs=int(m.sum()), families=int(len(np.unique(root[m]))))
    res["tail"] = tail
    print(json.dumps(res, indent=1))
    json.dump(res, open("orbit_family_all.json", "w"), indent=1)
