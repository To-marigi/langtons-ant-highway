"""[explore_gfail_rec.py: copy of explore_entrance_geometry.py with fresh cells flagged -999999 instead of -1, and an
area column; used for the G early-failure analysis (FINDINGS_2 §23).]
Exploratory (not preregistered), s5 sample: why does a bad entrance fail at step ~107, and what separates good from
bad entrances geometrically? For every run whose entrance (30 letters from lastv - 8) is in G or B and that reaches
length 22 (start t0 = lastv + 1 <= T + 50), record the turn letters from time lastv - PRE to the end of the run
(failure, or length 114), the end length, and for the failing read the previous read time of that cell.
G runs: first N_G orbits; B runs: all orbits.
"""
import sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables, member

PRE = 60; MAXL = PRE + 1 + 114; NCH = 256


@njit(cache=True)
def one(cfg, T, legal, good, bad, G, g, lastt, hist, ldo, runs, lets, nr, doG):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    H = hist.size
    for t in range(T + 300):
        if t == lastv + 1: slot = -1; area_s = area
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0: area += 1
        tr = 1 if c == 0 else 0
        hist[t % H] = tr
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21 and lastv + 1 <= T + 50 and lastv - PRE >= 0:
                code = np.int64((h >> np.uint64(1)) & mask)
                cl = 0 if (doG and member(code, good)) else (1 if member(code, bad) else -1)
                if cl >= 0 and nr[0] < runs.shape[0]:
                    slot = nr[0]; nr[0] += 1
                    runs[slot, 0] = cl; runs[slot, 1] = -1; runs[slot, 2] = -2; runs[slot, 3] = code >> 15
                    runs[slot, 4] = code & 32767; runs[slot, 5] = area_s
                    for j in range(lastv - PRE, t + 1):          # letters at times lastv-PRE .. t (inclusive)
                        lets[slot, j - (lastv - PRE)] = hist[j % H]
            if slot >= 0 and runs[slot, 1] < 0:
                lets[slot, t - (lastv - PRE)] = tr
                if ill:
                    runs[slot, 1] = l; runs[slot, 2] = lastv - lt if lt >= 0 else -999999
                elif l == 113:
                    runs[slot, 1] = 114
            if ill: lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40: return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, bad, G, runs, lets, nr, nG):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); hist = np.zeros(512, np.uint8)
        ldo = np.zeros(1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, bad, G, g, lastt, hist, ldo, runs[i], lets[i], nr[i], i < nG)


if __name__ == "__main__":
    mode = sys.argv[1]                                   # "G N" : G runs on the first N orbits; "B" : B runs on all
    legal, good, bad, known = tables()
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    if mode == "G": cf = cf[:int(sys.argv[2])]; nG = cf.size; CAPR = 48
    else: nG = 0; CAPR = 8
    M = cf.size
    runs = np.full((M, CAPR, 6), -3, np.int32); lets = np.full((M, CAPR, MAXL), 9, np.uint8); nr = np.zeros((M, 1), np.int64)
    t0 = time.time(); batch(cf, T[cf], legal, good, bad, 1024, runs, lets, nr, nG)
    print(f"{M} orbits {time.time() - t0:.0f}s, max runs {int(nr.max())}, overflow {int((nr[:, 0] >= CAPR).sum())}")
    oi, si = np.nonzero(runs[:, :, 0] >= 0)
    np.savez_compressed(f"explore_gfail_{mode}.npz", orbit=oi, runs=runs[oi, si], lets=lets[oi, si])
