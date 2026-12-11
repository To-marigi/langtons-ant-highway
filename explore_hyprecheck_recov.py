"""Exploratory (not preregistered), s5 sample (seed 11, 200,000 orbits), hypothesis 2-1 with a like-for-like baseline:
natural recovery time (only G runs recorded, cap 160; capture start recorded separately) of GOOD-entrance runs that fail, = (start of the next run that reaches 114) - (failing read time),
by A_birth bin and failure length band (22-99, 100-113).  F§19's broken-G-success recovery (tau - l) is the comparison.
"""
import time
import numpy as np
from numba import njit, prange
from fate_confirm import tables, member

CAP = 160; NCH = 256


@njit(cache=True)
def one(cfg, T, legal, good, G, g, lastt, runs, nr, tcap):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; a_birth = 0; slot = -1
    mask = np.uint64((1 << 30) - 1)
    for t in range(T + 300):
        if t == lastv + 1: a_birth = area; slot = -1
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0: area += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21:
                code = np.int64((h >> np.uint64(1)) & mask)
                if member(code, good) and nr[0] < CAP:
                    slot = nr[0]; nr[0] += 1
                    runs[slot, 0] = lastv + 1; runs[slot, 1] = a_birth; runs[slot, 2] = -1; runs[slot, 3] = 1
            if not ill and l == 113:
                if slot >= 0 and runs[slot, 2] < 0: runs[slot, 2] = 114
                tcap[0] = lastv + 1
                return
            if ill:
                if slot >= 0 and runs[slot, 2] < 0: runs[slot, 2] = l
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40: return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, G, runs, nr, tcap):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, G, g, lastt, runs[i], nr[i], tcap[i])


if __name__ == "__main__":
    legal, good, bad, known = tables()
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    runs = np.full((cf.size, CAP, 4), -2, np.int64); nr = np.zeros((cf.size, 1), np.int64); tcap = np.full((cf.size, 1), -1, np.int64)
    t0 = time.time(); batch(cf, T[cf], legal, good, 1024, runs, nr, tcap)
    print(f"{cf.size} orbits {time.time() - t0:.0f}s, overflow {int((nr[:, 0] >= CAP).sum())}")
    rec = {(0, 22): [], (0, 100): []}; ab = {(0, 22): [], (0, 100): []}; nocap = 0
    for i in range(cf.size):
        rr = runs[i, :min(nr[i, 0], CAP)]
        tc = tcap[i, 0]
        if tc < 0: nocap += 1; continue
        for a in range(len(rr)):
            if rr[a, 2] < 22 or rr[a, 2] == 114: continue
            key = (0, 100) if rr[a, 2] >= 100 else (0, 22)
            rec[key].append(tc - (rr[a, 0] + rr[a, 2])); ab[key].append(rr[a, 1])
    print(f"orbits without a run reaching 114: {nocap}")
    bins = ((0, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 10**9))
    f19 = {(0, 500): 1454, (500, 1000): 2152, (1000, 2000): 3013, (2000, 4000): 3829, (4000, 10**9): 4574}
    for key, nm in (((0, 22), "natural G failure, length 22-99"), ((0, 100), "natural G failure, length 100-113")):
        r = np.array(rec[key]); a = np.array(ab[key])
        print(f"\n{nm}: n {r.size}, median {np.median(r):.0f}, P(<200) {np.mean(r < 200):.3f}")
        for lo, hi in bins:
            m = (a >= lo) & (a < hi)
            if m.sum(): print(f"   A_birth {lo}-{hi}: n {m.sum():7d} median {np.median(r[m]):6.0f}  P(<200) {np.mean(r[m] < 200):.3f}"
                              f"   | F§19 broken G success median {f19[(lo, hi)]}")
    print("\nF§19 broken G success overall: median 1,828, P(<200) 0.2418")
