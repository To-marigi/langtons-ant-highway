"""Attempt-rate x success-probability decomposition of the capture rate (PREREG_attempts.md).
Per orbit: every legal run (Ke's L10 windows, as in ke_lockin.py) of length >= 52 is recorded with
its length, the explored area at its start, and, if it reaches 104 steps, its drift v and the exit
distance k_exit (periods until p(a)+k v leaves the black-cell bbox at time a, widened by 20).
The black bbox at time a is reconstructed at time a+104 by undoing the 104 flips of the run.
The final (unterminated) run is the success; the others are failures.
The first run starts at a = 9 (windows before t = 9 are not defined).
"""
import sys, json, time
import numpy as np
from numba import njit, prange
from ke_cert import standard_word, code

CAP = 64; MARGIN = 20; LMIN = 52


@njit(cache=True)
def one(cfg, T, legal, G, runs, info):
    # runs[j] = (len, area_start, kexit, nonhw)  ; last row used for the final run
    g = np.zeros((G, G), np.uint8); vis = np.zeros((G, G), np.uint8)
    o = G // 2
    for i in range(25):
        if (cfg >> i) & 1:
            g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    rx = np.zeros(104, np.int64); ry = np.zeros(104, np.int64)
    x = 0; y = 0; d = 0; cd = 0; area = 0
    mnx = -2; mxx = 2; mny = -2; mxy = 2
    lastv = 8; area_start = 0; kex = -1; nonhw = 0
    nr = 0; over = 0
    A_T = 0
    for t in range(T + 300):
        a = lastv + 1
        if t == a: area_start = area; kex = -1; nonhw = 0
        if t - a == 104:
            # p(a) is rx/ry at ring index a % 104 ; undo the flips of steps a..a+103 to get black bbox at a
            ax = rx[a % 104]; ay = ry[a % 104]
            vx = x - ax; vy = y - ay
            if abs(vx) == 2 and abs(vy) == 2:
                for j in range(104):
                    g[o + ry[j], o + rx[j]] ^= 1
                bx0 = 1 << 30; bx1 = -(1 << 30); by0 = 1 << 30; by1 = -(1 << 30)
                for yy in range(mny - 1, mxy + 2):
                    for xx in range(mnx - 1, mxx + 2):
                        if g[o + yy, o + xx]:
                            if xx < bx0: bx0 = xx
                            if xx > bx1: bx1 = xx
                            if yy < by0: by0 = yy
                            if yy > by1: by1 = yy
                for j in range(104):
                    g[o + ry[j], o + rx[j]] ^= 1
                if bx1 < bx0:
                    kex = 0
                else:
                    bx0 -= MARGIN; bx1 += MARGIN; by0 -= MARGIN; by1 += MARGIN
                    k = 0; px = ax; py = ay
                    while bx0 <= px <= bx1 and by0 <= py <= by1:
                        k += 1; px += vx; py += vy
                    kex = k
            else:
                nonhw = 1
        if t == T: A_T = area
        if vis[o + y, o + x] == 0:
            vis[o + y, o + x] = 1; area += 1
        rx[t % 104] = x; ry[t % 104] = y
        c = g[o + y, o + x]
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9 and not legal[cd]:
            run = t - lastv - 1
            if run >= LMIN:
                if nr < CAP - 1:
                    runs[nr, 0] = run; runs[nr, 1] = area_start; runs[nr, 2] = kex; runs[nr, 3] = nonhw
                    nr += 1
                else:
                    over += 1
            lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40:
            info[1] = -1; return
        if x < mnx: mnx = x
        if x > mxx: mxx = x
        if y < mny: mny = y
        if y > mxy: mxy = y
    # final run
    runs[CAP - 1, 0] = (T + 300) - lastv - 1; runs[CAP - 1, 1] = area_start
    runs[CAP - 1, 2] = kex; runs[CAP - 1, 3] = nonhw
    info[0] = nr; info[1] = over; info[2] = A_T; info[3] = lastv


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, G, runs, info):
    for i in prange(cfgs.size):
        one(cfgs[i], Ts[i], legal, G, runs[i], info[i])


if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    W = standard_word()
    legal = np.zeros(1024, np.bool_)
    for c in {code((W + W)[i:i + 10]) for i in range(104)}: legal[c] = True
    T = np.load("trans_n5.npy").astype(np.int64)
    rng = np.random.default_rng(11)
    cf = rng.choice(T.size, M, replace=False).astype(np.int64)
    runs = np.full((M, CAP, 4), -1, np.int64); info = np.zeros((M, 4), np.int64)
    t0 = time.time()
    batch(cf, T[cf], legal, 1024, runs, info)
    print(f"{M} orbits in {time.time()-t0:.0f}s; overflow orbits {int((info[:,1]>0).sum())}", flush=True)
    np.savez_compressed(f"attempts_{M}.npz", cfg=cf, T=T[cf], runs=runs, info=info)
