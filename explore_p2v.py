"""Exploratory (not preregistered): why does the cell p + 2v decide good-entrance runs? (s5 sample, seed 11)
Same target runs as direction_confirm / explore_frontier. At the rel-22 read records, for the cell q2 = p + 2v:
  visited before?, age (t - last visit), whether the last visit lies in the run's own window (>= lastv - 8),
  current colour, whether the main path (rel 23..114) reads it and at which rel, the letter it needs there,
  whether that read is a mine; plus the run's mines, the rel of the first mine, success.
  python explore_p2v.py [N]
"""
import sys
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions

CAP = 160; NC = 20; EXTRA = 700; NCH = 256


@njit(cache=True)
def one(cfg, T, legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs, nr):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    for t in range(T + EXTRA):
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if t == lastv + 1: slot = -1; area_s = area
        if lt < 0: area += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21 and lastv + 1 <= T + 50:
                code = np.int64((h >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0]:
                    if nr[0] < CAP:
                        slot = nr[0]
                        vx = vdir[j, 0]; vy = vdir[j, 1]
                        for _ in range(d):
                            tmp = vx; vx = -vy; vy = tmp
                        qx = x + 2 * vx; qy = y + 2 * vy
                        sid[0] += 1; s0 = sid[0]
                        px = x + DX[d]; py = y + DY[d]; pd = d
                        w0 = lastv - 8
                        n_mis = 0; fm = -1; onrel = -1; need = -1; qmine = 0; nreads = 0
                        for s in range(23, 115):
                            q = gwords[j, s - 22]
                            first = stamp[o + py, o + px] != s0
                            ismine = 0
                            if first and lastt[o + py, o + px] < w0:
                                letter = 1 if g[o + py, o + px] == 0 else 0
                                if letter != q:
                                    ismine = 1; n_mis += 1
                                    if fm < 0: fm = s
                            if px == qx and py == qy:
                                nreads += 1
                                if onrel < 0: onrel = s; need = q; qmine = ismine
                            stamp[o + py, o + px] = s0
                            pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                            px += DX[pd]; py += DY[pd]
                        ql = lastt[o + qy, o + qx]
                        r = runs[slot]
                        r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_mis; r[4] = fm
                        r[5] = 1 if ql >= 0 else 0; r[6] = t - ql if ql >= 0 else -1; r[7] = 1 if ql >= w0 else 0
                        r[8] = g[o + qy, o + qx]; r[9] = onrel; r[10] = need; r[11] = qmine; r[12] = nreads
                        # cells of the 3x3 block around q2 visited before the run window, and in total
                        nb_old = 0; nb_any = 0
                        for dy in range(-1, 2):
                            for dx in range(-1, 2):
                                lq = lastt[o + qy + dy, o + qx + dx]
                                if lq >= 0: nb_any += 1
                                if lq >= 0 and lq < w0: nb_old += 1
                        r[13] = nb_old; r[14] = nb_any; r[15] = t - lastv - 1; r[16] = vx; r[17] = vy
                        r[18] = 1 if (cfg >= 0 and abs(qx) <= 2 and abs(qy) <= 2) else 0
                        r[19] = t
                    nr[0] += 1
            if slot >= 0 and runs[slot, 2] == -1:
                if ill: runs[slot, 2] = l
                elif l == 113: runs[slot, 2] = 114
            if ill: lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160: return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, gcodes, gwords, vdir, G, runs, nr):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); stamp = np.zeros((G, G), np.int64)
        sid = np.zeros(1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs[i], nr[i])


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 200_000
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    legal, good, bad, known = tables(); gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    runs = np.full((N, CAP, NC), -2, np.int64); nr = np.zeros((N, 1), np.int64)
    batch(cf, T[cf], legal, gcodes, gwords, vdir, 1024, runs, nr)
    oi, si = np.nonzero(runs[:, :, 0] >= 0)
    np.savez_compressed(f"explore_p2v_{N}.npz", rows=np.column_stack([cf[oi], runs[oi, si]]))


if __name__ == "__main__":
    main()
