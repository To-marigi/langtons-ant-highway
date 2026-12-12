# Copy of explore_closure_rec.py (F§24 recorder) for PREREG_color_confirm addendum 1: only CAP changed 40 -> 80.
"""Exploratory (s5 sample, first N orbits): per-cell record of the main-path checklist of G runs, for the closure test.
Same runs and same virtual walk as explore_mines.py (G entrance run reaching length 21; main path steps 23..114 walked
over the current board without changing it). For every step s of the main path we record
  -1                               internal read (letter forced = main letter)
  mis | vis << 1 | age << 2        external read: mis = 1 if the cell's current colour gives the wrong letter (a mine),
                                   vis = 1 if the cell was visited before, age = run start time - its last read time
                                   (0 for a fresh cell).
Header per run: entrance index j, explored cells at the run start, l_end (114 = success), letter at rel 22 on the main path.
Chunks of CH orbits are saved atomically (tmp + rename) and skipped on restart.
"""
import sys, os, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from explore_mines import main_words

NCH = 256; CAP = 80; NS = 92; CH = 5000


@njit(cache=True)
def one(cfg, T, legal, gcodes, gwords, G, g, lastt, stamp, sid, head, reads, nr):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    for t in range(T + 300):
        if t == lastv + 1: slot = -1; area_s = area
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
            if not ill and l == 21 and lastv + 1 <= T + 50:
                code = np.int64((h >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and nr[0] < CAP:
                    slot = nr[0]; nr[0] += 1
                    sid[0] += 1; s0 = sid[0]
                    px = x + DX[d]; py = y + DY[d]; pd = d
                    w0 = lastv - 8; t0r = lastv + 1
                    for s in range(23, 115):
                        q = gwords[j, s - 22]
                        if stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0:
                            reads[slot, s - 23] = -1
                        else:
                            ltc = lastt[o + py, o + px]
                            vis = 1 if ltc >= 0 else 0
                            letter = 1 if g[o + py, o + px] == 0 else 0
                            mis = 1 if letter != q else 0
                            age = t0r - ltc if vis == 1 else 0
                            if age > 100000000: age = 100000000
                            reads[slot, s - 23] = mis | (vis << 1) | (age << 2)
                        stamp[o + py, o + px] = s0
                        pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                        px += DX[pd]; py += DY[pd]
                    head[slot, 0] = j; head[slot, 1] = area_s; head[slot, 2] = -1
                    head[slot, 3] = 1 if tr == gwords[j, 0] else 0
            if slot >= 0 and head[slot, 2] == -1:
                if ill: head[slot, 2] = l
                elif l == 113: head[slot, 2] = 114
            if ill: lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160: return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, gcodes, gwords, G, head, reads, nr):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); stamp = np.zeros((G, G), np.int64)
        sid = np.zeros(1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, gcodes, gwords, G, g, lastt, stamp, sid, head[i], reads[i], nr[i])


if __name__ == "__main__":
    N = int(sys.argv[1]); out = sys.argv[2] if len(sys.argv) > 2 else "explore_closure"
    legal, good, bad, known = tables()
    gcodes, gwords = main_words()
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    for c0 in range(0, N, CH):
        fn = f"{out}_{c0}.npz"
        if os.path.exists(fn): continue
        c = cf[c0:c0 + CH]; M = c.size
        head = np.full((M, CAP, 4), -2, np.int64); reads = np.full((M, CAP, NS), -2, np.int32); nr = np.zeros((M, 1), np.int64)
        t0 = time.time(); batch(c, T[c], legal, gcodes, gwords, 1024, head, reads, nr)
        keep = head[:, :, 0] >= 0
        orb = np.repeat(np.arange(c0, c0 + M), CAP).reshape(M, CAP)[keep]
        tmp = fn + ".tmp.npz"
        np.savez_compressed(tmp, orb=orb, head=head[keep], reads=reads[keep], overflow=int((nr[:, 0] >= CAP).sum()))
        os.replace(tmp, fn)
        print(f"chunk {c0}: {M} orbits {time.time() - t0:.0f}s, runs {int(keep.sum())}, max {int(nr.max())}, "
              f"overflow {int((nr[:, 0] >= CAP).sum())}", flush=True)
