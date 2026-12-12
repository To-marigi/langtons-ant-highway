"""Exploratory (not preregistered): what breaks highways that reached length 114 but were not the capture,
on the F§29 population (401 x 401 box, each cell black with probability 0.01, white outside).
Recorder = explore_bigbox2.one (unchanged definitions, columns 0-6 identical) with every target run recorded (no AMIN),
plus, for each target run:
   7 t_birth   8 final length (length at its illegal window; LCAP if it became the capture)
   9 t_break: first read at rel >= 114 whose letter differs from the letter 104 steps earlier (-1 if none)
  10 class of the cell read at t_break: 0 visited before, 1 never visited and black (untouched initial black cell),
     2 never visited and white
  11 steps since that cell was first visited (-1 if never)   12 steps since it was last read (-1 if never)
  13 cell inside the initial box   14, 15 cell position minus the ant position at the run's birth
  16 the cell was first visited at or after the run's birth (the highway's own trail)
  17 t_illegal (time of the run's illegal window, -1 if captured)
Boards as sparse_confirm.run_all: chunk k uses default_rng(seed * 1000 + k), 500 orbits per chunk.
  python paper3/explore_break.py <seed> <chunks>   (run from the repository root)
Output: paper3/explore_break_<seed>_<k>.npz per chunk (atomic, skipped if present).
"""
import os, sys, time
import numpy as np
from numba import njit, prange
sys.path.insert(0, os.getcwd())
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions

LCAP = 2000; TMAX = 40_000_000; G = 2048; NCH = 48; CAP = 6000; NC = 18; L_BOX = 401; RHO = 0.01; CH = 500


@njit(cache=True)
def one(board, L, legal, gcodes, gwords, vdir, g, lastt, firstt, stamp, sid, runs, nr, out):
    o = G // 2; h0 = L // 2
    g[:, :] = 0; lastt[:, :] = -1; firstt[:, :] = -1
    for i in range(L):
        for j in range(L):
            g[o + i - h0, o + j - h0] = board[i, j]
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    lr = np.zeros(104, np.int64)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; area_s = 0; slot = -1; bx0 = 0; by0 = 0
    Sx = 0.0; Sy = 0.0
    for t in range(TMAX):
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]; ft = firstt[o + y, o + x]
        if t == lastv + 1: area_s = area; slot = -1; bx0 = x; by0 = y
        if lt < 0: area += 1; Sx += x; Sy += y; firstt[o + y, o + x] = t
        tr = 1 if c == 0 else 0
        if slot >= 0 and runs[slot, 9] == -1 and t - lastv >= 114 and tr != lr[t % 104]:
            r = runs[slot]; r[9] = t
            r[10] = 0 if lt >= 0 else (1 if c == 1 else 2)
            r[11] = t - ft if ft >= 0 else -1; r[12] = t - lt if lt >= 0 else -1
            r[13] = 1 if (abs(x) <= h0 and abs(y) <= h0) else 0
            r[14] = x - bx0; r[15] = y - by0; r[16] = 1 if (ft >= 0 and ft >= r[7]) else 0
        lr[t % 104] = tr
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21:
                code = np.int64((h >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0]:
                    if nr[0] < CAP:
                        slot = nr[0]
                        vx = vdir[j, 0]; vy = vdir[j, 1]
                        for _ in range(d):
                            tmp = vx; vx = -vy; vy = tmp
                        sid[0] += 1; s0 = sid[0]
                        px = x + DX[d]; py = y + DY[d]; pd = d; w0 = lastv - 8; n_mis = 0
                        for s in range(23, 115):
                            q = gwords[j, s - 22]
                            if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                                letter = 1 if g[o + py, o + px] == 0 else 0
                                if letter != q: n_mis += 1
                            stamp[o + py, o + px] = s0
                            pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                            px += DX[pd]; py += DY[pd]
                        cx = Sx / area; cy = Sy / area; ux = cx - x; uy = cy - y
                        r = runs[slot]
                        r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_mis
                        r[4] = 1 if lastt[o + y + 2 * vy, o + x + 2 * vx] >= 0 else 0
                        r[5] = 1 if vx * ux + vy * uy <= 0 else 0
                        r[6] = 1 if (abs(x) > h0 or abs(y) > h0) else 0
                        r[7] = lastv + 1; r[8] = -1; r[9] = -1; r[10] = -1; r[11] = -1; r[12] = -1; r[13] = -1
                        r[14] = 0; r[15] = 0; r[16] = -1; r[17] = -1
                    nr[0] += 1
            if slot >= 0 and runs[slot, 2] == -1:
                if ill: runs[slot, 2] = l
                elif l == 113: runs[slot, 2] = 114
            if ill:
                if slot >= 0: runs[slot, 8] = l; runs[slot, 17] = t
                lastv = t
            elif l >= LCAP:
                if slot >= 0: runs[slot, 8] = LCAP
                out[0] = lastv + 1; out[1] = area_s; out[2] = 1; return
        x += DX[d]; y += DY[d]
        if abs(x) > o - 200 or abs(y) > o - 200:
            out[0] = t; out[1] = area; out[2] = -1; return
    out[0] = TMAX; out[1] = area; out[2] = 0


@njit(parallel=True, cache=True)
def batch(boards, L, legal, gcodes, gwords, vdir, runs, nr, out):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32); firstt = np.full((G, G), -1, np.int32)
        stamp = np.zeros((G, G), np.int32); sid = np.zeros(1, np.int32)
        for i in range(ch, boards.shape[0], NCH):
            one(boards[i], L, legal, gcodes, gwords, vdir, g, lastt, firstt, stamp, sid, runs[i], nr[i], out[i])


def simulate(n, seed):
    legal, good, bad, known = tables(); gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    B = (np.random.default_rng(seed).random((n, L_BOX, L_BOX)) < RHO).astype(np.uint8)
    runs = np.full((n, CAP, NC), -2, np.int32); nr = np.zeros((n, 1), np.int64); out = np.zeros((n, 3), np.int64)
    batch(B, L_BOX, legal, gcodes, gwords, vdir, runs, nr, out)
    oi, si = np.nonzero(runs[:, :, 0] >= 0)
    return np.column_stack([oi, runs[oi, si]]), out, int((nr[:, 0] > CAP).sum())


if __name__ == "__main__":
    seed = int(sys.argv[1]); nch = int(sys.argv[2])
    for k in range(nch):
        fn = f"paper3/explore_break_{seed}_{k}.npz"
        if os.path.exists(fn): continue
        t0 = time.time(); r, o, ov = simulate(CH, seed * 1000 + k); r[:, 0] += k * CH
        np.savez_compressed(fn + ".tmp.npz", rows=r, out=o, overflow=ov); os.replace(fn + ".tmp.npz", fn)
        print(f"{fn}: {time.time() - t0:.0f}s runs {len(r)} overflow {ov} edge {int((o[:, 2] == -1).sum())} tmax {int((o[:, 2] == 0).sum())}", flush=True)
