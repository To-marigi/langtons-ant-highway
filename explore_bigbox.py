"""Exploratory feasibility check for extending the A range (not preregistered).
Random b x b initial boxes (each cell black with probability rho) and sparse boxes (k black cells in b x b).
No precomputed T: an orbit is called captured when a legal run reaches length LCAP (capture time = birth of that run);
it is stopped at TMAX steps otherwise. Records per orbit: capture birth, A at capture birth, number of good-entrance
target runs (same definition as F§25 / F§26) with A_birth >= 6000 / 10000 / 20000, and their successes.
  python explore_bigbox.py
"""
import time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from explore_mines import main_words

LCAP = 2000; TMAX = 4_000_000; G = 2048; NCH = 64


@njit(cache=True)
def one(board, b, legal, gcodes, gwords, g, lastt, out):
    o = G // 2; h0 = b // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(b):
        for j in range(b):
            g[o + i - h0, o + j - h0] = board[i, j]
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; area_s = 0; tgt = -1
    n6 = 0; n10 = 0; n20 = 0; s6 = 0; s10 = 0; s20 = 0; tgtA = 0
    for t in range(TMAX):
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if t == lastv + 1: area_s = area; tgt = -1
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
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0]:
                    tgt = 1; tgtA = area_s
                    if area_s >= 6000: n6 += 1
                    if area_s >= 10000: n10 += 1
                    if area_s >= 20000: n20 += 1
            if tgt == 1 and not ill and l == 113:
                if tgtA >= 6000: s6 += 1
                if tgtA >= 10000: s10 += 1
                if tgtA >= 20000: s20 += 1
                tgt = 0
            if ill:
                if tgt == 1: tgt = 0
                lastv = t
            elif l >= LCAP:
                out[0] = lastv + 1; out[1] = area_s; out[2] = n6; out[3] = n10; out[4] = n20
                out[5] = s6; out[6] = s10; out[7] = s20; out[8] = 1
                return
        x += DX[d]; y += DY[d]
        if abs(x) > o - 200 or abs(y) > o - 200:
            out[8] = -1; out[0] = t; out[1] = area; return
    out[0] = TMAX; out[1] = area; out[2] = n6; out[3] = n10; out[4] = n20; out[8] = 0


@njit(parallel=True, cache=True)
def batch(boards, b, legal, gcodes, gwords, out):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32)
        for i in range(ch, boards.shape[0], NCH):
            one(boards[i], b, legal, gcodes, gwords, g, lastt, out[i])


def boards_random(n, b, rho, rng):
    return (rng.random((n, b, b)) < rho).astype(np.uint8)


def boards_sparse(n, b, k, rng):
    B = np.zeros((n, b * b), np.uint8)
    for i in range(n): B[i, rng.choice(b * b, k, replace=False)] = 1
    return B.reshape(n, b, b)


def main():
    legal, good, bad, known = tables(); gcodes, gwords = main_words()
    rng = np.random.default_rng(424242)
    L = open("explore_bigbox.log", "w", encoding="utf-8")
    for nm, B in (("5x5 rho=0.5", boards_random(2000, 5, 0.5, rng)), ("7x7 rho=0.5", boards_random(2000, 7, 0.5, rng)),
                  ("9x9 rho=0.5", boards_random(1000, 9, 0.5, rng)), ("11x11 rho=0.5", boards_random(1000, 11, 0.5, rng)),
                  ("11x11 k=6", boards_sparse(1000, 11, 6, rng)), ("21x21 rho=0.5", boards_random(500, 21, 0.5, rng))):
        out = np.zeros((B.shape[0], 9), np.int64); t0 = time.time()
        batch(B, B.shape[1], legal, gcodes, gwords, out)
        cap = out[:, 8] == 1; Tc = out[cap, 0]; Ac = out[cap, 1]
        s = (f"{nm}: n {len(out)} captured {cap.sum()} uncaptured(TMAX) {(out[:, 8] == 0).sum()} edge {(out[:, 8] == -1).sum()} "
             f"| T median {np.median(Tc):.0f} p90 {np.percentile(Tc, 90):.0f} max {Tc.max()} | A_cap median {np.median(Ac):.0f} "
             f"p90 {np.percentile(Ac, 90):.0f} max {Ac.max()} | target runs per orbit A>=6000 {out[:, 2].mean():.3f} "
             f">=10000 {out[:, 3].mean():.3f} >=20000 {out[:, 4].mean():.3f} | success >=6000 {out[:, 5].sum()}/{out[:, 2].sum()} "
             f">=20000 {out[:, 7].sum()}/{out[:, 4].sum()} | {time.time() - t0:.0f}s")
        print(s, flush=True); L.write(s + "\n"); L.flush()


if __name__ == "__main__":
    main()
