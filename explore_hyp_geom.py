"""Exploratory (not preregistered), s5 sample (seed 11, 200,000 orbits): spatial covariates of good-entrance runs for
hypotheses 3-3 (highway direction vs debris), 3-4 (frontier roughness) and 3-8 (local density vs spatial extent).
Same run selection and main-path walk as explore_mines.py (G entrance, reached length 21, measured right after the
rel-22 read).  Per run:
  0 entrance index  1 area at run start  2 l_end  3 #mines on the main path  4 required letter of the first mine (-1 none)
  5 inward cosine: cos(angle) between the asymptotic highway direction (rule only, per entrance, rotated to the board)
    and the vector ant -> centroid of the visited set   (x1000)
  6 distance ant -> centroid / radius of gyration (x1000)
  7 visited cells in the 15x15 box centred 7 diagonal cells AHEAD along the highway direction
  8 visited cells in the 15x15 box centred 7 diagonal cells BEHIND
  9 perimeter of the visited set (visited/unvisited edges)   10 visited cells in the 21x21 box centred on the ant
 11 radius of gyration of the visited set (x1000)
"""
import sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from ke_cert import standard_word
from explore_mines import main_words

NCH = 256; CAP = 64; NC = 12


def directions(gcodes, gwords):
    W = "".join("R" if c == 1 else "L" for c in standard_word()); WW = W * 8
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0); out = []
    for k in range(len(gcodes)):
        e = "".join("R" if (gcodes[k] >> (29 - i)) & 1 else "L" for i in range(30))
        m = next(m for m in range(31) if e[m:] in WW)
        s = e[m:] + "".join("R" if q == 1 else "L" for q in gwords[k]); i = WW.index(s)
        cont = WW[i + len(s) - len(gwords[k]) + 1:][:104 * 4]
        x = y = 0; d = 0; x += DX[d]; y += DY[d]; P = [(x, y)]
        for q in cont:                                  # cont[0] is the letter read at step 23
            d = (d + 1) & 3 if q == "R" else (d + 3) & 3
            x += DX[d]; y += DY[d]; P.append((x, y))
        out.append(((P[312][0] - P[104][0]) // 4, (P[312][1] - P[104][1]) // 4))   # (+-1, +-1)
    return np.array(out, np.int64)


@njit(cache=True)
def one(cfg, T, legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs, nr):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    Sx = 0.0; Sy = 0.0; Sxx = 0.0; Syy = 0.0; per = 0
    for t in range(T + 300):
        if t == lastv + 1: slot = -1; area_s = area
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0:
            area += 1; Sx += x; Sy += y; Sxx += x * x; Syy += y * y
            nb = 0
            for k in range(4):
                if lastt[o + y + DY[k], o + x + DX[k]] >= 0: nb += 1
            per += 4 - 2 * nb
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
                if j < gcodes.size and gcodes[j] == code and nr[0] < CAP and tr == gwords[j, 0]:
                    slot = nr[0]; nr[0] += 1
                    sid[0] += 1; s0 = sid[0]
                    px = x + DX[d]; py = y + DY[d]; pd = d
                    w0 = lastv - 8
                    n_mis = 0; fq = -1
                    for s in range(23, 115):
                        q = gwords[j, s - 22]
                        if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                            letter = 1 if g[o + py, o + px] == 0 else 0
                            if letter != q:
                                n_mis += 1
                                if fq < 0: fq = q
                        stamp[o + py, o + px] = s0
                        pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                        px += DX[pd]; py += DY[pd]
                    # highway direction in board coordinates: rotate the frame vector by heading d ((x,y)->(-y,x))
                    vx = vdir[j, 0]; vy = vdir[j, 1]
                    for _ in range(d):
                        tmp = vx; vx = -vy; vy = tmp
                    cx = Sx / area; cy = Sy / area
                    rg = np.sqrt(max(Sxx / area - cx * cx + Syy / area - cy * cy, 1e-9))
                    ux = cx - x; uy = cy - y; un = np.sqrt(ux * ux + uy * uy)
                    cosv = (vx * ux + vy * uy) / (un * np.sqrt(2.0)) if un > 1e-9 else 0.0
                    fa = 0; ba = 0
                    for dy in range(-7, 8):
                        for dx in range(-7, 8):
                            if lastt[o + y + 7 * vy + dy, o + x + 7 * vx + dx] >= 0: fa += 1
                            if lastt[o + y - 7 * vy + dy, o + x - 7 * vx + dx] >= 0: ba += 1
                    v21 = 0
                    for dy in range(-10, 11):
                        for dx in range(-10, 11):
                            if lastt[o + y + dy, o + x + dx] >= 0: v21 += 1
                    r = runs[slot]
                    r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_mis; r[4] = fq
                    r[5] = int(round(1000 * cosv)); r[6] = int(round(1000 * un / rg)); r[7] = fa; r[8] = ba
                    r[9] = per; r[10] = v21; r[11] = int(round(1000 * rg))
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


if __name__ == "__main__":
    N = int(sys.argv[1])
    legal, good, bad, known = tables()
    gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    runs = np.full((N, CAP, NC), -2, np.int64); nr = np.zeros((N, 1), np.int64)
    t0 = time.time(); batch(cf, T[cf], legal, gcodes, gwords, vdir, 1024, runs, nr)
    print(f"{N} orbits {time.time() - t0:.0f}s, max runs {int(nr.max())}, overflow {int((nr[:, 0] >= CAP).sum())}")
    np.savez_compressed(f"explore_hyp_geom_{N}.npz", cfg=cf, runs=runs, nr=nr[:, 0])
