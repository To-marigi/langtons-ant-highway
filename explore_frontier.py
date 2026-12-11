"""Frontier recount, exploratory pass on the s5 sample (PREREG_frontier_draft.md, Stage 1 draft). Not a verdict.
  python explore_frontier.py sim [N]  : record (s5 = default_rng(11) over the 5x5 census, first N orbits; default all 200,000)
Recorder = direction_confirm.py's (same target runs, same columns 0-15), plus
  16 interval index at the run's birth (lastv + 1)   17 interval index at the rel-22 read
  18 d_BB (cells from the ant to the nearest side of the visited bounding box, which includes the initial 5x5 box)
  19 d_ray_box  : smallest k >= 0 with p + k (2vx, 2vy) outside the visited bbox (periods)
  20 d_ray_kexit: same against the black-cell bbox widened by 20 (the s5 k_exit convention)
  21 d_ray_hole : smallest k >= 1 with p + k (2vx, 2vy) never visited (periods; capped at 64)
  22 t_end (time the run's length was settled: illegal window or reached 114)   23 t_birth (lastv + 1)
  24 n_old : distinct cells on the run's planned path (rel 23..114, from the entrance word) last visited before the word start
  25 n_new : distinct cells on that path never visited
Per orbit: interval start times / areas (interval k starts at the k-th extension of the visited bbox; interval 0 at t = 0),
the final lastv (start of the capturing run - 1), and the bbox identity check
(number of side extensions == (final width - 5) + (final height - 5)).
"""
import os, sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions

CAP = 160; NC = 26; EXTRA = 700; ICAP = 1024; NCH = 256; CS = 20_000
RAW = "explore_frontier_raw"


@njit(cache=True)
def one(cfg, T, legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs, nr, edge, ivt, iva, niv, orb):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    Sx = 0.0; Sy = 0.0; Sxx = 0.0; Syy = 0.0; per = 0
    pend = -1; pt0 = -1; p2x = 0; p2y = 0; last114 = -1
    bx0 = -2; bx1 = 2; by0 = -2; by1 = 2; nexts = 0; iv = 0; ivb = 0
    ivt[0] = 0; iva[0] = 0; niv[0] = 1
    for t in range(T + EXTRA):
        if pend >= 0:
            if t == pt0 + 200: p2x = x; p2y = y
            elif t == pt0 + 616:
                sx = 1 if x > p2x else (-1 if x < p2x else 0); sy = 1 if y > p2y else (-1 if y < p2y else 0)
                runs[pend, 14] = 1 if (sx == runs[pend, 12] and sy == runs[pend, 13]) else 0
                pend = -1
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0:
            # bbox extension (a new cell is adjacent to a visited one, so at most one side moves by 1)
            ext = 0
            if x < bx0: bx0 = x; ext = 1
            elif x > bx1: bx1 = x; ext = 1
            if y < by0: by0 = y; ext += 1
            elif y > by1: by1 = y; ext += 1
            if ext > 0:
                nexts += ext; iv += 1
                if iv < ivt.size: ivt[iv] = t; iva[iv] = area
                niv[0] = iv + 1
        if t == lastv + 1: slot = -1; area_s = area; ivb = iv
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
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0]:
                    if nr[0] < CAP:
                        slot = nr[0]
                        sid[0] += 1; s0 = sid[0]
                        px = x + DX[d]; py = y + DY[d]; pd = d
                        w0 = lastv - 8
                        n_mis = 0; fq = -1; n_old = 0; n_new = 0
                        for s in range(23, 115):
                            q = gwords[j, s - 22]
                            if stamp[o + py, o + px] != s0:
                                if lastt[o + py, o + px] < 0: n_new += 1
                                elif lastt[o + py, o + px] < w0: n_old += 1
                            if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                                letter = 1 if g[o + py, o + px] == 0 else 0
                                if letter != q:
                                    n_mis += 1
                                    if fq < 0: fq = q
                            stamp[o + py, o + px] = s0
                            pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                            px += DX[pd]; py += DY[pd]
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
                        # frontier geometry
                        dbb = min(x - bx0, bx1 - x, y - by0, by1 - y)
                        k = 0
                        while bx0 <= x + 2 * k * vx <= bx1 and by0 <= y + 2 * k * vy <= by1: k += 1
                        kbox = k
                        qx0 = 1 << 30; qx1 = -(1 << 30); qy0 = 1 << 30; qy1 = -(1 << 30)
                        for yy in range(by0, by1 + 1):
                            for xx in range(bx0, bx1 + 1):
                                if g[o + yy, o + xx] == 1:
                                    if xx < qx0: qx0 = xx
                                    if xx > qx1: qx1 = xx
                                    if yy < qy0: qy0 = yy
                                    if yy > qy1: qy1 = yy
                        k = 0
                        if qx1 >= qx0:
                            qx0 -= 20; qx1 += 20; qy0 -= 20; qy1 += 20
                            while qx0 <= x + 2 * k * vx <= qx1 and qy0 <= y + 2 * k * vy <= qy1: k += 1
                        kex = k
                        k = 1
                        while k < 64 and lastt[o + y + 2 * k * vy, o + x + 2 * k * vx] >= 0: k += 1
                        khole = k
                        r = runs[slot]
                        r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_mis; r[4] = fq
                        r[5] = int(round(1000 * cosv)); r[6] = int(round(1000 * un / rg)); r[7] = fa; r[8] = ba
                        r[9] = per; r[10] = v21; r[11] = int(round(1000 * rg)); r[12] = vx; r[13] = vy; r[14] = -1; r[15] = 0
                        r[16] = ivb; r[17] = iv; r[18] = dbb; r[19] = kbox; r[20] = kex; r[21] = khole; r[22] = -1; r[23] = lastv + 1; r[24] = n_old; r[25] = n_new
                    nr[0] += 1
            if slot >= 0 and runs[slot, 2] == -1:
                if ill: runs[slot, 2] = l; runs[slot, 22] = t
                elif l == 113:
                    runs[slot, 2] = 114; runs[slot, 22] = t
                    if pend >= 0: runs[pend, 14] = 3
                    pend = slot; pt0 = lastv + 1; runs[slot, 14] = 2; last114 = slot
            if ill:
                if last114 >= 0: runs[last114, 15] = 1; last114 = -1
                if t <= T + 50: orb[0] = t          # final lastv before capture (capture run starts at T + 1 - ...)
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160: edge[0] = 1; return
    orb[1] = nexts; orb[2] = (bx1 - bx0 + 1 - 5) + (by1 - by0 + 1 - 5); orb[3] = area


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, gcodes, gwords, vdir, G, runs, nr, edge, ivt, iva, niv, orb):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); stamp = np.zeros((G, G), np.int64)
        sid = np.zeros(1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs[i], nr[i], edge[i],
                ivt[i], iva[i], niv[i], orb[i])


def simulate(cf, Ts):
    legal, good, bad, known = tables()
    gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    M = cf.size
    runs = np.full((M, CAP, NC), -2, np.int32); nr = np.zeros((M, 1), np.int64); edge = np.zeros((M, 1), np.int64)
    ivt = np.full((M, ICAP), -1, np.int32); iva = np.full((M, ICAP), -1, np.int32); niv = np.zeros((M, 1), np.int64)
    orb = np.zeros((M, 4), np.int64)
    batch(cf, Ts, legal, gcodes, gwords, vdir, 1024, runs, nr, edge, ivt, iva, niv, orb)
    oi, si = np.nonzero(runs[:, :, 0] >= 0)
    rows = np.column_stack([cf[oi], runs[oi, si]]).astype(np.int64)
    return dict(rows=rows, cfg=cf, T=Ts, ivt=ivt, iva=iva, niv=niv[:, 0], orb=orb,
                overflow=np.int64((nr[:, 0] > CAP).sum()), edge=np.int64(edge.sum()),
                iv_overflow=np.int64((niv[:, 0] > ICAP).sum()))


def main():
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 200_000
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    for k in range((N + CS - 1) // CS):
        fn = f"{RAW}_{N}_{k}.npz"
        if os.path.exists(fn): continue
        t0 = time.time(); c = simulate(cf[k * CS:(k + 1) * CS], T[cf[k * CS:(k + 1) * CS]])
        np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
        print(f"{fn}: {time.time() - t0:.0f}s rows {len(c['rows'])} overflow {int(c['overflow'])} edge {int(c['edge'])} "
              f"iv_overflow {int(c['iv_overflow'])} bbox_identity_fail {int((c['orb'][:, 1] != c['orb'][:, 2]).sum())}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "sim": main()
