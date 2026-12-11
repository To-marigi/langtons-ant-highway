"""Exploratory (not preregistered), s5 sample: preparation of step 3 (counterfactual interventions at the run start).

Pass 1 per orbit lists the runs whose entrance (first 30 letters of the word from lastv - 8, PREREG_fate.md) is in
G or B, with start time t0 = lastv + 1, A_birth, end length (failure length or 114) and whether length 100 was reached.
Pass 2 re-runs the orbit and, at the start of each target run (before the read at t0), performs interventions on the
board, simulates the run forward under the intervention (with an undo log), and restores the board:
  * the factual replay (no intervention) must reproduce the recorded end length (check);
  * single-cell flips: every distinct cell the factual run reads up to its end (failing read included), flipped one at
    a time: end length under the flip, the cell's previous read (D = lastv - lt, or fresh), the step of its first read
    in the run, its Chebyshev distance from the ant at t0, whether it is the failing cell;
  * greedy repair (B runs that reached length 100 and failed): up to 4 flips, each time the flip with the longest run;
  * whitening: all cells within Chebyshev radius 5 of the ant set to white.
Targets: G runs reaching 22 with t0 <= T + 50 (mode "good", first N_GOOD orbits of the sample) and B runs reaching 100
(mode "bad", all orbits).
"""
import sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables, member

CAPR = 64; CAPT = 64; CAPF = 1536; NCH = 256; MAXK = 4; RW = 5


@njit(cache=True)
def cf_sim(g, o, x, y, d, cd, lastv, t0, legal, rx, ry, ux, uy, lmax=114):
    """simulate from t0 on the current board; returns (end length, number of reads); undoes its own writes"""
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    n = 0; res = -1; t = t0
    while True:
        c = g[o + y, o + x]
        rx[n] = x; ry[n] = y; n += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; ux[n - 1] = x; uy[n - 1] = y
        l = t - lastv - 1
        if not legal[cd]:
            res = l; break
        if l == lmax - 1:
            res = lmax; break
        x += DX[d]; y += DY[d]; t += 1
    for i in range(n - 1, -1, -1):
        g[o + uy[i], o + ux[i]] = 1 - g[o + uy[i], o + ux[i]]
    return res, n


@njit(cache=True)
def distinct(rx, ry, n, cx, cy, first):
    m = 0
    for i in range(n):
        new = True
        for j in range(m):
            if cx[j] == rx[i] and cy[j] == ry[i]: new = False; break
        if new:
            cx[m] = rx[i]; cy[m] = ry[i]; first[m] = i; m += 1
    return m


@njit(cache=True)
def one(cfg, T, legal, good, bad, G, g, lastt, mode, runs, nr, acap, tg, ntg, fl, nfl, grd, rx, ry, ux, uy, cx, cy, first,
        rx2, ry2, cx2, cy2, first2, fx, fy, sav):
    o = G // 2
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    for ps in range(2):
        g[:, :] = 0; lastt[:, :] = -1
        for i in range(25):
            if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
        x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; a_birth = 0; slot = -1; k = 0
        for t in range(T + 300):
            if t == lastv + 1:
                a_birth = area; slot = -1
            if ps == 1:
                while k < ntg[0] and runs[tg[k], 0] < t: k += 1
                if k < ntg[0] and runs[tg[k], 0] == t:
                    r = tg[k]; cls = runs[r, 1]
                    lend, n = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx, ry, ux, uy)
                    runs[r, 5] = lend
                    # whitening
                    q = 0
                    for dy in range(-RW, RW + 1):
                        for dx in range(-RW, RW + 1):
                            sav[q] = g[o + y + dy, o + x + dx]; g[o + y + dy, o + x + dx] = 0; q += 1
                    lw, nw = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx2, ry2, ux, uy)
                    q = 0
                    for dy in range(-RW, RW + 1):
                        for dx in range(-RW, RW + 1):
                            g[o + y + dy, o + x + dx] = sav[q]; q += 1
                    runs[r, 6] = lw
                    # single flips
                    m = distinct(rx, ry, n, cx, cy, first)
                    resc = 0
                    for j in range(m):
                        g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                        lf, nf = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx2, ry2, ux, uy)
                        g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                        if (lf == 114) != (lend == 114): resc += 1
                        if nfl[0] < fl.shape[0]:
                            f = nfl[0]; nfl[0] += 1
                            lt = lastt[o + cy[j], o + cx[j]]
                            fl[f, 0] = r; fl[f, 1] = lastv - lt if lt >= 0 else -1
                            fl[f, 2] = first[j] + 1
                            fl[f, 3] = max(abs(cx[j] - x), abs(cy[j] - y))
                            fl[f, 4] = 1 if (cx[j] == rx[n - 1] and cy[j] == ry[n - 1] and lend < 114) else 0
                            fl[f, 5] = lf
                        else:
                            nfl[0] += 1
                    runs[r, 7] = m; runs[r, 8] = resc
                    if lend < 114:
                        for j in range(m):
                            g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                            lf, nf = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx2, ry2, ux, uy)
                            if lf == 114:
                                l4, n4 = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx2, ry2, ux, uy, 400)
                                g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                                runs[r, 10] = l4; break
                            g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                    # greedy repair of failed B runs that reached 100
                    if cls == 1 and lend < 114 and runs[r, 4] == 1:
                        nk = 0; cur = lend; nn = n
                        for i in range(n): rx2[i] = rx[i]; ry2[i] = ry[i]
                        found = 0
                        while nk < MAXK and found == 0:
                            mm = distinct(rx2, ry2, nn, cx2, cy2, first2)
                            best = -1; bj = -1; bn = 0
                            for j in range(mm):
                                skip = False
                                for u in range(nk):
                                    if fx[u] == cx2[j] and fy[u] == cy2[j]: skip = True
                                if skip: continue
                                g[o + cy2[j], o + cx2[j]] = 1 - g[o + cy2[j], o + cx2[j]]
                                lf, nf = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx, ry, ux, uy)
                                g[o + cy2[j], o + cx2[j]] = 1 - g[o + cy2[j], o + cx2[j]]
                                if lf > best: best = lf; bj = j
                                if lf == 114: break
                            if bj < 0: break
                            fx[nk] = cx2[bj]; fy[nk] = cy2[bj]; nk += 1
                            g[o + fy[nk - 1], o + fx[nk - 1]] = 1 - g[o + fy[nk - 1], o + fx[nk - 1]]
                            grd[r, nk - 1] = best
                            if best == 114: found = 1
                            else:
                                cur, nn = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx2, ry2, ux, uy)
                        for u in range(nk - 1, -1, -1):
                            g[o + fy[u], o + fx[u]] = 1 - g[o + fy[u], o + fx[u]]
                        runs[r, 9] = nk if found == 1 else 99
                        if nk != 1 or found == 0:
                            # exhaustive pairs: first flip among factual reads, second among the reads under the first
                            pf = 0
                            for j in range(m):
                                if pf == 1: break
                                g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                                l1, n1 = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx2, ry2, ux, uy)
                                mm = distinct(rx2, ry2, n1, cx2, cy2, first2)
                                for j2 in range(mm):
                                    if cx2[j2] == cx[j] and cy2[j2] == cy[j]: continue
                                    g[o + cy2[j2], o + cx2[j2]] = 1 - g[o + cy2[j2], o + cx2[j2]]
                                    l2, n2 = cf_sim(g, o, x, y, d, cd, lastv, t, legal, rx, ry, ux, uy)
                                    g[o + cy2[j2], o + cx2[j2]] = 1 - g[o + cy2[j2], o + cx2[j2]]
                                    if l2 == 114: pf = 1; break
                                g[o + cy[j], o + cx[j]] = 1 - g[o + cy[j], o + cx[j]]
                            runs[r, 11] = pf
            if t == T: acap[0] = area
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
                if ps == 0:
                    if not ill and l == 21 and lastv + 1 <= T + 50:
                        code = np.int64((h >> np.uint64(1)) & mask)
                        cl = 0 if member(code, good) else (1 if member(code, bad) else -1)
                        if cl >= 0:
                            if nr[0] < CAPR:
                                slot = nr[0]; runs[slot, 0] = lastv + 1; runs[slot, 1] = cl; runs[slot, 2] = a_birth
                                runs[slot, 3] = -1; runs[slot, 4] = 0
                            nr[0] += 1
                    if not ill and l == 99 and slot >= 0: runs[slot, 4] = 1
                    if not ill and l == 113 and slot >= 0 and runs[slot, 3] < 0: runs[slot, 3] = 114
                    if ill and slot >= 0 and runs[slot, 3] < 0: runs[slot, 3] = l
                if ill: lastv = t
            x += DX[d]; y += DY[d]
            if abs(x) > o - 40 or abs(y) > o - 40: acap[1] = 1; return
        if ps == 0:
            ntg[0] = 0
            for s in range(min(nr[0], CAPR)):
                if (mode == 0 and runs[s, 1] == 0) or (runs[s, 1] == 1 and runs[s, 4] == 1):
                    if ntg[0] < CAPT: tg[ntg[0]] = s; ntg[0] += 1


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, bad, G, mode, runs, nr, acap, tg, ntg, fl, nfl, grd):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64)
        rx = np.zeros(512, np.int64); ry = np.zeros(512, np.int64); ux = np.zeros(512, np.int64); uy = np.zeros(512, np.int64)
        cx = np.zeros(256, np.int64); cy = np.zeros(256, np.int64); first = np.zeros(256, np.int64)
        rx2 = np.zeros(512, np.int64); ry2 = np.zeros(512, np.int64); cx2 = np.zeros(256, np.int64); cy2 = np.zeros(256, np.int64)
        first2 = np.zeros(256, np.int64); fx = np.zeros(MAXK, np.int64); fy = np.zeros(MAXK, np.int64)
        sav = np.zeros((2 * RW + 1) ** 2, np.uint8)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, bad, G, g, lastt, mode, runs[i], nr[i], acap[i], tg[i], ntg[i], fl[i], nfl[i],
                grd[i], rx, ry, ux, uy, cx, cy, first, rx2, ry2, cx2, cy2, first2, fx, fy, sav)


def simulate(cf, Ts, mode):
    legal, good, bad, known = tables(); M = cf.size
    # runs: t0, cls, A_birth, l_end, reached100, l_replay, l_white, n_cand, n_switch, greedy_k, len400 of first rescue, pair found
    runs = np.full((M, CAPR, 12), -2, np.int32); nr = np.zeros((M, 1), np.int64); acap = np.zeros((M, 2), np.int64)
    tg = np.zeros((M, CAPT), np.int64); ntg = np.zeros((M, 1), np.int64)
    fl = np.zeros((M, CAPF if mode == 0 else 256, 6), np.int32); nfl = np.zeros((M, 1), np.int64)
    grd = np.full((M, CAPR, MAXK), -2, np.int32)
    batch(cf, Ts, legal, good, bad, 1024, mode, runs, nr, acap, tg, ntg, fl, nfl, grd)
    return dict(runs=runs, nr=nr[:, 0], acap=acap, ntg=ntg[:, 0], fl=fl, nfl=nfl[:, 0], grd=grd)


if __name__ == "__main__":
    mode = {"good": 0, "bad": 1}[sys.argv[1]]; N = int(sys.argv[2]); off = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[off:off + N]
    t0 = time.time(); z = simulate(cf, T[cf], mode)
    print(f"{N} orbits, mode {sys.argv[1]}: {time.time() - t0:.0f}s; edge {int(z['acap'][:, 1].sum())}, run overflow "
          f"{int((z['nr'] > CAPR).sum())}, target overflow {int((z['ntg'] >= CAPT).sum())}, flip overflow {int((z['nfl'] > z['fl'].shape[1]).sum())}")
    np.savez_compressed(f"explore_cf_{sys.argv[1]}_{off}_{N}.npz", cfg=cf, **z)
