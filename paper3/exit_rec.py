"""Exit-stage recorder for paper3 E1-E5 (GOALS_exit.md). Any initial board given as a list of black cells.
Definitions follow explore_frontier / explore_bigbox2: legal runs (L10 windows), frozen good entrances G, target run =
good entrance, length 21, letter at rel 22 on the main path; mines = cells on the planned path whose colour differs from
the required letter, skipping cells already on the path (stamp) and cells read since the word start (lastt >= lastv - 8).
New here:
  * the planned path is extended past 114 along the highway word (WW continuation, as explore_hyp_geom.directions),
    and mines are counted cumulatively up to 114 + K for K in KS;
  * stop rule: a legal run reaching LCAP (= 2000) is the capture by the stand-in definition; the orbit is continued
    for MARGIN steps after that, and the census s (ant_cpu.run_cells convention) is computed inline;
  * for every target run that reached 114: its final length (LCAP if it is the stand-in capture), the first read off the
    104-period after 114 (t_break) and the class of that cell (visited / untouched initial black / never-visited white);
  * the first extended mine: position along the path, and the cell's state at rel 22 (visits, colour, first / last visit);
  * growth intervals of the visited bounding box (initial box [-h, h]^2), unmerged; per orbit, sufficient statistics of
    "interval contains a target run born in it with no extended mine up to 114 + K" against log A_start for E5.
"""
import os, sys, time
import numpy as np
from numba import njit, prange
sys.path.insert(0, os.getcwd())
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions
from ke_cert import standard_word

LCAP = 2000; MARGIN = 2200; P = 104
KS = np.array([0, 104, 208, 312, 416, 520], np.int64); NK = 6; SMAX = 114 + 520
NCH = 48; RCAP = 3000; ICAP = 200000
# row columns
(C_J, C_ABIRTH, C_TBIRTH, C_LEN114, C_NMIS, C_P2V, C_OUT, C_FINAL, C_TBREAK, C_BCLS, C_BAGEF, C_BAGEL, C_BDX, C_BDY,
 C_M0, C_M1, C_M2, C_M3, C_M4, C_M5, C_FMS, C_FMCLS, C_FMFIRST, C_FMLAST, C_FMCNT, C_FMCOL, C_FMDX, C_FMDY, C_IVB, C_A22,
 C_T22, C_FMQ) = range(32)
NC = 32
# per-orbit out: 0 status (1 captured by LCAP, -1 edge, 0 TMAX, -2 interval buffer overflow), 1 capture run start (lastv+1 of the LCAP run), 2 A at it,
# 3 census s, 4 runs reaching LCAP (count), 5 n target runs, 6 n intervals, 7 final lastv seen, 8 bbox identity fail
NO = 9
# E5 stats per orbit, intervals with A_start in [ALO, AHI) that started before the stand-in capture run (plus the one holding it):
# n, sum x, sum y, sum xx, sum xy with x = log A_start; y = interval holds a target run (rel-22 read inside it) with no mine up
# to 114 + KS[k] (k < NK), or any target run (k = NK)
ALO = 1000.0; AHI = 6000.0


def ext_words():
    gcodes, gwords = main_words()
    W = "".join("R" if c == 1 else "L" for c in standard_word()); WW = W * 16
    ext = np.zeros((len(gcodes), SMAX - 22 + 1), np.int64)        # index s - 22 for s = 22 .. SMAX
    for k in range(len(gcodes)):
        e = "".join("R" if (gcodes[k] >> (29 - i)) & 1 else "L" for i in range(30))
        m = next(m for m in range(31) if e[m:] in WW)
        s0 = e[m:] + "".join("R" if q == 1 else "L" for q in gwords[k]); i = WW.index(s0)
        cont = WW[i + len(s0): i + len(s0) + (SMAX - 114)]
        ext[k, :93] = gwords[k]; ext[k, 93:] = [1 if c == "R" else 0 for c in cont]
    return gcodes, gwords, ext


@njit(cache=True)
def one(bx, by, h, tmax, G, legal, gcodes, ext, vdir, KS, g, lastt, firstt, cnt, stamp, sid, rows, nr, out, e5, ivs_t, ivs_a, ivs_f):
    o = G // 2
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    for i in range(bx.size): g[o + by[i], o + bx[i]] = 1
    lr = np.zeros(P, np.int64); rd = np.zeros(P, np.uint8); s_c = 0
    x = 0; y = 0; d = 0; cd = 0; hh = np.uint64(0); lastv = 8; area = 0; area_s = 0; slot = -1; b0x = 0; b0y = 0
    Sx = 0.0; Sy = 0.0
    bx0 = -h; bx1 = h; by0 = -h; by1 = h; iv = 0; ivb = 0; nexts = 0
    mnx = -h - 1; mxx = h + 1; mny = -h - 1; mxy = h + 1
    # current interval E5 flags: target-run-with-zero-extended-mines per K, and Z114 by length
    ivs_t[0] = 0; ivs_a[0] = 0; ivs_f[0, :] = 0; tcap = -1; stop_at = -1
    nmk = np.zeros(NK, np.int64); fq = 0; fx = 0; fy = 0
    for t in range(tmax):
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]; ft = firstt[o + y, o + x]
        k1 = (t + 1) % P
        if (t + 1 > P and c != rd[k1]) or t + 1 == P: s_c = t + 1
        rd[k1] = c
        if lt < 0:
            ext_ = 0
            if x < bx0: bx0 = x; ext_ = 1
            elif x > bx1: bx1 = x; ext_ = 1
            if y < by0: by0 = y; ext_ += 1
            elif y > by1: by1 = y; ext_ += 1
            if ext_ > 0:
                nexts += ext_
                iv += 1
                if iv < ivs_t.size: ivs_t[iv] = t; ivs_a[iv] = area; ivs_f[iv, :] = 0
        if t == lastv + 1: area_s = area; slot = -1; ivb = iv; b0x = x; b0y = y
        if lt < 0:
            area += 1; Sx += x; Sy += y; firstt[o + y, o + x] = t
            if x < mnx: mnx = x
            if x > mxx: mxx = x
            if y < mny: mny = y
            if y > mxy: mxy = y
        tr = 1 if c == 0 else 0
        if slot >= 0 and rows[slot, C_TBREAK] == -1 and rows[slot, C_LEN114] == 114 and t - lastv >= 114 and tr != lr[t % P]:
            r = rows[slot]; r[C_TBREAK] = t
            r[C_BCLS] = 0 if lt >= 0 else (1 if c == 1 else 2)
            r[C_BAGEF] = t - ft if ft >= 0 else -1; r[C_BAGEL] = t - lt if lt >= 0 else -1
            r[C_BDX] = x - b0x; r[C_BDY] = y - b0y
        lr[t % P] = tr
        cd = ((cd << 1) | tr) & 1023
        hh = (hh << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if cnt[o + y, o + x] < 65535: cnt[o + y, o + x] += 1
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21:
                code = np.int64((hh >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and tr == ext[j, 0]:
                    out[5] += 1
                    sid[0] += 1; s0 = sid[0]
                    px = x + DX[d]; py = y + DY[d]; pd = d; w0 = lastv - 8
                    nm = 0; ki = 0; fms = -1
                    for s in range(23, SMAX + 1):
                        q = ext[j, s - 22]
                        if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                            letter = 1 if g[o + py, o + px] == 0 else 0
                            if letter != q:
                                nm += 1
                                if fms < 0:
                                    fms = s; fq = q; fx = px; fy = py
                        stamp[o + py, o + px] = s0
                        while ki < NK and s == 114 + KS[ki]:
                            nmk[ki] = nm; ki += 1
                        pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                        px += DX[pd]; py += DY[pd]
                    # E5 flags: interval in progress at the rel-22 read
                    if iv < ivs_t.size:
                        ivs_f[iv, NK] = 1
                        for kk in range(NK):
                            if nmk[kk] == 0: ivs_f[iv, kk] = 1
                    if nr[0] < rows.shape[0]:
                        slot = nr[0]; nr[0] += 1
                        r = rows[slot]
                        vx = vdir[j, 0]; vy = vdir[j, 1]
                        for _ in range(d):
                            tmp = vx; vx = -vy; vy = tmp
                        cx = Sx / area; cy = Sy / area; ux = cx - x; uy = cy - y
                        r[C_J] = j; r[C_ABIRTH] = area_s; r[C_TBIRTH] = lastv + 1; r[C_LEN114] = -1
                        for kk in range(NK): r[C_M0 + kk] = nmk[kk]
                        r[C_NMIS] = nmk[0]
                        r[C_P2V] = 1 if lastt[o + y + 2 * vy, o + x + 2 * vx] >= 0 else 0
                        r[C_OUT] = 1 if vx * ux + vy * uy <= 0 else 0
                        r[C_FINAL] = -1; r[C_TBREAK] = -1; r[C_BCLS] = -1; r[C_BAGEF] = -1; r[C_BAGEL] = -1; r[C_BDX] = 0; r[C_BDY] = 0
                        r[C_FMS] = fms; r[C_IVB] = ivb; r[C_A22] = area; r[C_T22] = t
                        if fms >= 0:
                            lt2 = lastt[o + fy, o + fx]; ft2 = firstt[o + fy, o + fx]
                            r[C_FMCLS] = 0 if lt2 >= 0 else (1 if g[o + fy, o + fx] == 1 else 2)
                            r[C_FMFIRST] = ft2 - (lastv + 1) if ft2 >= 0 else -999999
                            r[C_FMLAST] = lt2 - (lastv + 1) if lt2 >= 0 else -999999
                            r[C_FMCNT] = cnt[o + fy, o + fx]; r[C_FMCOL] = g[o + fy, o + fx]; r[C_FMQ] = fq
                            r[C_FMDX] = fx - b0x; r[C_FMDY] = fy - b0y
                        else:
                            r[C_FMCLS] = -1; r[C_FMFIRST] = 0; r[C_FMLAST] = 0; r[C_FMCNT] = 0; r[C_FMCOL] = -1; r[C_FMDX] = 0; r[C_FMDY] = 0; r[C_FMQ] = -1
                    else:
                        slot = -1
            if slot >= 0 and rows[slot, C_LEN114] == -1:
                if ill: rows[slot, C_LEN114] = l
                elif l == 113:
                    rows[slot, C_LEN114] = 114
            if ill:
                if slot >= 0: rows[slot, C_FINAL] = l
                out[7] = t
                lastv = t
            elif l == LCAP:
                out[4] += 1
                if tcap < 0:
                    tcap = lastv + 1; out[1] = tcap; out[2] = area_s; stop_at = t + MARGIN
                    if slot >= 0: rows[slot, C_FINAL] = LCAP
        if stop_at >= 0 and t >= stop_at:
            out[0] = 1; break
        x += DX[d]; y += DY[d]
        if abs(x) > o - 80 or abs(y) > o - 80:
            out[0] = -1; break
    else:
        out[0] = 0
    out[3] = s_c; out[6] = iv + 1
    # E5: intervals that started at or before the stand-in capture run's start (all intervals if no capture)
    for i in range(min(iv + 1, ivs_t.size)):
        if tcap >= 0 and ivs_t[i] > tcap: break
        a = float(ivs_a[i])
        if a >= ALO and a < AHI:
            xv = np.log(a)
            for kk in range(NK + 1):
                yv = float(ivs_f[i, kk])
                e5[kk, 0] += 1.0; e5[kk, 1] += xv; e5[kk, 2] += yv; e5[kk, 3] += xv * xv; e5[kk, 4] += xv * yv
    if iv + 1 > ivs_t.size: out[0] = -2
    out[8] = 0 if nexts == (bx1 - bx0 - 2 * h) + (by1 - by0 - 2 * h) else 1
    # clean the touched rectangle (path stamps reach up to SMAX steps past the visited box)
    m = 48
    for yy in range(max(o + mny - m, 0), min(o + mxy + m + 1, G)):
        for xx in range(max(o + mnx - m, 0), min(o + mxx + m + 1, G)):
            g[yy, xx] = 0; lastt[yy, xx] = -1; firstt[yy, xx] = -1; cnt[yy, xx] = 0; stamp[yy, xx] = 0
    for i in range(bx.size): g[o + by[i], o + bx[i]] = 0


@njit(parallel=True, cache=True)
def batch(cx, cy, off, h, tmax, G, legal, gcodes, ext, vdir, KS, rows, nr, out, e5, ivout):
    n = off.size - 1
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32); firstt = np.full((G, G), -1, np.int32)
        cnt = np.zeros((G, G), np.uint16); stamp = np.zeros((G, G), np.int32); sid = np.zeros(1, np.int32)
        ivs_t = np.zeros(ICAP, np.int64); ivs_a = np.zeros(ICAP, np.int64); ivs_f = np.zeros((ICAP, NK + 1), np.int64)
        for i in range(ch, n, NCH):
            one(cx[off[i]:off[i + 1]], cy[off[i]:off[i + 1]], h, tmax, G, legal, gcodes, ext, vdir, KS, g, lastt, firstt, cnt, stamp,
                sid, rows[i], nr[i], out[i], e5[i], ivs_t, ivs_a, ivs_f)
            if ivout.shape[1] > 1:
                m = min(out[i, 6], ivout.shape[1])
                for q in range(m): ivout[i, q, 0] = ivs_t[q]; ivout[i, q, 1] = ivs_a[q]


_T = None


def _tables():
    global _T
    if _T is None:
        legal = tables()[0]; gcodes, gwords, ext = ext_words(); vdir = directions(gcodes, gwords); _T = (legal, gcodes, ext, vdir)
    return _T


def simulate(cells, h, tmax=10_000_000, G=1024, rcap=RCAP, keep_rows=True, ivlog=0):
    """cells: list of (xs, ys) arrays per orbit. Returns rows [orbit, cols...], out, e5, overflow."""
    legal, gcodes, ext, vdir = _tables()
    n = len(cells); off = np.zeros(n + 1, np.int64)
    for i, (xs, ys) in enumerate(cells): off[i + 1] = off[i] + len(xs)
    cx = np.concatenate([np.asarray(c[0], np.int64) for c in cells]) if off[-1] else np.zeros(0, np.int64)
    cy = np.concatenate([np.asarray(c[1], np.int64) for c in cells]) if off[-1] else np.zeros(0, np.int64)
    rows = np.full((n, rcap, NC), -2, np.int64)
    nr = np.zeros((n, 1), np.int64); out = np.zeros((n, NO), np.int64); e5 = np.zeros((n, NK + 1, 5), np.float64)
    ivout = np.full((n, max(ivlog, 1), 2), -1, np.int64)
    batch(cx, cy, off, h, tmax, G, legal, gcodes, ext, vdir, KS, rows, nr, out, e5, ivout)
    over = int((out[:, 5] > rcap).sum())
    if keep_rows:
        oi, si = np.nonzero(rows[:, :, 0] >= 0)
        R = np.column_stack([oi, rows[oi, si]])
    else:
        R = None
    if ivlog: return R, out, e5, over, ivout
    return R, out, e5, over
