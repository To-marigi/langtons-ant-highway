"""Window-defined vs alignment-defined legal runs (FINDINGS_2 §21; for PREREG_alignment.md).

Window run (as attempts.py / fate_confirm.py): the stretch between two illegal 10-letter windows (Ke's L10); its length
l is the number of legal windows.
Aligned run: the longest suffix of the turn word that is a factor of the periodic highway word W (period 104), tracked
online with a suffix automaton of W^4 (exact up to 313 letters; switched at 290, beyond that the phase is followed directly, and on a
mismatch the last 300 letters are re-fed). An aligned run continues while that suffix grows by one letter per step
and ends when it does not. Its length is a = (letters of the factor) - 9, so that a run that is one factor
throughout has a = l. Every factor's windows are legal, so an aligned run lies inside one window run and a <= l.

Per orbit (run to T + 300, as attempts.py), recorded:
  window runs of length >= 52: (l, area at start, max a inside the run, entrance class 0 G / 1 B / 2 other / -1 none)
  aligned runs of length >= 52: (a, area at start, window length l of the run containing its end, end time - lastv)
  the final (open) window run and aligned run; info = (n window, n aligned, overflow, A_T, edge)
Entrance class: at window length 21 the 30 letters from lastv - 8 are matched against the frozen lists (PREREG_fate.md).
"""
import numpy as np
from numba import njit, prange
from ke_cert import standard_word
from fate_confirm import tables, member

CAPW = 64; CAPA = 64; LMIN = 52; NCH = 256; BIG = 300; HB = 512


def automaton():
    W = [1 if c == 1 else 0 for c in standard_word()]
    S = W * 4                     # every factor of length <= 313 occurs in W^4
    nxt = [[-1, -1]]; link = [-1]; slen = [0]; fpos = [-1]; last = 0
    for i, c in enumerate(S):
        cur = len(slen); nxt.append([-1, -1]); slen.append(slen[last] + 1); link.append(0); fpos.append(i)
        p = last
        while p != -1 and nxt[p][c] == -1: nxt[p][c] = cur; p = link[p]
        if p != -1:
            q = nxt[p][c]
            if slen[p] + 1 == slen[q]: link[cur] = q
            else:
                cl = len(slen); nxt.append(list(nxt[q])); slen.append(slen[p] + 1); link.append(link[q]); fpos.append(fpos[q])
                while p != -1 and nxt[p][c] == q: nxt[p][c] = cl; p = link[p]
                link[q] = cl; link[cur] = cl
        last = cur
    return (np.array(nxt, np.int64), np.array(link, np.int64), np.array(slen, np.int64), np.array(fpos, np.int64),
            np.array(W, np.int64))


@njit(cache=True)
def feed(c, v, l, nxt, link, slen):
    while v != 0 and nxt[v, c] == -1:
        v = link[v]; l = slen[v]
    if nxt[v, c] != -1: return nxt[v, c], l + 1
    return 0, 0


@njit(cache=True)
def one(cfg, T, legal, good, bad, nxt, link, slen, fpos, W, G, g, vis, hist, ahist, wr, ar, info):
    o = G // 2
    g[:, :] = 0; vis[:, :] = 0
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); area = 0
    lastv = 8; w_area = 0; w_maxa = -9; w_cls = -1
    v = 0; f = 0; big = False; ph = 0; a_start_t = 0
    nw = 0; na = 0; over = 0
    for t in range(T + 300):
        if t == lastv + 1:
            w_area = area; w_maxa = -9; w_cls = -1
        ahist[t] = area
        if t == T: info[3] = area
        if vis[o + y, o + x] == 0: vis[o + y, o + x] = 1; area += 1
        c = g[o + y, o + x]
        tr = 1 if c == 0 else 0
        hist[t % HB] = tr
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        # aligned suffix
        fprev = f
        if big:
            if tr == W[ph]: f += 1; ph = (ph + 1) % 104
            else:
                big = False; v = 0; f = 0
                for j in range(t - BIG + 1, t + 1):
                    if j >= 0: v, f = feed(hist[j % HB], v, f, nxt, link, slen)
        else:
            v, f = feed(tr, v, f, nxt, link, slen)
            if f >= BIG - 10:
                big = True; ph = (fpos[v] + 1) % 104
        if f != fprev + 1:                                   # the aligned run that ended at t-1 had fprev letters
            a = fprev - 9
            if a >= LMIN:
                if na < CAPA:
                    ar[na, 0] = a; ar[na, 1] = ahist[t - fprev]; ar[na, 2] = t - 1 - lastv - 0; ar[na, 3] = t - 1
                    na += 1
                else: over += 1
        a_now = f - 9
        if a_now > w_maxa: w_maxa = a_now
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21:
                code = np.int64((h >> np.uint64(1)) & mask)
                w_cls = 0 if member(code, good) else (1 if member(code, bad) else 2)
            if ill:
                if l >= LMIN:
                    if nw < CAPW:
                        wr[nw, 0] = l; wr[nw, 1] = w_area; wr[nw, 2] = w_maxa; wr[nw, 3] = w_cls; nw += 1
                    else: over += 1
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40:
            info[4] = 1; return
    # final runs (open at T + 300)
    tl = T + 300
    wr[CAPW, 0] = tl - lastv - 1; wr[CAPW, 1] = w_area; wr[CAPW, 2] = w_maxa; wr[CAPW, 3] = w_cls
    ar[CAPA, 0] = f - 9; ar[CAPA, 1] = ahist[tl - f] if f <= tl else -1; ar[CAPA, 2] = tl - 1 - lastv; ar[CAPA, 3] = tl - 1
    info[0] = nw; info[1] = na; info[2] = over


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, bad, nxt, link, slen, fpos, W, G, wr, ar, info, tmax):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); vis = np.zeros((G, G), np.uint8)
        hist = np.zeros(HB, np.int64); ahist = np.zeros(tmax + 400, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, bad, nxt, link, slen, fpos, W, G, g, vis, hist, ahist, wr[i], ar[i], info[i])


def simulate(cf, T):
    legal, good, bad, known = tables()
    nxt, link, slen, fpos, W = automaton()
    M = cf.size
    wr = np.full((M, CAPW + 1, 4), -2, np.int64); ar = np.full((M, CAPA + 1, 4), -2, np.int64); info = np.zeros((M, 5), np.int64)
    batch(cf, T[cf], legal, good, bad, nxt, link, slen, fpos, W, 1024, wr, ar, info, int(T[cf].max()))
    return wr, ar, info


def selftest():
    """automaton vs brute force on random words and on highway pieces"""
    nxt, link, slen, fpos, W = automaton()
    S = "".join(map(str, W)) * 6
    rng = np.random.default_rng(0)
    for trial in range(300):
        if trial % 3 == 0: k = rng.integers(0, 104); w = [int(ch) for ch in S[k:k + rng.integers(1, 400)]]
        else: w = list(rng.integers(0, 2, rng.integers(1, 60)))
        if trial % 5 == 0 and len(w) > 5: w[rng.integers(0, len(w))] ^= 1
        v = 0; l = 0
        for i, c in enumerate(w):
            v, l = feed(c, v, l, nxt, link, slen)
            s = "".join(map(str, w[:i + 1]))
            m = next(k for k in range(len(s) + 1) if s[k:] in S)
            if min(len(s) - m, 312) != l and not (len(s) - m > 290):
                raise AssertionError((trial, i, l, len(s) - m))
    print("automaton self-test passed")


if __name__ == "__main__":
    selftest()
