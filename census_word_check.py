"""Census-wide checks (all 33,554,432 5x5 configurations, CPU, numba).
(3) The certified highway is the standard highway word: the 104 reads at times T+300 .. T+403 (T = census transient,
    trans_n5.npy) must equal a cyclic rotation of the standard word (ke_cert.standard_word, R = white read = 1).
(2) Entrances of runs reaching length 100: same run definition as explore_mines.py (legal 10-letter windows of the
    highway word; the entrance = the 30 letters (h >> 1) & mask taken when l == 21; a run reaches length 100 when
    l == 99). Distinct entrance codes are counted in per-thread hash tables and compared with the 54 of F§11.
Usage: python census_word_check.py full      -> chunks census_word_<c0>.npz (atomic, skipped on restart)
       python census_word_check.py s5        -> the s5 sample (rng 11, 200,000 configurations), code check
"""
import sys, os, time, json
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from ke_cert import standard_word

HS = 1 << 16; NTH = 12; G = 2048; CH = 1 << 22


@njit(cache=True)
def hadd(keys, vals, k):
    i = (k * 0x9E3779B1) & (HS - 1)
    while True:
        if keys[i] == k: vals[i] += 1; return
        if keys[i] == -1: keys[i] = k; vals[i] = 1; return
        i = (i + 1) & (HS - 1)


@njit(cache=True)
def one(cfg, T, legal, wcodes, g, keys, vals, res):
    """res: [word_ok (1/0), edge (1/0), runs reaching 100]"""
    o = G // 2
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1); m104 = (np.uint64(1) << np.uint64(104 - 64)) - np.uint64(1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; pend = np.int64(-1); n100 = 0
    minx = -2; maxx = 2; miny = -2; maxy = 2
    lo = np.uint64(0); hi = np.uint64(0)   # 104-letter read window (hi: top 40 bits)
    edge = 0
    for t in range(T + 404):
        c = g[o + y, o + x]
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        if t >= T + 300:
            hi = ((hi << np.uint64(1)) | (lo >> np.uint64(63))) & m104
            lo = (lo << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill:
                if l == 21: pend = np.int64((h >> np.uint64(1)) & mask)
                elif l == 99:
                    n100 += 1; hadd(keys, vals, pend)
            if ill: lastv = t; pend = -1
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) >= o - 2 or abs(y) >= o - 2:
            edge = 1; break
    ok = 0
    if edge == 0:
        for p in range(104):
            if wcodes[p, 0] == hi and wcodes[p, 1] == lo: ok = 1; break
    res[0] = ok; res[1] = edge; res[2] = n100
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, wcodes, keys, vals, res):
    M = cfgs.size
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8)
        for i in range(th, M, NTH):
            one(cfgs[i], Ts[i], legal, wcodes, g, keys[th], vals[th], res[i])


def word_codes():
    W = [1 if c == 1 else 0 for c in standard_word()]
    out = np.zeros((104, 2), np.uint64)
    for p in range(104):
        w = W[p:] + W[:p]; v = 0
        for b in w: v = (v << 1) | b
        out[p, 0] = np.uint64(v >> 64); out[p, 1] = np.uint64(v & ((1 << 64) - 1))
    return out


def run(cfgs, Ts, legal, wcodes):
    keys = np.full((NTH, HS), -1, np.int64); vals = np.zeros((NTH, HS), np.int64)
    res = np.zeros((cfgs.size, 3), np.int64)
    batch(cfgs, Ts, legal, wcodes, keys, vals, res)
    cnt = {}
    for th in range(NTH):
        for k, v in zip(keys[th], vals[th]):
            if k != -1: cnt[int(k)] = cnt.get(int(k), 0) + int(v)
    return res, cnt


if __name__ == "__main__":
    mode = sys.argv[1]
    legal, good, bad, known = tables(); wcodes = word_codes()
    T = np.load("trans_n5.npy").astype(np.int64)
    if mode == "s5":
        cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
        t0 = time.time(); res, cnt = run(cf, T[cf], legal, wcodes)
        ks = set(cnt); kn = set(int(k) for k in known)
        print(f"s5: {time.time() - t0:.0f}s; word ok {int(res[:, 0].sum())}/{len(cf)}, edge {int(res[:, 1].sum())}; "
              f"runs reaching 100 {int(res[:, 2].sum())}; distinct entrances {len(ks)}; equal to the 54 of F§11: {ks == kn}; "
              f"pending -1 counted: {cnt.get(-1, 0)}")
    else:
        for c0 in range(0, T.size, CH):
            fn = f"census_word_{c0}.npz"
            if os.path.exists(fn): continue
            cf = np.arange(c0, min(c0 + CH, T.size), dtype=np.int64)
            t0 = time.time(); res, cnt = run(cf, T[cf], legal, wcodes)
            bad_w = cf[(res[:, 0] == 0) & (res[:, 1] == 0)]; edge = cf[res[:, 1] == 1]
            tmp = fn + ".tmp.npz"
            np.savez_compressed(tmp, keys=np.array(list(cnt.keys()), np.int64), vals=np.array(list(cnt.values()), np.int64),
                                bad_word=bad_w, edge=edge, n100=res[:, 2])
            os.replace(tmp, fn)
            print(f"chunk {c0}: {cf.size} cfgs {time.time() - t0:.0f}s; word mismatch {bad_w.size}, edge {edge.size}, "
                  f"distinct entrances {len(cnt)}", flush=True)
