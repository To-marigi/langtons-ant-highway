"""paper3（PREREG_bigA.md）：探索面積が数万の母集団（P1 疎な 401x401、P2 密な 21x21）での回避の間隔。
回避の間隔：到来の間に訪れた新しいマスのうち、訪れた時点で進行中のランの長さが L 未満だったものの数（PREREG_gaps_addendum.md）。
捕獲：合法ランの長さが LCAP = 2000 に達した時点。最大 TMAX 手。
実行は作業ツリーの最上位から：
  python paper3/avoid_bigA.py ref          -> 素朴な Python との突き合わせ（種 777、21x21 密度 1/2 と 11x11 密度 1/2 の各10軌道）
  python paper3/avoid_bigA.py run P1|P2 [stop1]
  python paper3/avoid_bigA.py summary
"""
import sys, os, time, json
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from fate_confirm import tables  # noqa: E402

LS = np.array([1, 10, 22, 50, 104], np.int64); NL = 5
ABIN = np.array([0, 250, 500, 1000, 2000, 4000, 8000, 16000, 32000], np.int64); NAB = 9; HB = 4096
LCAP = 2000; TMAX = 40_000_000; G = 2048; NTH = 12; CH = 250
POP = {"P1": (401, 0.01, 20261231, 20000), "P2": (21, 0.5, 20261232, 20000)}
OUT = os.path.join(ROOT, "paper3")


@njit(cache=True)
def abin(a):
    b = 0
    for i in range(NAB):
        if a >= ABIN[i]: b = i
    return b


@njit(cache=True)
def one(board, Lb, legal, Ls, tmax, g, v, hist, res):
    """res: [maxavoid x5, Astart_of_max x5, count x5, A_cap, status(1 cap / 0 tmax / -1 edge), steps]"""
    o = G // 2; h0 = Lb // 2
    for i in range(Lb):
        for j in range(Lb):
            g[o + i - h0, o + j - h0] = board[i, j]
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; A = 0; cur = 0
    minx = -h0; maxx = h0; miny = -h0; maxy = h0
    alast = np.zeros(NL, np.int64); av = np.zeros(NL, np.int64)
    status = 0; tt = tmax
    for t in range(tmax):
        if v[o + y, o + x] == 0:
            v[o + y, o + x] = 1; A += 1
            for k in range(NL):
                if cur < Ls[k]: av[k] += 1
        c = g[o + y, o + x]
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                for k in range(NL):
                    if cur == Ls[k]:
                        gc = av[k]
                        hist[k, abin(alast[k]), gc if gc < HB else HB] += 1
                        if gc > res[k]:
                            res[k] = gc; res[NL + k] = alast[k]
                        res[2 * NL + k] += 1
                        alast[k] = A; av[k] = 0
                if cur >= LCAP:
                    status = 1; tt = t; break
            else:
                lastv = t; cur = 0
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) > o - 200 or abs(y) > o - 200:
            status = -1; tt = t; break
    res[3 * NL] = A; res[3 * NL + 1] = status; res[3 * NL + 2] = tt
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; v[o + yy, o + xx] = 0


@njit(parallel=True, cache=True)
def batch(boards, Lb, legal, Ls, tmax, hist, res):
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        for i in range(th, boards.shape[0], NTH):
            one(boards[i], Lb, legal, Ls, tmax, g, v, hist[th], res[i])


def run_boards(B, legal, tmax=TMAX):
    hist = np.zeros((NTH, NL, NAB, HB + 1), np.int64)
    res = np.zeros((B.shape[0], 3 * NL + 3), np.int64)
    batch(B, B.shape[1], legal, LS, tmax, hist, res)
    return hist.sum(0), res


def boards(Lb, rho, seed, k, n):
    return (np.random.default_rng(seed * 1000 + k).random((n, Lb, Lb)) < rho).astype(np.uint8)


def ref(legal):
    for Lb in (21, 11):
        B = boards(Lb, 0.5, 777, Lb, 10)
        _, res = run_boards(B, legal, tmax=3_000_000)
        Ls = [int(v) for v in LS]
        for j in range(10):
            h0 = Lb // 2; col = {}
            for i in range(Lb):
                for jj in range(Lb):
                    if B[j, i, jj]: col[(jj - h0, i - h0)] = 1
            x = y = d = 0; turns = []; lastv = 8; cur = 0; vis = set(); A = 0
            av = [0] * 5; mx = [0] * 5; cnt = [0] * 5; status = 0
            for t in range(3_000_000):
                if (x, y) not in vis:
                    vis.add((x, y)); A += 1
                    for k, L in enumerate(Ls):
                        if cur < L: av[k] += 1
                c = col.get((x, y), 0); turns.append(1 if c == 0 else 0)
                d = (d + 1) % 4 if c == 0 else (d + 3) % 4
                col[(x, y)] = 1 - c
                if t >= 9:
                    w = 0
                    for b in turns[-10:]: w = (w << 1) | b
                    if legal[w]:
                        cur = t - lastv
                        for k, L in enumerate(Ls):
                            if cur == L:
                                mx[k] = max(mx[k], av[k]); av[k] = 0; cnt[k] += 1
                        if cur >= LCAP: status = 1; break
                    else:
                        lastv = t; cur = 0
                x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
            got = [int(v) for v in res[j, 0:5]] + [int(v) for v in res[j, 10:15]] + [int(res[j, 15]), int(res[j, 16])]
            exp = mx + cnt + [A, status]
            assert got == exp, (Lb, j, got, exp)
    print("reference check: 20 orbits agree (max avoidance gap, arrivals, A at capture, status)")


def run(pop, stop1):
    legal = tables()[0]
    Lb, rho, seed, n = POP[pop]
    for k in range((n + CH - 1) // CH):
        fn = os.path.join(OUT, f"bigA_{pop}_{k}.npz")
        if os.path.exists(fn): continue
        t0 = time.time()
        hist, res = run_boards(boards(Lb, rho, seed, k, min(CH, n - k * CH)), legal)
        np.savez_compressed(fn + ".tmp.npz", hist=hist, res=res); os.replace(fn + ".tmp.npz", fn)
        with open(os.path.join(OUT, "avoid_bigA.log"), "a", encoding="utf-8") as f:
            f.write(f"{pop} chunk {k}: {time.time() - t0:.0f}s captured {int((res[:, 16] == 1).sum())} "
                    f"tmax {int((res[:, 16] == 0).sum())} edge {int((res[:, 16] == -1).sum())}\n")
        if stop1: return


def summary():
    out = {}
    hv = np.arange(HB + 1)
    for pop, (Lb, rho, seed, n) in POP.items():
        nk = (n + CH - 1) // CH
        zs = [np.load(os.path.join(OUT, f"bigA_{pop}_{k}.npz")) for k in range(nk)]
        hist = sum(z["hist"] for z in zs); res = np.concatenate([z["res"] for z in zs])
        st = res[:, 16]; acap = res[st == 1, 15]
        o = {"orbits": int(len(res)), "captured": int((st == 1).sum()), "tmax": int((st == 0).sum()),
             "edge": int((st == -1).sum()), "A_cap_pct_10_50_90_max": [float(v) for v in np.percentile(acap, [10, 50, 90, 100])],
             "L": {}}
        for k, L in enumerate(LS):
            mg = res[:, k]; i = int(mg.argmax()); rows = []
            for b in range(NAB):
                h = hist[k, b]; nn = int(h.sum())
                if nn == 0: rows.append({"Abin": int(ABIN[b]), "n": 0}); continue
                cdf = np.cumsum(h) / nn; q = lambda p: int(np.searchsorted(cdf, p))
                rows.append({"Abin": int(ABIN[b]), "n": nn, "mean": round(float((h * hv).sum() / nn), 3), "q50": q(.5),
                             "q99": q(.99), "q999": q(.999), "q9999": q(.9999), "max": int(np.nonzero(h)[0].max()),
                             "capped": int(h[HB])})
            o["L"][int(L)] = {"N_max": int(mg.max()), "argmax_orbit": i, "Astart_of_max": int(res[i, NL + k]),
                              "status_of_argmax": int(st[i]), "A_end_of_argmax": int(res[i, 15]), "by_Astart": rows}
        out[pop] = o
    json.dump(out, open(os.path.join(OUT, "bigA_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "ref": ref(tables()[0])
    elif m == "run": run(sys.argv[2], len(sys.argv) > 3 and sys.argv[3] == "stop1")
    else: summary()
