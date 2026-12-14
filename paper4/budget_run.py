"""paper3（PREREG_budget.md）：回避の間隔を、間隔の中で初めて読んだ初期の黒マスの数 k で分ける（L = 22）。
あわせて、長さ22の到来ごとの捕獲（長さ LCAP = 2000）の割合 h(A)。
  python paper3/budget_run.py ref
  python paper3/budget_run.py run Q0|Q1|Q2 [stop1]
  python paper3/budget_run.py summary
"""
import sys, os, time, json
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3"))
from fate_confirm import tables  # noqa: E402
from avoid_bigA import ABIN, NAB, HB, LCAP, TMAX, G, NTH, abin  # noqa: E402

L22 = 22; NK = 9
POP = {"Q1": (401, 0.01, 20261233, 20000, 250), "Q2": (21, 0.5, 20261234, 20000, 250),
       "Q0": (5, None, None, 1 << 25, 1 << 20)}
OUT = os.path.join(ROOT, "paper3")


@njit(cache=True)
def one(board, Lb, legal, tmax, g, v, hk, arr, cap, res):
    """hk[k, gap]; arr[abin], cap[abin]; res: [status, A_end, n_arrivals, n_captures]"""
    o = G // 2; h0 = Lb // 2
    for i in range(Lb):
        for j in range(Lb):
            g[o + i - h0, o + j - h0] = board[i, j]
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; A = 0; cur = 0
    minx = -h0; maxx = h0; miny = -h0; maxy = h0
    av = 0; kk = 0; abin_cur = -1; status = 0; na = 0; nc = 0
    for t in range(tmax):
        c = g[o + y, o + x]
        if v[o + y, o + x] == 0:
            v[o + y, o + x] = 1; A += 1
            if cur < L22:
                av += 1
                if c == 1: kk += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    hk[kk if kk < NK - 1 else NK - 1, av if av < HB else HB] += 1
                    abin_cur = abin(A); arr[abin_cur] += 1; na += 1
                    av = 0; kk = 0
                if cur >= LCAP:
                    cap[abin_cur] += 1; nc += 1; status = 1; break
            else:
                lastv = t; cur = 0
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) > o - 200 or abs(y) > o - 200:
            status = -1; break
    res[0] = status; res[1] = A; res[2] = na; res[3] = nc
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; v[o + yy, o + xx] = 0


@njit(parallel=True, cache=True)
def batch(boards, Lb, legal, tmax, hk, arr, cap, res):
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        for i in range(th, boards.shape[0], NTH):
            one(boards[i], Lb, legal, tmax, g, v, hk[th], arr[th], cap[th], res[i])


def run_boards(B, legal, tmax=TMAX):
    hk = np.zeros((NTH, NK, HB + 1), np.int64); arr = np.zeros((NTH, NAB), np.int64); cap = np.zeros((NTH, NAB), np.int64)
    res = np.zeros((B.shape[0], 4), np.int64)
    batch(B, B.shape[1], legal, tmax, hk, arr, cap, res)
    return hk.sum(0), arr.sum(0), cap.sum(0), res


def boards(pop, k):
    Lb, rho, seed, n, ch = POP[pop]
    if pop == "Q0":
        c = np.arange(k * ch, min((k + 1) * ch, n), dtype=np.int64)
        bits = ((c[:, None] >> np.arange(25)[None, :]) & 1).astype(np.uint8)
        return bits.reshape(-1, 5, 5)          # board[i // 5, i % 5] = bit i (row = y), as in the census
    m = min(ch, n - k * ch)
    return (np.random.default_rng(seed * 1000 + k).random((m, Lb, Lb)) < rho).astype(np.uint8)


def ref(legal):
    for Lb in (11, 21):
        B = (np.random.default_rng(777 * 1000 + Lb).random((10, Lb, Lb)) < 0.5).astype(np.uint8)
        hk, arr, cap, res = run_boards(B, legal, tmax=3_000_000)
        mk = np.zeros(NK, np.int64); na = 0; nc = 0
        for j in range(10):
            h0 = Lb // 2; col = {}
            for i in range(Lb):
                for jj in range(Lb):
                    if B[j, i, jj]: col[(jj - h0, i - h0)] = 1
            x = y = d = 0; turns = []; lastv = 8; cur = 0; vis = set(); av = 0; kk = 0
            for t in range(3_000_000):
                c = col.get((x, y), 0)
                if (x, y) not in vis:
                    vis.add((x, y))
                    if cur < L22:
                        av += 1; kk += c
                turns.append(1 if c == 0 else 0)
                d = (d + 1) % 4 if c == 0 else (d + 3) % 4
                col[(x, y)] = 1 - c
                if t >= 9:
                    w = 0
                    for b in turns[-10:]: w = (w << 1) | b
                    if legal[w]:
                        cur = t - lastv
                        if cur == L22:
                            kb = min(kk, NK - 1); mk[kb] = max(mk[kb], av); na += 1; av = 0; kk = 0
                        if cur >= LCAP: nc += 1; break
                    else:
                        lastv = t; cur = 0
                x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
        got_mk = np.array([np.nonzero(hk[k])[0].max() if hk[k].sum() else 0 for k in range(NK)])
        assert np.array_equal(got_mk, mk), (Lb, got_mk, mk)
        assert int(arr.sum()) == na and int(cap.sum()) == nc == 10, (Lb, arr.sum(), na, cap.sum(), nc)
    print("reference check: 20 orbits agree (max gap by k, arrivals, captures)")


def run(pop, stop1):
    legal = tables()[0]
    Lb, rho, seed, n, ch = POP[pop]
    for k in range((n + ch - 1) // ch):
        fn = os.path.join(OUT, f"budget_{pop}_{k}.npz")
        if os.path.exists(fn): continue
        t0 = time.time(); hk, arr, cap, res = run_boards(boards(pop, k), legal)
        np.savez_compressed(fn + ".tmp.npz", hk=hk, arr=arr, cap=cap, res=res); os.replace(fn + ".tmp.npz", fn)
        with open(os.path.join(OUT, "budget_run.log"), "a", encoding="utf-8") as f:
            f.write(f"{pop} chunk {k}: {time.time() - t0:.0f}s captured {int((res[:, 0] == 1).sum())} "
                    f"tmax {int((res[:, 0] == 0).sum())} edge {int((res[:, 0] == -1).sum())} "
                    f"captures!=1 {int((res[:, 3] != (res[:, 0] == 1)).sum())}\n")
        if stop1: return


def summary():
    out = {}; hv = np.arange(HB + 1)
    for pop, (Lb, rho, seed, n, ch) in POP.items():
        zs = [np.load(os.path.join(OUT, f"budget_{pop}_{k}.npz")) for k in range((n + ch - 1) // ch)]
        hk = sum(z["hk"] for z in zs); arr = sum(z["arr"] for z in zs); cap = sum(z["cap"] for z in zs)
        res = np.concatenate([z["res"] for z in zs]); st = res[:, 0]
        o = {"orbits": int(len(res)), "captured": int((st == 1).sum()), "tmax": int((st == 0).sum()),
             "edge": int((st == -1).sum()), "captures_ne_status": int((res[:, 3] != (st == 1)).sum()), "by_k": [], "h": []}
        for k in range(NK):
            h = hk[k]; nn = int(h.sum())
            if nn == 0: o["by_k"].append({"k": k, "n": 0}); continue
            cdf = np.cumsum(h) / nn
            o["by_k"].append({"k": k if k < NK - 1 else f">={k}", "n": nn, "mean": round(float((h * hv).sum() / nn), 3),
                              "q99": int(np.searchsorted(cdf, .99)), "q9999": int(np.searchsorted(cdf, .9999)),
                              "max": int(np.nonzero(h)[0].max()), "capped": int(h[HB])})
        for b in range(NAB):
            o["h"].append({"Abin": int(ABIN[b]), "arrivals": int(arr[b]), "captures": int(cap[b]),
                           "h": (float(cap[b] / arr[b]) if arr[b] else None)})
        out[pop] = o
    json.dump(out, open(os.path.join(OUT, "budget_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "ref": ref(tables()[0])
    elif m == "run": run(sys.argv[2], len(sys.argv) > 3 and sys.argv[3] == "stop1")
    else: summary()
