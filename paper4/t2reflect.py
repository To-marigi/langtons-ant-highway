"""paper4 路線6（PREREG_T2reflect.md、8596e6e + 追記 90db0ab）：ハイウェイの錨 a_j のまわりの 12×12 の窓に b ≤ 3 個の黒。
軌道の量は t2search.sim2（PREREG_T2search2.md の止める規則）で数え、D_back は別の小さな関数で同じ軌道を走らせ直して数える。
リポジトリの根から実行する。
  python paper4/t2reflect.py check     -> §4 の確認
  python paper4/t2reflect.py screen    -> ふるい（b = 1..3、j = 64, 128）。2^15 配置の塊ごとに原子的に保存し、再開できる
  python paper4/t2reflect.py confirm   -> 印の付いた配置を j = 32, 64, 128, 256 で
  python paper4/t2reflect.py judge     -> §2・§3・§8 の判定と報告
"""
import sys, os, time, json, itertools
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("TR_OUT", os.path.join(ROOT, "paper4", "out_t2reflect"))
os.environ["T2_OUT"] = OUT; os.environ["T2_STOP"] = "edge"
sys.path.insert(0, os.path.join(ROOT, "paper4"))
import t2search as T  # noqa: E402
from fate_confirm import tables  # noqa: E402

CH = int(os.environ.get("TR_CH", str(1 << 15)))
BMAX = int(os.environ.get("TR_BMAX", "3"))
LIMIT = int(os.environ.get("TR_LIMIT", "0"))          # 試験用：b ごとの配置の数を先頭から切る（0 で無効）
KILLAFTER = int(os.environ.get("TR_KILLAFTER", "0")); KILL = [0]
JS = [64, 128]; JC = [32, 64, 128, 256]
SX, SY = -1, 1                                       # 全部白のハイウェイの進む向きの符号 s
os.makedirs(OUT, exist_ok=True)


def log(s): T.log("run.log", s)


def win_cell(n):                                     # 番号 n = 12·(v + 6) + (u + 6) → (u, v)
    return (n % 12 - 6, n // 12 - 6)


def combos(b):
    L = list(itertools.combinations(range(144), b))
    return L[:LIMIT] if LIMIT else L


def cells_of(combo, j):
    a = T.anchor(j)
    return np.array([[a[0] + win_cell(n)[0], a[1] + win_cell(n)[1]] for n in combo], np.int64)


@njit(cache=True)
def _dback(g, cx, cy, lo, hi, tau1, tend):
    """同じ軌道を t = 0..tend で走らせ、D_back = max_{τ₁ ≤ t ≤ tend} s·(p(τ₁) − p(t))。p(t) は手 t で読むマス。"""
    o = T.G2 // 2
    for q in range(lo, hi):
        g[o + cy[q], o + cx[q]] = 1
    x = 0; y = 0; d = 0; base = 0; best = -1
    minx = 0; maxx = 0; miny = 0; maxy = 0
    for t in range(tend + 1):
        if t == tau1:
            base = SX * x + SY * y; best = 0
        elif t > tau1 and tau1 >= 0:
            dd = base - (SX * x + SY * y)
            if dd > best: best = dd
        c = g[o + y, o + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if d == 0: y -= 1
        elif d == 1: x += 1
        elif d == 2: y += 1
        else: x -= 1
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0
    for q in range(lo, hi):
        g[o + cy[q], o + cx[q]] = 0
    return best


@njit(parallel=True, cache=True)
def _dback_batch(cx, cy, off, tau1, tend, res):
    N = off.size - 1
    for th in prange(T.NTH):
        g = np.zeros((T.G2, T.G2), np.uint8)
        for i in range(th, N, T.NTH):
            res[i] = _dback(g, cx, cy, off[i], off[i + 1], tau1[i], tend[i])


def evalR(cells_list, legal):
    out = T.eval2(cells_list, legal, T.TMAX)
    off = np.zeros(len(cells_list) + 1, np.int64); off[1:] = np.cumsum([len(c) for c in cells_list])
    cat = np.concatenate(cells_list)
    db = np.zeros(len(cells_list), np.int64)
    _dback_batch(np.ascontiguousarray(cat[:, 0]), np.ascontiguousarray(cat[:, 1]), off,
                 np.ascontiguousarray(out[:, T.F_TAU1]), np.ascontiguousarray(out[:, T.F_TEND]), db)
    return out, db


def naive_dback(cells, tau1, tend):
    col = {(int(a), int(b)): 1 for a, b in cells}; x = y = d = 0; best = -1; base = 0
    for t in range(tend + 1):
        if t == tau1: base = SX * x + SY * y; best = 0
        elif tau1 >= 0 and t > tau1: best = max(best, base - (SX * x + SY * y))
        c = col.get((x, y), 0)
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
    return best


def _bump():
    KILL[0] += 1
    if KILLAFTER and KILL[0] >= KILLAFTER:
        log(f"試験：塊を {KILL[0]} 個保存したところで強制終了"); os._exit(3)


def _stage(tag, cl_fn, n, legal):
    """n 配置を CH ずつの塊で走らせ、{tag}.npz にまとめる。"""
    f = os.path.join(OUT, f"{tag}.npz")
    if os.path.exists(f): return
    nch = (n + CH - 1) // CH
    for k in range(nch):
        fc = os.path.join(OUT, f"{tag}_c{k}.npz")
        if os.path.exists(fc): continue
        t0 = time.time(); lo, hi = k * CH, min(n, (k + 1) * CH)
        out, db = evalR(cl_fn(lo, hi), legal)
        viol = int((out[:, T.F_SIGMA] > 22 * out[:, T.F_V] + 31).sum())
        T.atomic_savez(fc, out=out, db=db)
        log(f"{tag} 塊 {k + 1}/{nch}: {hi - lo} 配置 {time.time() - t0:.1f}s 確定 {int((out[:, 0] == 2).sum())} "
            f"端(未確定) {int((out[:, 0] == -1).sum())} tmax {int((out[:, 0] == 0).sum())} 黒を読まない {int((out[:, T.F_TAU1] < 0).sum())} "
            f"G_post 最大 {int(out[:, T.F_GPOST].max())} D_back 最大 {int(db.max())} V 最大 {int(out[:, T.F_V].max())} Σ≤22V+31 の違反 {viol}")
        if viol: log("Σ ≤ 22V + 31 が破れた：コードの誤りとして止める（§4）"); sys.exit(1)
        _bump()
    po, pd = [], []
    for k in range(nch):
        with np.load(os.path.join(OUT, f"{tag}_c{k}.npz")) as z: po.append(z["out"]); pd.append(z["db"])
    T.atomic_savez(f, out=np.concatenate(po), db=np.concatenate(pd))
    for k in range(nch): os.remove(os.path.join(OUT, f"{tag}_c{k}.npz"))
    log(f"{tag}: まとめて保存（{n} 配置）")


def screen():
    legal = tables()[0]
    for b in range(1, BMAX + 1):
        C = combos(b)
        for j in JS:
            _stage(f"screen_b{b}_j{j}", lambda lo, hi, C=C, j=j: [cells_of(c, j) for c in C[lo:hi]], len(C), legal)


def flags():
    res = {}
    for b in range(1, BMAX + 1):
        with np.load(os.path.join(OUT, f"screen_b{b}_j64.npz")) as z: o1, d1 = z["out"], z["db"]
        with np.load(os.path.join(OUT, f"screen_b{b}_j128.npz")) as z: o2, d2 = z["out"], z["db"]
        rd = (o1[:, T.F_TAU1] >= 0) & (o2[:, T.F_TAU1] >= 0)
        fg = rd & (o2[:, T.F_GPOST] >= o1[:, T.F_GPOST] + 32)
        fd = rd & (d2 >= d1 + 64)
        res[b] = (np.nonzero(fg | fd)[0], int(fg.sum()), int(fd.sum()), int((fg & fd).sum()))
    return res


def confirm():
    legal = tables()[0]
    for b, (idx, *_r) in flags().items():
        if len(idx) == 0: continue
        C = combos(b); sel = [C[i] for i in idx]
        for j in JC:
            _stage(f"confirm_b{b}_j{j}", lambda lo, hi, sel=sel, j=j: [cells_of(c, j) for c in sel[lo:hi]], len(sel), legal)
        T.atomic_savez(os.path.join(OUT, f"confirm_b{b}_idx.npz"), idx=idx)
    open(os.path.join(OUT, "confirm_done.flag"), "w").close()


def _inc(a): return np.all(a[:, 1:] > a[:, :-1], 1)


def judge():
    res = {"screen": {}, "confirm": {}, "A6": [], "D6": [], "Dback_growth": [], "V_growth": []}
    fl = flags()
    for b in range(1, BMAX + 1):
        row = {}
        for j in JS:
            with np.load(os.path.join(OUT, f"screen_b{b}_j{j}.npz")) as z: o, db = z["out"], z["db"]
            rd = o[:, T.F_TAU1] >= 0
            row[str(j)] = {"configs": int(len(o)), "no_read": int((~rd).sum()),
                           "status": {"confirmed": int((o[:, 0] == 2).sum()), "edge_unconfirmed": int((o[:, 0] == -1).sum()),
                                      "tmax": int((o[:, 0] == 0).sum())},
                           "G_post_max": int(o[rd, T.F_GPOST].max()) if rd.any() else -1, "G_max_max": int(o[:, T.F_GMAX].max()),
                           "D_back_max": int(db.max()), "V_max": int(o[:, T.F_V].max())}
            for i in np.nonzero((o[:, 0] == 0) & (o[:, T.F_ONGO] >= 100_000))[0]:
                res["D6"].append({"b": b, "j": j, "combo": list(combos(b)[i])})
        idx, ng, nd, nb = fl[b]
        row["flags"] = {"total": int(len(idx)), "by_G_post": ng, "by_D_back": nd, "both": nb}
        with np.load(os.path.join(OUT, f"screen_b{b}_j64.npz")) as z: o1 = z["out"]
        with np.load(os.path.join(OUT, f"screen_b{b}_j128.npz")) as z: o2 = z["out"]
        dv = o2[:, T.F_V] - o1[:, T.F_V]
        row["V_128_minus_64"] = {"max": int(dv.max()), "min": int(dv.min()), "nonzero": int((dv != 0).sum())}
        res["screen"][str(b)] = row
        if len(idx) == 0: continue
        O = {}; DB = {}
        for j in JC:
            with np.load(os.path.join(OUT, f"confirm_b{b}_j{j}.npz")) as z: O[j], DB[j] = z["out"], z["db"]
        G = np.stack([O[j][:, T.F_GPOST] for j in JC], 1); D = np.stack([DB[j] for j in JC], 1)
        V = np.stack([O[j][:, T.F_V] for j in JC], 1); E = np.stack([O[j][:, 0] == -1 for j in JC], 1)
        a6 = _inc(G) & (G[:, 3] - G[:, 0] >= 200) & ~E.any(1)
        dg = _inc(D) & (D[:, 3] - D[:, 0] >= 400)
        vg = _inc(V) & (V[:, 3] - V[:, 0] >= 1000)
        C = combos(b)
        def rows(m):
            return [{"b": b, "combo": list(C[idx[q]]), "cells_uv": [win_cell(n) for n in C[idx[q]]], "G_post": G[q].tolist(),
                     "D_back": D[q].tolist(), "V": V[q].tolist(), "Σ": [int(O[j][q, T.F_SIGMA]) for j in JC],
                     "status": [int(O[j][q, 0]) for j in JC]} for q in np.nonzero(m)[0]]
        res["A6"] += rows(a6); res["Dback_growth"] += rows(dg); res["V_growth"] += rows(vg)
        res["confirm"][str(b)] = {"configs": int(len(idx)), "edge_excluded": int(E.any(1).sum()), "A6": int(a6.sum()),
                                  "Dback_growth": int(dg.sum()), "V_growth": int(vg.sum()),
                                  "G_post_max": int(G.max()), "D_back_max": int(D.max())}
        for j in JC:
            for q in np.nonzero((O[j][:, 0] == 0) & (O[j][:, T.F_ONGO] >= 100_000))[0]:
                res["D6"].append({"b": b, "j": j, "combo": list(C[idx[q]])})
    res["verdict"] = "A6" if res["A6"] else ("D6" if res["D6"] else "C6")
    json.dump(res, open(os.path.join(OUT, "judge.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=int)
    print(json.dumps({k: res[k] for k in ("verdict", "screen", "confirm")}, ensure_ascii=False, indent=1, default=int))
    print("A6", len(res["A6"]), "D6", len(res["D6"]), "D_back の伸び", len(res["Dback_growth"]), "V の伸び", len(res["V_growth"]))
    for r in res["Dback_growth"][:10]: print(" D_back", r)
    for r in res["V_growth"][:10]: print(" V", r)


def check():
    legal = tables()[0]; ok = True; res = {}
    # 1. 素朴な Python との突き合わせ（b = 1..3 から 20 配置、j = 64。D_back を含む全項目）
    rng = np.random.default_rng(20261590); cl = []; tags = []
    for b, nb in ((1, 4), (2, 8), (3, 8)):
        C = list(itertools.combinations(range(144), b))
        for i in rng.choice(len(C), nb, replace=False): cl.append(cells_of(C[i], 64)); tags.append((b, int(i)))
    out, db = evalR(cl, legal); bad = 0
    for c, o, d, tg in zip(cl, out, db, tags):
        nv = T.naive2(c, legal, int(o[T.F_TEND]) + 10)
        nd = naive_dback(c, int(o[T.F_TAU1]), int(o[T.F_TEND]))
        if not (np.array_equal(nv, o) and nd == int(d)): bad += 1; log(f"不一致 {tg}: D_back {int(d)} vs {nd}")
    res["naive"] = {"configs": 20, "mismatch": bad, "status": out[:, 0].tolist(), "D_back": db.tolist(),
                    "G_post": out[:, T.F_GPOST].tolist()}
    log(f"素朴な Python との突き合わせ：20 配置、不一致 {bad}、状態 {out[:, 0].tolist()}、D_back {db.tolist()}")
    ok &= bad == 0
    # 2. 路線5'の HW の種 0（黒1個）の 18 配置と一致（PREREG_T2search2 の出力の先頭 26 欄）
    bad2 = 0
    for j in JS:
        with np.load(os.path.join(ROOT, "paper4", "out_t2search2", f"HW_{j}.npz")) as z: old = z["out"]
        P = T.hw_params(); ii = [i for i, p in enumerate(P) if p[0] == 0]
        cl2 = [T.hw_cells(j, *P[i]) for i in ii]
        for c in cl2:
            u, v = int(c[0, 0] - T.anchor(j)[0]), int(c[0, 1] - T.anchor(j)[1]); assert -6 <= u <= 5 and -6 <= v <= 5
        o2, _ = evalR(cl2, legal)
        bad2 += int((~np.all(o2[:, :26] == old[ii, :26], 1)).sum())
    res["hw_seed0"] = {"configs": 36, "mismatch": bad2}
    log(f"路線5'の HW の種 0（j = 64, 128、36 配置）との照合：不一致 {bad2}")
    ok &= bad2 == 0
    # 3. 全部白のハイウェイの上の D_back の目安（黒を道の先に1個置いた配置で、τ₁ 前後の揺れ）—記録のみ
    json.dump(res, open(os.path.join(OUT, "check.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=int)
    log(f"確認の結果：{'すべて合格' if ok else '不合格あり'}")
    return ok


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "check": sys.exit(0 if check() else 1)
    elif c == "screen": screen()
    elif c == "confirm": confirm()
    elif c == "judge": judge()
