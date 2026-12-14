"""paper4 糸1・糸2（PREREG_island.md）：ハイウェイ持続の補題の照合と、出来事への切り分け。
軌道の終わり（端の手）は t2search.sim2 の値を使い、同じ軌道を走らせ直して数える。リポジトリの根から実行する。
  python paper4/island_track.py check   -> §4 の確認（素朴な Python と 20 配置）
  python paper4/island_track.py run     -> §2 の標本
  python paper4/island_track.py byB     -> Q0 の全数（out_rerun_stop）から B ごとの V・Σ・空白の最大（q0_byB.npz、samples() の S1 が使う）
  python paper4/island_track.py report  -> §3 の記録（集計、事後の不等式の検査、V_e = 0 の出来事、古い帯と重なった配置）
"""
import sys, os, json, time, itertools
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("IS_OUT", os.path.join(ROOT, "paper4", "out_island"))
os.environ.setdefault("T2_OUT", OUT); os.environ["T2_STOP"] = "edge"
sys.path.insert(0, os.path.join(ROOT, "paper4"))
import t2search as T  # noqa: E402
import t1search as T1  # noqa: E402
import t2reflect as R  # noqa: E402
import island_lemma as IL  # noqa: E402
from fate_confirm import tables  # noqa: E402

M0 = 116; P = 104; NE = 64
# 出力の欄
O_NE, O_NINIT, O_NDEB, O_V, O_G, O_MAXVE, O_MAXGE, O_EA, O_EB, O_EC, O_OPEN, O_VSTART = range(12)
NOUT = 12
# 出来事の欄：始まり、終わり（終わらなければ −1）、型（0 出発、1 初期の黒、2 残骸）、V、空白、きっかけの x、y、前回の訪問からの間隔
NEF = 8
os.makedirs(OUT, exist_ok=True)


def word():
    turns, pos, gaps, col = IL.blank(30000 + P)
    return np.array(turns[30000:30000 + P], np.int64)


@njit(cache=True)
def track(g, lv, cx, cy, lo, hi, legal, w, tend, out, ep):
    o = T.G2 // 2
    for q in range(lo, hi):
        g[o + cy[q], o + cx[q]] = 1
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; cur = 0
    lens = np.zeros(P, np.int64); nl = np.zeros(P, np.int64)
    minx = 0; maxx = 0; miny = 0; maxy = 0
    ne = 0; cure = 0; in_ep = True
    ep[0, 0] = 0; ep[0, 1] = -1; ep[0, 2] = 0; ep[0, 3] = 0; ep[0, 4] = 0; ep[0, 5] = 0; ep[0, 6] = 0; ep[0, 7] = -1
    ne = 1
    Vc = 0; Gc = 0; ea = 0; eb = 0; ec = 0; ninit = 0; ndeb = 0
    Ve = 0; Ge = 0; maxVe = 0; maxGe = 0; vstart = -1
    for t in range(tend + 1):
        # 位相の一致（手 t の前）
        Lm = 0; ph = 0
        for p in range(P):
            if lens[p] > Lm: Lm = lens[p]; ph = p
        matched = Lm >= M0
        c = g[o + y, o + x]
        lvt = lv[o + y, o + x]
        inwin = lvt >= 0 and t - lvt <= M0
        tau = 1 if c == 0 else 0
        dev = matched and tau != w[ph]
        expct = matched and c == 1 and not inwin
        if dev and not expct: ea += 1
        if expct and not dev: eb += 1
        if dev:
            # 前の出来事を閉じていなければ閉じない（一致していた＝出来事の外）。新しい出来事を始める
            if in_ep:
                ec += 1
            if ne < NE:
                ep[ne, 0] = t; ep[ne, 1] = -1; ep[ne, 2] = 1 if lvt < 0 else 2; ep[ne, 3] = 0; ep[ne, 4] = 0
                ep[ne, 5] = x; ep[ne, 6] = y; ep[ne, 7] = -1 if lvt < 0 else t - lvt
            if lvt < 0: ninit += 1
            else: ndeb += 1
            cure = ne; ne += 1; in_ep = True; Ve = 0; Ge = 0
        inside = in_ep
        # sim2 と同じ数え方：新しいマス、空白のマス、違法窓
        if lv[o + y, o + x] < 0:
            if cur < 22:
                if inside:
                    Gc += 1; Ge += 1
                    if cure < NE: ep[cure, 4] += 1
                else:
                    ec += 1
        lv[o + y, o + x] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
            else:
                lastv = t; cur = 0
                if inside:
                    Vc += 1; Ve += 1
                    if cure < NE: ep[cure, 3] += 1
                else:
                    ec += 1
        # 位相の長さを更新
        for p in range(P):
            q = p + 1 if p + 1 < P else 0
            if w[p] == tau:
                v_ = lens[p] + 1
                nl[q] = v_ if v_ < 1_000_000 else 1_000_000
            else:
                nl[q] = 0
        for p in range(P): lens[p] = nl[p]
        Lm2 = 0
        for p in range(P):
            if lens[p] > Lm2: Lm2 = lens[p]
        if in_ep and Lm2 >= M0:
            in_ep = False
            if cure < NE: ep[cure, 1] = t
            if Ve > maxVe: maxVe = Ve
            if Ge > maxGe: maxGe = Ge
            if cure == 0: vstart = Ve
        if d == 0: y -= 1
        elif d == 1: x += 1
        elif d == 2: y += 1
        else: x -= 1
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
    if in_ep:
        if Ve > maxVe: maxVe = Ve
        if Ge > maxGe: maxGe = Ge
        if cure == 0: vstart = Ve
    out[O_NE] = ne; out[O_NINIT] = ninit; out[O_NDEB] = ndeb; out[O_V] = Vc; out[O_G] = Gc
    out[O_MAXVE] = maxVe; out[O_MAXGE] = maxGe; out[O_EA] = ea; out[O_EB] = eb; out[O_EC] = ec
    out[O_OPEN] = 1 if in_ep else 0; out[O_VSTART] = vstart
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; lv[o + yy, o + xx] = -1
    for q in range(lo, hi):
        g[o + cy[q], o + cx[q]] = 0; lv[o + cy[q], o + cx[q]] = -1


@njit(parallel=True, cache=True)
def batch(cx, cy, off, legal, w, tend, out, ep):
    N = off.size - 1
    for th in prange(T.NTH):
        g = np.zeros((T.G2, T.G2), np.uint8); lv = np.full((T.G2, T.G2), -1, np.int32)
        for i in range(th, N, T.NTH):
            track(g, lv, cx, cy, off[i], off[i + 1], legal, w, tend[i], out[i], ep[i])


def evalI(cells_list, legal, w):
    o2 = T.eval2(cells_list, legal, T.TMAX)
    cl = [T.uniq(c) for c in cells_list]
    off = np.zeros(len(cl) + 1, np.int64); off[1:] = np.cumsum([len(c) for c in cl])
    cat = np.concatenate(cl) if off[-1] else np.zeros((0, 2), np.int64)
    out = np.zeros((len(cl), NOUT), np.int64); ep = np.zeros((len(cl), NE, NEF), np.int64)
    batch(np.ascontiguousarray(cat[:, 0]), np.ascontiguousarray(cat[:, 1]), off, legal, w,
          np.ascontiguousarray(o2[:, T.F_TEND]), out, ep)
    return o2, out, ep


def naive(cells, legal, w, tend):
    col = {(int(a), int(b)): 1 for a, b in cells}; lv = {}
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; lens = [0] * P
    eps = [[0, -1, 0, 0, 0, 0, 0, -1]]; in_ep = True; cure = 0
    Vc = Gc = ea = eb = ec = ninit = ndeb = 0
    for t in range(tend + 1):
        Lm = max(lens); ph = lens.index(Lm) if Lm > 0 else 0
        matched = Lm >= M0
        c = col.get((x, y), 0); lvt = lv.get((x, y), -1)
        inwin = lvt >= 0 and t - lvt <= M0; tau = 1 if c == 0 else 0
        dev = matched and tau != w[ph]; expct = matched and c == 1 and not inwin
        ea += dev and not expct; eb += expct and not dev
        if dev:
            if in_ep: ec += 1
            eps.append([t, -1, 1 if lvt < 0 else 2, 0, 0, x, y, -1 if lvt < 0 else t - lvt])
            if lvt < 0: ninit += 1
            else: ndeb += 1
            cure = len(eps) - 1; in_ep = True
        inside = in_ep
        if lvt < 0 and cur < 22:
            if inside: Gc += 1; eps[cure][4] += 1
            else: ec += 1
        lv[(x, y)] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]: cur = t - lastv
            else:
                lastv = t; cur = 0
                if inside: Vc += 1; eps[cure][3] += 1
                else: ec += 1
        lens = [0] * P if False else [(lens[(q - 1) % P] + 1) if w[(q - 1) % P] == tau else 0 for q in range(P)]
        if in_ep and max(lens) >= M0:
            in_ep = False; eps[cure][1] = t
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
    ve = [e[3] for e in eps]; ge = [e[4] for e in eps]
    out = [len(eps), ninit, ndeb, Vc, Gc, max(ve), max(ge), ea, eb, ec, 1 if in_ep else 0, ve[0]]
    return np.array(out, np.int64), eps


def byB():
    """Q0 の全数（2^25、out_rerun_stop/q0_*.npz）から、B ごとの V・Σ・G_max の最大と、V が最大の配置の番号。"""
    f = os.path.join(ROOT, "paper4", "out_rerun_stop", "q0_byB.npz")
    if os.path.exists(f): return f
    CH = 1 << 18; Vmax = np.full(26, -1); Smax = np.full(26, -1); Gmax = np.full(26, -1); arg = np.zeros(26, np.int64); cnt = np.zeros(26, np.int64)
    for u in range(128):
        with np.load(os.path.join(ROOT, "paper4", "out_rerun_stop", f"q0_{u}.npz")) as z: o = z["out"]
        c = np.arange(u * CH, (u + 1) * CH, dtype=np.int64); Bc = np.zeros(CH, np.int64)
        for b in range(25): Bc += (c >> b) & 1
        for b in range(26):
            m = Bc == b
            if not m.any(): continue
            cnt[b] += m.sum(); v = o[m, T.F_V]; i = int(np.argmax(v))
            if v[i] > Vmax[b]: Vmax[b] = v[i]; arg[b] = c[m][i]
            Smax[b] = max(Smax[b], int(o[m, T.F_SIGMA].max())); Gmax[b] = max(Gmax[b], int(o[m, T.F_GMAX].max()))
    T.atomic_savez(f, Vmax=Vmax, Smax=Smax, Gmax=Gmax, arg=arg, cnt=cnt)
    return f


def samples():
    S = []
    # S1：Q0
    z = np.load(byB()); arg = z["arg"]
    rng = np.random.default_rng(20261610)
    import math
    for b in range(26):
        S.append(("S1", f"B{b}_maxV", int(arg[b]), None))
        n = math.comb(25, b)
        if n <= 31:
            codes = [sum(1 << i for i in cmb) for cmb in itertools.combinations(range(25), b)]
            codes = sorted(set(codes) - {int(arg[b])})
        else:
            codes = set()
            while len(codes) < 30:
                cmb = rng.choice(25, b, replace=False); c = int(sum(1 << int(i) for i in cmb))
                if c != int(arg[b]): codes.add(c)
            codes = sorted(codes)
        for c in codes: S.append(("S1", f"B{b}", c, None))
    # S2：路線6
    rng7 = np.random.default_rng(7); JC = [32, 64, 128, 256]; picks = [(1, (35,))]
    for b in (2, 3):
        idx = np.load(os.path.join(ROOT, "paper4", "out_t2reflect", f"confirm_b{b}_idx.npz"))["idx"]
        D = np.stack([np.load(os.path.join(ROOT, "paper4", "out_t2reflect", f"confirm_b{b}_j{j}.npz"))["db"] for j in JC], 1)
        dg = np.nonzero(np.all(D[:, 1:] > D[:, :-1], 1) & (D[:, 3] - D[:, 0] >= 400))[0]
        C = list(itertools.combinations(range(144), b))
        for q in rng7.choice(dg, 40, replace=False): picks.append((b, C[idx[q]]))
    for b, cmb in picks:
        for j in (128, 256): S.append(("S2", f"b{b}_j{j}", cmb, j))
    # S3：F1〜F8
    rng3 = np.random.default_rng(20261611)
    for fam in ("F1", "F2", "F3", "F4a", "F4b", "F5", "F6", "F7", "F8"):
        n = len(T1.fam_list(fam, 16)); ii = sorted(rng3.choice(n, min(20, n), replace=False).tolist())
        for m in (16, 64):
            L = T1.fam_list(fam, m)
            for i in ii: S.append(("S3", f"{fam}_m{m}", i, m))
    # S4：KX
    for n in (20, 40, 80, 160): S.append(("S4", f"KX_n{n}", n, None))
    # S5：路線5'の HW で V が j で変わった配置
    H = np.stack([np.load(os.path.join(ROOT, "paper4", "out_t2search2", f"HW_{j}.npz"))["out"] for j in T.HW_J], 1)
    Pp = T.hw_params()
    for i in range(len(Pp)):
        V = H[i, :, T.F_V]
        if H[i, 0, T.F_TAU1] >= 0 and not np.all(V == V[0]):
            for j in (32, 256): S.append(("S5", f"HW_j{j}", i, j))
    return S


def cells_of(s):
    kind, tag, key, par = s
    if kind == "S1":
        from fragsearch import board_cells, q0_board
        return board_cells(q0_board(key))
    if kind == "S2": return R.cells_of(key, par)
    if kind == "S3": return T1.fam_list(tag.split("_")[0], par)[key][0]
    if kind == "S4": return T.kx_cells(key)
    if kind == "S5": return T.hw_cells(par, *T.hw_params()[key])


def check():
    legal = tables()[0]; w = word(); S = samples()
    rng = np.random.default_rng(20261612)
    pick = [S[i] for i in rng.choice(len(S), 18, replace=False)] + [s for s in S if s[0] == "S4"][:1] + [S[0]]
    cl = [cells_of(s) for s in pick]
    o2, out, ep = evalI(cl, legal, w); bad = 0
    for s, c, oo, o, e in zip(pick, cl, o2, out, ep):
        nv, neps = naive(c, legal, w, int(oo[T.F_TEND]))
        k = min(len(neps), NE)
        same = np.array_equal(nv, o) and np.array_equal(np.array(neps[:k], np.int64), e[:k])
        sums = int(o[O_V]) == int(oo[T.F_V]) and int(o[O_G]) == int(oo[T.F_SIGMA])
        if not (same and sums):
            bad += 1; T.log("check.log", f"不一致 {s[:2]}: {o.tolist()} vs {nv.tolist()} sums {sums}")
    T.log("check.log", f"素朴な Python との突き合わせ：{len(pick)} 配置、不一致 {bad}；出来事の数 {out[:, O_NE].tolist()}；例外 a/b/c の合計 {int(out[:, O_EA:O_EC + 1].sum())}")
    return bad == 0


def run():
    legal = tables()[0]; w = word(); S = samples()
    t0 = time.time(); cl = [cells_of(s) for s in S]
    o2, out, ep = evalI(cl, legal, w)
    T.atomic_savez(os.path.join(OUT, "island.npz"), o2=o2, out=out, ep=ep,
                   kind=np.array([s[0] for s in S]), tag=np.array([s[1] for s in S]),
                   key=np.array([str(s[2]) for s in S]), par=np.array([-1 if s[3] is None else s[3] for s in S]),
                   B=np.array([T.BW(c)[0] for c in cl]))
    exc = int(out[:, O_EA:O_EC + 1].sum())
    sumok = bool(np.all(out[:, O_V] == o2[:, T.F_V]) and np.all(out[:, O_G] == o2[:, T.F_SIGMA]))
    T.log("run.log", f"{len(S)} 本 {time.time() - t0:.0f}s 例外 a/b/c の合計 {exc} V と空白の合計の一致 {sumok}")


def _trace(cells, tend, legal):
    col = {(int(a), int(b)): 1 for a, b in cells}; init = set(col); vis = set()
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; tau1 = -1; rows = []
    for t in range(tend + 1):
        c = col.get((x, y), 0); new = (x, y) not in vis
        if new: vis.add((x, y))
        if (x, y) in init and tau1 < 0: tau1 = t
        rows.append((x, y, cur))
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]: cur = t - lastv
            else: lastv = t; cur = 0
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
    return tau1, rows


def band_touch(cells, tend, legal):
    """RESULT_T2reflect.md §5 の型分け：ぶつかった後の、届いた s·p の最小までの区間で一番長い合法の区間の横の座標 x + y の範囲と、
    来たときの帯（−28〜−18）と重なるか。"""
    tau1, rows = _trace(cells, tend, legal)
    sp = np.array([-r[0] + r[1] for r in rows]); tmin = tau1 + int(np.argmin(sp[tau1:]))
    best = (0, 0, 0); s0 = None
    for t in range(tau1, tmin + 2):
        ok = t <= tmin and rows[t][2] >= 22
        if ok and s0 is None: s0 = t
        if not ok and s0 is not None:
            if t - s0 > best[0]: best = (t - s0, s0, t)
            s0 = None
    L, a, b = best
    lat = [r[0] + r[1] for r in rows[a:b]]
    return int(min(lat)), int(max(lat)), not (min(lat) > -18 or max(lat) < -28), int(sp[tmin])


def report():
    legal = tables()[0]
    z = np.load(os.path.join(OUT, "island.npz")); out = z["out"]; ep = z["ep"]; o2 = z["o2"]
    kind = z["kind"]; tag = z["tag"]; key = z["key"]; par = z["par"]; Bv = z["B"]
    res = {"runs": int(len(out)), "lemma_exceptions": int(out[:, O_EA:O_EC + 1].sum()),
           "sums_equal_sim2": bool(np.all(out[:, O_V] == o2[:, T.F_V]) and np.all(out[:, O_G] == o2[:, T.F_SIGMA]))}
    # 事後の不等式（命題3・4）と、V_e = 0 の出来事
    gin = bool(np.all(o2[:, T.F_GMAX] <= out[:, O_MAXGE])); viol = 0; worst = 0.0; v0 = 0; v0_types = {}
    for i in range(len(out)):
        for k in range(min(int(out[i, O_NE]), NE)):
            Ve, Ge = int(ep[i, k, 3]), int(ep[i, k, 4]); bound = 22 * Ve + (31 if k == 0 else 0)
            viol += Ge > bound; worst = max(worst, Ge / max(bound, 1))
            if Ve == 0:
                v0 += 1; tp = int(ep[i, k, 2]); v0_types[tp] = v0_types.get(tp, 0) + 1
    res["post_hoc"] = {"Gmax_le_episode_gap": gin, "g_e_gt_22Ve": int(viol), "max_ratio": round(worst, 4),
                       "episodes_with_Ve_0": v0, "Ve0_by_type": v0_types}
    # B ごと（Q0 の全数）と、出来事の切り分け（S1 の標本）
    zb = np.load(byB()); tab = []
    for b in range(26):
        m = (kind == "S1") & (Bv == b)
        tab.append({"B": b, "Q0_all_Vmax": int(zb["Vmax"][b]), "Q0_all_Smax": int(zb["Smax"][b]), "Q0_all_Gmax": int(zb["Gmax"][b]),
                    "sample": int(m.sum()), "NE_max": int(out[m, O_NE].max()), "ndeb_max": int(out[m, O_NDEB].max()),
                    "maxVe": int(out[m, O_MAXVE].max())})
    res["byB"] = tab
    # 路線6の標本で、古い帯と重なった配置
    touch = []
    for i in np.nonzero((kind == "S2") & (par == 128))[0]:
        b = int(tag[i][1]); cmb = tuple(int(v) for v in key[i].strip("()").split(",") if v.strip())
        lo, hi, tch, spmin = band_touch(R.cells_of(cmb, 128), int(o2[i, T.F_TEND]), legal)
        if tch: touch.append({"b": b, "combo": list(cmb), "lateral": [lo, hi], "min_sp": spmin})
    res["S2_band_touch"] = touch
    json.dump(res, open(os.path.join(OUT, "report.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "check": sys.exit(0 if check() else 1)
    elif c == "run": run()
    elif c == "byB": print(byB())
    elif c == "report": report()
