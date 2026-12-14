"""paper4（PREREG_T2search.md）：T2（空白 ≤ F(B)）のストレステスト（路線5）。
B を固定して直径 W を伸ばす族（KX・HW・SC）で、空白が伸びるかを見る。
規則・窓・ラン・空白の数え方は t1search.py の sim と同じ。盤面だけ 4096 に広げる。リポジトリの根から実行する。
  python paper4/t2search.py check     -> §4 のコードの確認（写像・錨・素朴な Python・t1search との照合）
  python paper4/t2search.py run [族 [段]] -> §2 の族を計算（塊ごとに原子的に保存し、再開できる）
  環境変数 T2_STOP=cap で 28afa71 の止める規則（出力 out_t2search）、既定は PREREG_T2search2.md の規則（出力 out_t2search2）
  python paper4/t2search.py judge     -> §3 の判定
"""
import sys, os, time, json
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fate_confirm import tables  # noqa: E402
from avoid_bigA import LCAP, TMAX, NTH  # noqa: E402
import fragsearch as FS  # noqa: E402

G2 = int(os.environ.get("T2_G2", "4096"))   # 盤面（t1search の 2048 から広げる。PREREG_T2search.md §1）。8192 は PREREG_rerun_stop.md §7 の F4b m = 256 だけ（numba のキャッシュを別の置き場にすること）
EDGE = G2 // 2 - 200            # 1848
L22 = 22; NO = 31; NTOP = 8
STOP = os.environ.get("T2_STOP", "edge")           # "cap"：28afa71（合法のラン 2,000 で止める）、"edge"：PREREG_T2search2.md
CAP = STOP == "cap"
MARGIN = 64                                         # PREREG_T2search2.md §1 (c) の M
CHUNK = int(os.environ.get("T2_CHUNK", "100"))     # 塊の大きさ（§4 のフェイルセーフ）
KILLAFTER = int(os.environ.get("T2_KILLAFTER", "0"))  # 強制終了→再開の試験用（0 で無効）
KILL = [0]
OUT = os.environ.get("T2_OUT", os.path.join(ROOT, "paper4", "out_t2search" if CAP else "out_t2search2"))
os.makedirs(OUT, exist_ok=True)
# out の欄
F_STATUS, F_A, F_NA, F_V, F_GMAX, F_GMAX_T, F_GMAX_A, F_TAU1, F_GPOST, F_SIGMA, F_ONGO, F_TEND, F_K, F_TCAP, F_TOP, F_LASTV = \
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 22
F_CUR, F_UNREAD, F_FRONT = 23, 24, 25    # 端での合法のランの長さ、読まれていない初期の黒の数、その s·(q − p) の最大
F_R5, F_R5G, F_R5K, F_G25, F_DEB = 26, 27, 28, 29, 30   # PREREG_rerun_stop.md：r₅ の最大とその空白・K、g25、残骸の前端
NEGB = -1_000_000_000


@njit(cache=True)
def _gap(gl, gt, ga, tend_gap, tau1, out, kend):
    """長さ gl・始まりの時刻 gt・始まりの A の空白を、終わりの時刻 tend_gap（そのときの K = kend）で記録に足す。"""
    out[F_SIGMA] += gl
    r5 = gl - 5 * kend
    if r5 > out[F_R5]:
        out[F_R5] = r5; out[F_R5G] = gl; out[F_R5K] = kend
    if kend <= 25 and gl > out[F_G25]:
        out[F_G25] = gl
    if gl > out[F_GMAX]:
        out[F_GMAX] = gl; out[F_GMAX_T] = gt; out[F_GMAX_A] = ga
    if tau1 >= 0 and tend_gap > tau1 and gl > out[F_GPOST]:
        out[F_GPOST] = gl
    # 上位8本（大きい順）
    if gl > out[F_TOP + NTOP - 1]:
        i = NTOP - 1
        while i > 0 and out[F_TOP + i - 1] < gl:
            out[F_TOP + i] = out[F_TOP + i - 1]; i -= 1
        out[F_TOP + i] = gl


@njit(cache=True)
def sim2(g, v, legal, tmax, out, cx, cy, lo, hi, cap):
    """t1search.sim と同じ手の進め方・窓・ラン・空白の数え方。記録する量だけが違う（PREREG_T2search.md §1）。
    out：0 状態（1 捕獲、0 tmax、−1 端）、1 A、2 到来の数、3 V（t ≥ 9 の違法窓の数）、4 G_max、5 その始まりの時刻、
    6 その始まりの A、7 τ₁（初期の黒を初めて読んだ時刻、無ければ −1）、8 G_post（無ければ −1）、9 Σ、
    10 終わらない空白（捕獲なら −1）、11 終了の時刻、12 K の最終値、13 捕獲の時刻、14〜21 上位8本、22 最後の違法窓の時刻、
    23 端での合法のランの長さ、24 端で読まれていない初期の黒の数、25 その s·(q − p) の最大（無ければ NEGB）。
    cap = True：28afa71 の規則（合法のラン 2,000 で捕獲として止める。状態 1）。
    cap = False：PREREG_T2search2.md の規則（端か tmax まで走る。端では (a)〜(c) で 2 = 捕獲（確定）、−1 = 端（未確定））。"""
    o = G2 // 2
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    for f in range(NO): out[f] = 0
    for f in range(NTOP): out[F_TOP + f] = -1
    out[F_GPOST] = -1; out[F_TAU1] = -1; out[F_TCAP] = -1; out[F_LASTV] = -1; out[F_GMAX] = -1; out[F_FRONT] = NEGB
    out[F_R5] = NEGB; out[F_R5G] = -1; out[F_R5K] = -1; out[F_G25] = -1; out[F_DEB] = NEGB
    mxp = 0; mnp = 0; mxm = 0; mnm = 0       # 訪れたマスの x + y と x − y の最大・最小（残骸の前端）
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; A = 0; cur = 0
    minx = 0; maxx = 0; miny = 0; maxy = 0
    hx = np.zeros(128, np.int64); hy = np.zeros(128, np.int64)     # p(t) の直近 128 手（p(t) は手 t の後の位置）
    av = 0; gt = 0; ga = 0; status = 0; na = 0; KK = 0; V = 0; tau1 = -1; tend = tmax
    for t in range(tmax):
        c = g[o + y, o + x]
        if v[o + y, o + x] == 0:
            v[o + y, o + x] = 1; A += 1
            if x + y > mxp: mxp = x + y
            if x + y < mnp: mnp = x + y
            if x - y > mxm: mxm = x - y
            if x - y < mnm: mnm = x - y
            if c == 1:
                KK += 1                                  # 未訪問のマスの黒は初期の黒
                if tau1 < 0: tau1 = t
            if cur < L22:
                av += 1
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    _gap(av, gt, ga, t, tau1, out, KK)
                    na += 1; av = 0; gt = t + 1; ga = A
                if cur >= LCAP:
                    if out[F_TCAP] < 0: out[F_TCAP] = t
                    if cap:
                        status = 1; tend = t; break
            else:
                lastv = t; cur = 0; V += 1; out[F_LASTV] = t
        x += DX[d]; y += DY[d]
        hx[t & 127] = x; hy[t & 127] = y
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) > EDGE or abs(y) > EDGE:
            status = -1; tend = t
            if not cap:
                # (a) ラン ≥ 2000、(b) Δ = p(t) − p(t − 104) = (2s_x, 2s_y)、(c) 読まれていない初期の黒がすべて s·(q − p) ≤ −M
                out[F_CUR] = cur
                okb = False; sx = 0; sy = 0
                if t >= 104:
                    ddx = x - hx[(t - 104) & 127]; ddy = y - hy[(t - 104) & 127]
                    if (ddx == 2 or ddx == -2) and (ddy == 2 or ddy == -2):
                        okb = True; sx = ddx // 2; sy = ddy // 2
                nun = 0; front = NEGB
                for q in range(lo, hi):
                    if v[o + cy[q], o + cx[q]] == 0:
                        nun += 1
                        dq = sx * (cx[q] - x) + sy * (cy[q] - y)
                        if dq > front: front = dq
                out[F_UNREAD] = nun; out[F_FRONT] = front if okb else NEGB
                if okb:
                    if sx == 1 and sy == 1: dm = mxp
                    elif sx == 1 and sy == -1: dm = mxm
                    elif sx == -1 and sy == 1: dm = -mnm
                    else: dm = -mnp
                    out[F_DEB] = dm - (sx * x + sy * y)
                if cur >= LCAP and okb and (nun == 0 or front <= -MARGIN):
                    status = 2
            break
    if status == 1 or status == 2:
        out[F_ONGO] = -1
    else:
        out[F_ONGO] = av
        _gap(av, gt, ga, tend, tau1, out, KK)           # 終わらない空白も T2 の空白に含める（§1）
    out[F_CUR] = cur
    out[F_STATUS] = status; out[F_A] = A; out[F_NA] = na; out[F_V] = V; out[F_TAU1] = tau1
    out[F_TEND] = tend; out[F_K] = KK
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; v[o + yy, o + xx] = 0


@njit(cache=True)
def run_cells2(cx, cy, lo, hi, legal, tmax, g, v, out, cap):
    o = G2 // 2
    for q in range(lo, hi):
        g[o + cy[q], o + cx[q]] = 1
    sim2(g, v, legal, tmax, out, cx, cy, lo, hi, cap)
    for q in range(lo, hi):
        g[o + cy[q], o + cx[q]] = 0


@njit(parallel=True, cache=True)
def batch2(cx, cy, off, legal, tmax, out, cap):
    N = off.size - 1
    for th in prange(NTH):
        g = np.zeros((G2, G2), np.uint8); v = np.zeros((G2, G2), np.uint8)
        for i in range(th, N, NTH):
            run_cells2(cx, cy, off[i], off[i + 1], legal, tmax, g, v, out[i], cap)


@njit(parallel=True, cache=True)
def batch_q0(codes, legal, tmax, out, cap):
    """Q0：番号 c の 5×5 の盤（ビット i·5 + j が (x, y) = (j − 2, i − 2)。t1search の q0 と同じ置き方）。"""
    N = codes.size
    for th in prange(NTH):
        g = np.zeros((G2, G2), np.uint8); v = np.zeros((G2, G2), np.uint8)
        cx = np.zeros(25, np.int64); cy = np.zeros(25, np.int64)
        for i in range(th, N, NTH):
            n = 0
            for b in range(25):
                if (codes[i] >> b) & 1:
                    cx[n] = b % 5 - 2; cy[n] = b // 5 - 2; n += 1
            run_cells2(cx, cy, 0, n, legal, tmax, g, v, out[i], cap)


def uniq(cells):
    c = np.asarray(cells, np.int64).reshape(-1, 2)
    return np.unique(c, axis=0) if len(c) else c


def eval2(cells_list, legal, tmax=TMAX, cap=None):
    cap = CAP if cap is None else cap
    cl = [uniq(c) for c in cells_list]
    for c in cl:
        assert len(c) == 0 or np.abs(c).max() < EDGE, "黒が端の外にある"
    off = np.zeros(len(cl) + 1, np.int64); off[1:] = np.cumsum([len(c) for c in cl])
    cat = np.concatenate([c for c in cl]) if off[-1] else np.zeros((0, 2), np.int64)
    out = np.zeros((len(cl), NO), np.int64)
    batch2(np.ascontiguousarray(cat[:, 0]), np.ascontiguousarray(cat[:, 1]), off, legal, tmax, out, cap)
    return out


def BW(cells):
    c = uniq(cells)
    pts = np.vstack([c, np.zeros((1, 2), np.int64)])
    return len(c), int(max(pts[:, 0].max() - pts[:, 0].min(), pts[:, 1].max() - pts[:, 1].min()))


def atomic_savez(path, **kw):
    tmp = path + ".tmp.npz"; np.savez_compressed(tmp, **kw); os.replace(tmp, path)


def log(name, s):
    with open(os.path.join(OUT, name), "a", encoding="utf-8") as f: f.write(s + "\n")
    print(s, flush=True)


# ---------------------------------------------------------------- 族（PREREG_T2search.md §2）
GKE = [(0, -1), (1, 1), (1, 3), (2, 2)]           # Ke の4マスのポート（Ke の座標、y が上向き）


def M(p):                                          # Ke の座標 → こちらの座標（§2.1）
    return (-p[1], -p[0])


def _rho(p):                                       # Ke の時計回りの 1/4 回転
    return (p[1], -p[0])


def g_pose(p, h):                                  # G[p, h] = p + ρ^(h−1) G（N=0, E=1, S=2, W=3）
    res = []
    for q in GKE:
        r = q
        for _ in range((h - 1) % 4): r = _rho(r)
        res.append((p[0] + r[0], p[1] + r[1]))
    return res


def kx_cells(n):
    P = [((0, 0), 1), ((n - 1, n), 0), ((-n, 3 * n - 4), 3), ((-5 * n + 5, -n), 2), ((-3 * n, -3 * n + 8), 1)]
    return np.array([M(q) for p, h in P for q in g_pose(p, h)], np.int64)


def _rot_ours(c, r):                               # こちらの座標で (x, y) → (−y, x) を r 回
    c = np.asarray(c, np.int64).reshape(-1, 2)
    for _ in range(r): c = np.stack([-c[:, 1], c[:, 0]], 1)
    return c


MG = np.array([M(q) for q in GKE], np.int64)


def seeds25():
    q0 = [FS.board_cells(FS.q0_board(c)) for c in FS.q0_seeds()[:20]]
    return [np.array([[0, 0]], np.int64)] + [_rot_ours(MG, r) for r in range(4)] + q0


def anchor(j):
    return np.array([-34 - 2 * j, 14 + 2 * j], np.int64)


KX_N = list(range(20, 161, 2)); KX_J = [20, 40, 80, 160]
HW_J = [16, 32, 64, 128, 256]; HW_JJ = [32, 64, 128, 256]
SC_D = [16, 32, 64, 128, 256, 512, 1024]; SC_JJ = [128, 256, 512, 1024]
SC_K = [2, 3, 4, 6]; SC_NSHAPE = 25


def hw_params():
    return [(s, lam, mu) for s in range(25) for lam in range(-4, 5) for mu in (0, 1)]


def hw_cells(j, s, lam, mu, S=None):
    S = seeds25() if S is None else S
    return S[s] + anchor(j) + lam * np.array([1, 1]) + mu * np.array([-1, 1])


def sc_shapes():
    """§2.3 の抽選の規則。戻り値は形のリスト：(k, c0, [(型, 回転 or 種, ξ), ...])。"""
    rng = np.random.default_rng(20261560); shapes = []
    for k in SC_K:
        for _ in range(SC_NSHAPE):
            c0 = int(rng.integers(20)); cl = []; xs = []
            for i in range(1, k):
                typ = int(rng.integers(3)); sub = int(rng.integers(4)) if typ == 1 else (int(rng.integers(20)) if typ == 2 else 0)
                while True:
                    xi = rng.uniform(-0.5, 0.5, 2)
                    if np.abs(xi).max() >= 1 / 16 and all(np.abs(xi - z).max() >= 1 / 16 for z in xs): break
                xs.append(xi); cl.append((typ, sub, xi))
            shapes.append((k, c0, cl))
    return shapes


def sc_cells(shape, dd, S=None):
    S = seeds25() if S is None else S
    k, c0, cl = shape
    parts = [S[5 + c0]]
    for typ, sub, xi in cl:
        base = S[0] if typ == 0 else (S[1 + sub] if typ == 1 else S[5 + sub])
        parts.append(base + np.round(dd * xi).astype(np.int64))
    return np.concatenate(parts)


def family_stage_cells(fam, stage):
    S = seeds25()
    if fam == "KX": return [kx_cells(stage)]
    if fam == "HW": return [hw_cells(stage, s, l, m, S) for s, l, m in hw_params()]
    if fam == "SC": return [sc_cells(sh, stage, S) for sh in sc_shapes()]
    raise ValueError(fam)


STAGES = {"KX": KX_N, "HW": HW_J, "SC": SC_D}


# ---------------------------------------------------------------- 素朴な Python
def naive2(cells, legal, tmax, cap=None):
    """sim2 と同じ量を、素朴な Python で数える（止める規則と端での分類も同じ）。"""
    cap = CAP if cap is None else cap
    init = [(int(a), int(b)) for a, b in uniq(cells)]
    col = {c: 1 for c in init}
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; vis = set(); A = 0; KK = 0; V = 0; tau1 = -1
    av = 0; gt = 0; ga = 0; gaps = []; na = 0; status = 0; tend = tmax; tcap = -1; lastill = -1
    hist = {}; nun = 0; front = NEGB; seen = []; deb = NEGB
    for t in range(tmax):
        c = col.get((x, y), 0)
        if (x, y) not in vis:
            vis.add((x, y)); A += 1; seen.append((x, y))
            if c == 1:
                KK += 1
                if tau1 < 0: tau1 = t
            if cur < L22: av += 1
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    gaps.append((av, gt, ga, t, KK)); na += 1; av = 0; gt = t + 1; ga = A
                if cur >= LCAP:
                    if tcap < 0: tcap = t
                    if cap: status = 1; tend = t; break
            else:
                lastv = t; cur = 0; V += 1; lastill = t
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]; hist[t] = (x, y)
        if abs(x) > EDGE or abs(y) > EDGE:
            status = -1; tend = t
            if not cap:
                okb = False; sx = sy = 0
                if t >= 104:
                    ddx = x - hist[t - 104][0]; ddy = y - hist[t - 104][1]
                    if abs(ddx) == 2 and abs(ddy) == 2: okb = True; sx = ddx // 2; sy = ddy // 2
                un = [q for q in init if q not in vis]; nun = len(un)
                front = max((sx * (q[0] - x) + sy * (q[1] - y) for q in un), default=NEGB) if okb else NEGB
                if okb: deb = max(sx * (q[0] - x) + sy * (q[1] - y) for q in seen)
                if cur >= LCAP and okb and (nun == 0 or front <= -MARGIN): status = 2
            break
    ongo = -1
    if status not in (1, 2):
        ongo = av; gaps.append((av, gt, ga, tend, KK))
    out = np.zeros(NO, np.int64)
    out[F_STATUS] = status; out[F_A] = A; out[F_NA] = na; out[F_V] = V
    best = (-1, 0, 0, 0)
    for z in gaps:
        if z[0] > best[0]: best = z
    out[F_GMAX], out[F_GMAX_T], out[F_GMAX_A] = best[0], best[1], best[2]
    out[F_TAU1] = tau1
    post = [z[0] for z in gaps if tau1 >= 0 and z[3] > tau1]
    out[F_GPOST] = max(post) if post else -1
    out[F_SIGMA] = sum(z[0] for z in gaps); out[F_ONGO] = ongo; out[F_TEND] = tend; out[F_K] = KK; out[F_TCAP] = tcap
    top = sorted((z[0] for z in gaps), reverse=True)[:NTOP] + [-1] * NTOP
    out[F_TOP:F_TOP + NTOP] = top[:NTOP]; out[F_LASTV] = lastill
    out[F_CUR] = cur; out[F_UNREAD] = nun; out[F_FRONT] = front
    r5b = (NEGB, -1, -1); g25 = -1
    for z in gaps:
        if z[0] - 5 * z[4] > r5b[0]: r5b = (z[0] - 5 * z[4], z[0], z[4])
        if z[4] <= 25 and z[0] > g25: g25 = z[0]
    out[F_R5], out[F_R5G], out[F_R5K] = r5b; out[F_G25] = g25; out[F_DEB] = deb
    return out


# ---------------------------------------------------------------- §4 コードの確認
def trace(cells, T):
    col = {(int(a), int(b)): 1 for a, b in uniq(cells)}; init = set(col)
    x = y = d = 0; first = {}; reads = {}; states = {}
    for t in range(T):
        c = col.get((x, y), 0)
        if (x, y) in init and (x, y) not in first: first[(x, y)] = t     # 初期の黒のマスを初めて読んだ時刻
        reads.setdefault((x, y), (t, c))
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3; col[(x, y)] = 1 - c
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
        states[t + 1] = (x, y, d, sum(col.values()))
    return first, reads, states


def check():
    legal = tables()[0]; res = {}
    # 1. 写像 M の検査（Ke §9.1.1 の参照データ）
    first, reads, st = trace(MG, 400)
    mc = {"first_reads": sorted(first.values()) == [1, 22, 32, 58],
          "read_(-2,0)_white_t60": reads.get((-2, 0)) == (60, 0),
          "t182": st[182] == (-1, -5, 0, 36),
          "drift104": (st[286][0] - st[182][0], st[286][1] - st[182][1]) == (-2, -2)}
    res["map_M"] = mc; log("check.log", f"写像 M：{mc}")
    # 2. 錨（全部白の軌道の t = 11000 + 104 j）と、全部白の軌道の値
    _, _, st0 = trace(np.zeros((0, 2), np.int64), 11000 + 104 * 256 + 1)
    anc = all(st0[11000 + 104 * j][:2] == tuple(anchor(j)) for j in HW_J)
    blank = naive2(np.zeros((0, 2), np.int64), legal, 20000)
    res["anchors"] = bool(anc); res["blank"] = {"lastv": int(blank[F_LASTV]), "V": int(blank[F_V])}
    log("check.log", f"錨 a_j が全部白の軌道と一致：{anc}；全部白：最後の違法窓 {blank[F_LASTV]}、V {blank[F_V]}")
    # 3. B の確認（KX は 20、HW は種の大きさ）
    res["KX_B"] = sorted({BW(kx_cells(n))[0] for n in KX_N}); log("check.log", f"KX の B：{res['KX_B']}")
    # 4. 素朴な Python との突き合わせ（20 配置）
    import t1search as T1
    S = seeds25(); shapes = sc_shapes(); rng = np.random.default_rng(20261570)
    cfgs = []
    for f in ("F1", "F6"):
        L = T1.fam_list(f, 16)
        for i in rng.choice(len(L), 2, replace=False):
            cfgs.append((f, L[i][0]))
    for c in rng.choice(1 << 25, 4, replace=False): cfgs.append(("Q0", FS.board_cells(FS.q0_board(int(c)))))
    for n in (20, 22, 24, 26): cfgs.append(("KX", kx_cells(n)))
    for i in rng.choice(len(hw_params()), 4, replace=False): cfgs.append(("HW", hw_cells(16, *hw_params()[i], S)))
    for i in rng.choice(len(shapes), 4, replace=False): cfgs.append(("SC", sc_cells(shapes[i], 16, S)))
    TN = 300_000
    ob = eval2([c for _, c in cfgs], legal, TN); bad = 0
    for (f, c), o in zip(cfgs, ob):
        nv = naive2(c, legal, TN)
        if not np.array_equal(nv, o):
            bad += 1; log("check.log", f"不一致 {f}: sim2 {o.tolist()} naive {nv.tolist()}")
    res["naive"] = {"configs": len(cfgs), "mismatch": bad, "statuses": ob[:, 0].tolist()}
    log("check.log", f"素朴な Python との突き合わせ：{len(cfgs)} 配置、不一致 {bad}、状態 {ob[:, 0].tolist()}")
    # 4'. 終わらない空白の経路（捕獲の前に止める：tmax = 3000）
    ob3 = eval2([c for _, c in cfgs], legal, 3000); bad3 = 0
    for (f, c), o in zip(cfgs, ob3):
        nv = naive2(c, legal, 3000)
        if not np.array_equal(nv, o):
            bad3 += 1; log("check.log", f"不一致（tmax 3000） {f}: sim2 {o.tolist()} naive {nv.tolist()}")
    res["naive_tmax3000"] = {"configs": len(cfgs), "mismatch": bad3, "statuses": ob3[:, 0].tolist()}
    log("check.log", f"素朴な Python との突き合わせ（tmax 3000）：不一致 {bad3}、状態 {ob3[:, 0].tolist()}")
    # 5. t1search（路線1''の出力）との照合：F1〜F8 の端に届かなかった配置から 20 個
    picks = []
    for f in ("F1", "F2", "F3", "F4a", "F4b", "F5", "F6", "F7", "F8"):
        z = np.load(os.path.join(ROOT, "paper4", "out_t1c5", f"fam_{f}_16.npz"))
        ok = np.nonzero(z["out"][:, 0] != -1)[0]
        for i in rng.choice(ok, 3 if f in ("F1", "F6") else 2, replace=False)[:3]:
            picks.append((f, int(i), z["out"][i]))
    picks = picks[:20]
    cl = [T1.fam_list(f, 16)[i][0] for f, i, _ in picks]
    o2 = eval2(cl, legal, TMAX, cap=True); bad2 = 0          # 28afa71 の止める規則で比べる
    for (f, i, o1), o in zip(picks, o2):
        a = (int(o1[0]), int(o1[1]), int(o1[2]), int(o1[13])); b = (int(o[F_STATUS]), int(o[F_A]), int(o[F_NA]), int(o[F_K]))
        if a != b: bad2 += 1; log("check.log", f"t1search と不一致 {f}#{i}: {a} vs {b}")
    res["t1search"] = {"configs": len(picks), "mismatch": bad2}
    log("check.log", f"t1search（out_t1c5、m=16）との照合：{len(picks)} 配置、不一致 {bad2}")
    # 7. 前回の事後の診断の再現（KX の n = 20・40 で V = 532、最後の違法窓 = e + 782）
    kxo = eval2([kx_cells(20), kx_cells(40)], legal, TMAX)
    kd = [{"n": n, "status": int(o[F_STATUS]), "V": int(o[F_V]), "lastv_minus_e": int(o[F_LASTV] - (624 * n - 1516)),
           "G_max": int(o[F_GMAX]), "Σ": int(o[F_SIGMA])} for n, o in zip((20, 40), kxo)]
    kxok = (not CAP) and all(r["V"] == 532 and r["lastv_minus_e"] == 782 for r in kd)
    res["KX_diag"] = kd; log("check.log", f"KX の n = 20・40（新しい止める規則）：{kd}")
    # 8. 後ろの半平面の境目の検査（全部白の軌道の端の位置 p_e と向き s に対して、s·(q − p_e) = −64 と −63 に黒を1個）
    hpok = True
    if not CAP:
        b0 = eval2([np.zeros((0, 2), np.int64)], legal, TMAX)[0]
        _, _, stb = trace(np.zeros((0, 2), np.int64), int(b0[F_TEND]) + 2)
        pe = stb[int(b0[F_TEND]) + 1][:2]; pb = stb[int(b0[F_TEND]) + 1 - 104][:2]
        sx, sy = (pe[0] - pb[0]) // 2, (pe[1] - pb[1]) // 2
        tests = []
        for dq in (-64, -63, -40):
            # s·(q − p_e) = dq となる q を、ハイウェイの道から横に離して置く（横の向き (s_x, −s_y)）
            base = np.array([pe[0] + sx * dq, pe[1]], np.int64)     # s·(base − p_e) = s_x²·dq = dq
            lat = np.array([sx, -sy], np.int64)
            # 横の座標 lat·(q − p_e) = dq + 2a の絶対値が 60 以上（ハイウェイの道から離す）で、盤の内側の q を選ぶ
            q = None
            for a in sorted(range(-400, 401), key=abs):
                cand = base + a * lat
                if abs(dq + 2 * a) >= 60 and np.abs(cand).max() < EDGE - 2: q = cand; break
            assert q is not None
            tests.append((dq, q))
        ob8 = eval2([t[1].reshape(1, 2) for t in tests], legal, TMAX)
        exp = {-64: 2, -63: -1, -40: -1}
        rows = []
        for (dq, q), o in zip(tests, ob8):
            nv = naive2(q.reshape(1, 2), legal, int(b0[F_TEND]) + 10)
            rows.append({"dq": dq, "q": q.tolist(), "status": int(o[F_STATUS]), "front": int(o[F_FRONT]), "unread": int(o[F_UNREAD]),
                         "same_tend_as_blank": int(o[F_TEND]) == int(b0[F_TEND]), "naive_equal": bool(np.array_equal(nv, o))})
            hpok &= rows[-1]["status"] == exp[dq] and rows[-1]["front"] == dq and rows[-1]["unread"] == 1 \
                and rows[-1]["same_tend_as_blank"] and rows[-1]["naive_equal"]
        res["halfplane"] = {"blank_status": int(b0[F_STATUS]), "p_e": list(pe), "s": [int(sx), int(sy)], "rows": rows}
        log("check.log", f"半平面の境目：全部白 状態 {int(b0[F_STATUS])} p_e {pe} s {(sx, sy)}；{rows}")
    # 6. Σ ≤ 22V + 31 の検査（上の全配置）
    allo = np.vstack([ob, ob3, o2, kxo]); viol = int((allo[:, F_SIGMA] > 22 * allo[:, F_V] + 31).sum())
    res["sigma_bound_violations"] = viol; log("check.log", f"Σ ≤ 22V+31 の違反：{viol}")
    json.dump(res, open(os.path.join(OUT, "check.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    okall = all(mc.values()) and anc and res["KX_B"] == [20] and bad == 0 and bad3 == 0 and bad2 == 0 and viol == 0 and kxok and hpok
    log("check.log", f"確認の結果：{'すべて合格' if okall else '不合格あり'}")
    return okall


# ---------------------------------------------------------------- §2 計算
def run(fams=("KX", "HW", "SC"), stages=None):
    """（族, 段）ごとに、CHUNK 配置ずつの塊で原子的に保存する。再開では保存済みの塊を飛ばす（§4 のフェイルセーフ）。"""
    legal = tables()[0]
    for fam in fams:
        for st in (stages or STAGES[fam]):
            f = os.path.join(OUT, f"{fam}_{st}.npz")
            if os.path.exists(f): continue
            cells = family_stage_cells(fam, st); nch = (len(cells) + CHUNK - 1) // CHUNK
            for k in range(nch):
                fc = os.path.join(OUT, f"{fam}_{st}_c{k}.npz")
                if os.path.exists(fc): continue
                t0 = time.time(); part = cells[k * CHUNK:(k + 1) * CHUNK]
                out = eval2(part, legal, TMAX)
                viol = int((out[:, F_SIGMA] > 22 * out[:, F_V] + 31).sum())
                atomic_savez(fc, out=out, BW=np.array([BW(c) for c in part], np.int64))
                log("run.log", f"{fam} {st} 塊 {k + 1}/{nch}: {len(part)} 配置 {time.time() - t0:.1f}s "
                               f"確定 {int((out[:, 0] == 2).sum())} 捕獲 {int((out[:, 0] == 1).sum())} tmax {int((out[:, 0] == 0).sum())} "
                               f"端(未確定) {int((out[:, 0] == -1).sum())} G_max の最大 {int(out[:, F_GMAX].max())} Σ≤22V+31 の違反 {viol}")
                if viol:
                    log("run.log", "Σ ≤ 22V + 31 が破れた：コードの誤りとして止める（§1）"); sys.exit(1)
                KILL[0] += 1
                if KILLAFTER and KILL[0] >= KILLAFTER:
                    log("run.log", f"試験：塊を {KILL[0]} 個保存したところで強制終了"); os._exit(3)
            po, pb = [], []
            for k in range(nch):
                with np.load(os.path.join(OUT, f"{fam}_{st}_c{k}.npz")) as z:      # Windows：閉じてから消す（d4e4006 と同じ）
                    po.append(z["out"]); pb.append(z["BW"])
            atomic_savez(f, out=np.concatenate(po), BW=np.concatenate(pb))
            for k in range(nch): os.remove(os.path.join(OUT, f"{fam}_{st}_c{k}.npz"))
            log("run.log", f"{fam} {st}: まとめて保存（{len(cells)} 配置）")


# ---------------------------------------------------------------- §3 判定
def _grows(seq):
    seq = np.asarray(seq)
    return bool(np.all(seq[1:] > seq[:-1]) and seq[-1] - seq[0] >= 200)


def judge():
    res = {"families": {}}; A5 = []; A5p = []; D5 = []; byB = {}
    JJ = {"KX": KX_J, "HW": HW_JJ, "SC": SC_JJ}
    for fam in ("KX", "HW", "SC"):
        Z = {st: np.load(os.path.join(OUT, f"{fam}_{st}.npz")) for st in STAGES[fam]}
        for st in STAGES[fam]:
            o = Z[st]["out"]; bw = Z[st]["BW"]
            for i in range(o.shape[0]):
                if o[i, F_STATUS] == 0 and o[i, F_ONGO] >= 100_000:
                    D5.append({"family": fam, "stage": st, "config": i, "ongoing": int(o[i, F_ONGO])})
                b = int(bw[i, 0]); byB[b] = max(byB.get(b, -1), int(o[i, F_GMAX]))
        if fam == "KX":
            O = np.stack([Z[n]["out"][0] for n in JJ[fam]]); Bs = [int(Z[n]["BW"][0, 0]) for n in JJ[fam]]
            ncfg = 1; Os = O[None]; Bss = [Bs]
        else:
            Os = np.stack([Z[s]["out"] for s in JJ[fam]], 1); ncfg = Os.shape[0]
            Bss = np.stack([Z[s]["BW"][:, 0] for s in JJ[fam]], 1).tolist()
        edge = 0; Bdiff = 0; nA5 = 0; nA5p = 0
        for i in range(ncfg):
            O = Os[i]
            if np.any(O[:, F_STATUS] == -1): edge += 1; continue        # 端（未確定）（cap では端）は判定から外す
            if len(set(Bss[i])) != 1: Bdiff += 1; continue
            hit = []
            if _grows(O[:, F_GMAX]): hit.append("G_max")
            if np.all(O[:, F_GPOST] >= 0) and _grows(O[:, F_GPOST]): hit.append("G_post")
            if hit:
                nA5 += 1; A5.append({"family": fam, "config": i, "by": hit, "G_max": O[:, F_GMAX].tolist(),
                                     "G_post": O[:, F_GPOST].tolist(), "B": Bss[i][0]}); continue
            hp = [f"top{r + 1}" for r in range(NTOP) if np.all(O[:, F_TOP + r] >= 0) and _grows(O[:, F_TOP + r])]
            if _grows(O[:, F_SIGMA]): hp.append("Σ")
            if hp:
                nA5p += 1; A5p.append({"family": fam, "config": i, "by": hp, "Σ": O[:, F_SIGMA].tolist(),
                                       "G_max": O[:, F_GMAX].tolist(), "B": Bss[i][0]})
        allo = np.concatenate([Z[s]["out"] for s in STAGES[fam]])
        res["families"][fam] = {"configs": ncfg, "edge_excluded": edge, "B_differs_excluded": Bdiff, "A5": nA5, "A5p": nA5p,
                                "max_G_max": int(allo[:, F_GMAX].max()), "status_counts": {
                                    "confirmed": int((allo[:, 0] == 2).sum()),
                                    "capture": int((allo[:, 0] == 1).sum()), "tmax": int((allo[:, 0] == 0).sum()),
                                    "edge": int((allo[:, 0] == -1).sum())}}
    # KX の Ke の数との照合（各 n で V = 532、最後の違法窓 e + 782）
    kx = []
    for n in KX_N:
        o = np.load(os.path.join(OUT, f"KX_{n}.npz"))["out"][0]; e = 624 * n - 1516
        kx.append({"n": n, "V": int(o[F_V]), "lastv": int(o[F_LASTV]), "lastv_minus_e": int(o[F_LASTV] - e),
                   "G_max": int(o[F_GMAX]), "G_post": int(o[F_GPOST]), "Σ": int(o[F_SIGMA]), "status": int(o[F_STATUS])})
    res["KX_ke"] = {"V_all_532": all(r["V"] == 532 for r in kx), "lastv_minus_e_set": sorted({r["lastv_minus_e"] for r in kx}),
                    "rows": kx}
    res["A5"] = A5; res["A5p"] = A5p; res["D5"] = D5
    res["max_gap_by_B"] = {str(k): v for k, v in sorted(byB.items())}
    res["verdict"] = "A5" if A5 else ("C5" if not A5p else "C5 (A5' あり)")
    json.dump(res, open(os.path.join(OUT, "judge.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: res[k] for k in ("verdict", "families", "max_gap_by_B")}, ensure_ascii=False))
    print("KX:", {k: res["KX_ke"][k] for k in ("V_all_532", "lastv_minus_e_set")})
    print("A5:", A5[:10]); print("A5':", A5p[:10]); print("D5:", D5[:10])


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "check": sys.exit(0 if check() else 1)
    elif c == "run": run(*( [(sys.argv[2],)] + ([[int(sys.argv[3])]] if len(sys.argv) > 3 else []) ) if len(sys.argv) > 2 else ())
    elif c == "judge": judge()
