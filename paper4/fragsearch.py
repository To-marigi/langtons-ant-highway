"""paper4（PREREG_fragsearch.md）：断片を長くする配置の能動的な探索（路線1）。
定義は finek_run.py と同じ（L = 22、lastv = 8、捕獲は合法ラン 2,000、最大 4,000 万手、盤面 2048）。
リポジトリの根（fate_confirm が PREREG_fate.md を読む）から実行する。
  python paper4/fragsearch.py ref              -> 素朴な Python との突き合わせ（20 配置）
  python paper4/fragsearch.py q0               -> §3.1 Q0 の全数（チャンクごとに保存・再開）
  python paper4/fragsearch.py q0check          -> Q0 の断片ヒストグラムを finek の記録と照合、種 100 個を選ぶ
  python paper4/fragsearch.py fam F1|F2|F3|F4a|F4b
  python paper4/fragsearch.py rate             -> §3.3 の単価の測定と K_n の固定
  python paper4/fragsearch.py anneal n [stopafter]  -> §3.3 の局所探索（チェックポイントから再開）
  python paper4/fragsearch.py judge            -> §4 の判定と上位 1,000
"""
import sys, os, time, json, glob
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3"))
from fate_confirm import tables  # noqa: E402
from avoid_bigA import LCAP, TMAX, G, NTH  # noqa: E402

L22 = 22; HB = 4096; NS = 4          # 断片の型：0 全体、1 最初、2 中間、3 最後
NO = 16                              # out の欄（下の one を参照）
OUT = os.environ.get("FRAGSEARCH_OUT", os.path.join(ROOT, "paper4", "out_fragsearch"))   # 試験用に差し替えられる
CKPT = float(os.environ.get("FRAGSEARCH_CKPT", "300"))    # チェックポイントの間隔（秒）
FINEK = os.path.join(os.path.dirname(ROOT), "langtons-ant-highway-infinite", "paper3")
os.makedirs(OUT, exist_ok=True)


# ---------------------------------------------------------------- 中核のシミュレーション
@njit(cache=True)
def sim(g, v, legal, tmax, hs, out):
    """g に初期配置を置いた状態から走らせる。終わったらアリの外接矩形を g, v とも 0 に戻す。
    out: 0 status(1 捕獲, 0 打ち切り, -1 端), 1 A, 2 到来の数, 3 捕獲の数, 4 断片の和の不一致,
         5 最長の完了した断片の長さ, 6 その型, 7 それを含む空白の k, 8 その空白の長さ（空白が未完なら -1）,
         9 断片の始まりの時刻, 10 終わりの時刻, 11 終わりの時点の A, 12 捕獲の時刻（無ければ -1）,
         13 終了時に進行中の断片の長さ（捕獲なら 0）, 14 終了の時刻, 15 最長の断片の空白が完了していれば 1"""
    o = G // 2
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; A = 0; cur = 0
    minx = 0; maxx = 0; miny = 0; maxy = 0
    av = 0; kk = 0; seg = 0; segsum = 0; status = 0; na = 0; nc = 0; bad = 0
    st0 = 0                                   # 進行中の断片の始まりの時刻
    gl = -1; gtp = -1; gt0 = -1; gt1 = -1; gA = -1   # 進行中の空白の中の最長の完了した断片
    bl = -1; btp = -1; bk = -1; bg = -1; bt0 = -1; bt1 = -1; bA = -1; bcomp = 0
    tcap = -1; tend = tmax
    for t in range(tmax):
        c = g[o + y, o + x]
        if v[o + y, o + x] == 0:
            v[o + y, o + x] = 1; A += 1
            if cur < L22:
                av += 1; seg += 1
                if c == 1:
                    kk += 1; tp = 1 if kk == 1 else 2
                    hs[tp, seg if seg < HB else HB] += 1
                    if seg > gl:
                        gl = seg; gtp = tp; gt0 = st0; gt1 = t; gA = A
                    segsum += seg; seg = 0; st0 = t + 1
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    tp = 0 if kk == 0 else 3
                    hs[tp, seg if seg < HB else HB] += 1
                    if seg > gl:
                        gl = seg; gtp = tp; gt0 = st0; gt1 = t; gA = A
                    segsum += seg
                    if segsum != av: bad += 1
                    if gl > bl:
                        bl = gl; btp = gtp; bk = kk; bg = av; bt0 = gt0; bt1 = gt1; bA = gA; bcomp = 1
                    na += 1
                    av = 0; kk = 0; seg = 0; segsum = 0; st0 = t + 1
                    gl = -1; gtp = -1; gt0 = -1; gt1 = -1; gA = -1
                if cur >= LCAP:
                    nc += 1; status = 1; tcap = t; tend = t; break
            else:
                lastv = t; cur = 0
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) > o - 200 or abs(y) > o - 200:
            status = -1; tend = t; break
    if status != 1 and gl > bl:              # 未完の空白の中で完了した断片
        bl = gl; btp = gtp; bk = kk; bg = -1; bt0 = gt0; bt1 = gt1; bA = gA; bcomp = 0
    out[0] = status; out[1] = A; out[2] = na; out[3] = nc; out[4] = bad
    out[5] = bl; out[6] = btp; out[7] = bk; out[8] = bg; out[9] = bt0; out[10] = bt1; out[11] = bA
    out[12] = tcap; out[13] = 0 if status == 1 else seg; out[14] = tend; out[15] = bcomp
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; v[o + yy, o + xx] = 0


@njit(cache=True)
def run_cells(cx, cy, lo, hi, legal, tmax, g, v, hs, out):
    o = G // 2
    for q in range(lo, hi):
        if abs(cx[q]) < o and abs(cy[q]) < o:     # 端（824）より外のマスは読まれないので、置かなくても軌道は同じ
            g[o + cy[q], o + cx[q]] = 1
    sim(g, v, legal, tmax, hs, out)
    for q in range(lo, hi):                       # 読まれなかった黒も消す
        if abs(cx[q]) < o and abs(cy[q]) < o:
            g[o + cy[q], o + cx[q]] = 0


@njit(cache=True)
def run_board(b, legal, tmax, g, v, hs, out):
    """n×n の箱（行 = y）を、中心が出発点になるように置く（finek / budget_run と同じ置き方）。"""
    o = G // 2; n = b.shape[0]; h0 = n // 2
    for i in range(n):
        for j in range(n):
            g[o + i - h0, o + j - h0] = b[i, j]
    sim(g, v, legal, tmax, hs, out)
    for i in range(n):
        for j in range(n):
            g[o + i - h0, o + j - h0] = 0


@njit(parallel=True, cache=True)
def batch_cells(cx, cy, off, legal, tmax, hs, out):
    N = off.size - 1
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        for i in range(th, N, NTH):
            run_cells(cx, cy, off[i], off[i + 1], legal, tmax, g, v, hs[th], out[i])


@njit(parallel=True, cache=True)
def batch_boards(B, legal, tmax, hs, out):
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        for i in range(th, B.shape[0], NTH):
            run_board(B[i], legal, tmax, g, v, hs[th], out[i])


def eval_cells(cells, legal, tmax=TMAX):
    """cells: 黒マスの (x, y) 配列のリスト。"""
    off = np.zeros(len(cells) + 1, np.int64)
    off[1:] = np.cumsum([len(c) for c in cells])
    cat = np.concatenate([np.asarray(c, np.int64).reshape(-1, 2) for c in cells]) if off[-1] else np.zeros((0, 2), np.int64)
    hs = np.zeros((NTH, NS, HB + 1), np.int64); out = np.zeros((len(cells), NO), np.int64)
    batch_cells(np.ascontiguousarray(cat[:, 0]), np.ascontiguousarray(cat[:, 1]), off, legal, tmax, hs, out)
    return hs.sum(0), out


def eval_boards(B, legal, tmax=TMAX):
    hs = np.zeros((NTH, NS, HB + 1), np.int64); out = np.zeros((B.shape[0], NO), np.int64)
    batch_boards(B, legal, tmax, hs, out)
    return hs.sum(0), out


def board_cells(b):
    n = b.shape[0]; h0 = n // 2; ii, jj = np.nonzero(b)
    return np.stack([jj - h0, ii - h0], 1).astype(np.int64)


def q0_board(c):
    return ((np.int64(c) >> np.arange(25)) & 1).astype(np.uint8).reshape(5, 5)


def atomic_savez(path, **kw):
    tmp = path + ".tmp.npz"; np.savez_compressed(tmp, **kw); os.replace(tmp, path)


def log(name, s):
    with open(os.path.join(OUT, name), "a", encoding="utf-8") as f: f.write(s + "\n")
    print(s, flush=True)


# ---------------------------------------------------------------- 素朴な Python（照合用）
def naive(cells, legal, tmax):
    col = {(int(x), int(y)): 1 for x, y in cells}
    x = y = d = 0; turns = []; lastv = 8; cur = 0; vis = set(); av = 0; kk = 0; seg = 0; st0 = 0
    frags_gap = []; best = None; status = 0; na = 0
    for t in range(tmax):
        c = col.get((x, y), 0)
        if (x, y) not in vis:
            vis.add((x, y))
            if cur < L22:
                av += 1; seg += 1
                if c == 1:
                    kk += 1; frags_gap.append((seg, 1 if kk == 1 else 2, st0, t)); seg = 0; st0 = t + 1
        turns.append(1 if c == 0 else 0)
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        if t >= 9:
            w = 0
            for b in turns[-10:]: w = (w << 1) | b
            if legal[w]:
                cur = t - lastv
                if cur == L22:
                    frags_gap.append((seg, 0 if kk == 0 else 3, st0, t))
                    m = max(frags_gap, key=lambda f: f[0])     # 同点は最初のもの
                    if best is None or m[0] > best[0]: best = (m[0], m[1], kk, av, m[2], m[3])
                    na += 1; av = 0; kk = 0; seg = 0; st0 = t + 1; frags_gap = []
                if cur >= LCAP: status = 1; break
            else:
                lastv = t; cur = 0
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
        if abs(x) > G // 2 - 200 or abs(y) > G // 2 - 200: status = -1; break
    if status != 1 and frags_gap:
        m = max(frags_gap, key=lambda f: f[0])
        if best is None or m[0] > best[0]: best = (m[0], m[1], kk, -1, m[2], m[3])
    best = best or (-1, -1, -1, -1, -1, -1)
    return (status, na) + best


def ref():
    legal = tables()[0]; rng = np.random.default_rng(20261341)
    cells = [board_cells(q0_board(c)) for c in rng.integers(0, 1 << 25, 10)]
    seed = board_cells(q0_board(int(rng.integers(0, 1 << 25))))
    cells += [fam_cells("F1", 8, 0, 1, -1)[0], fam_cells("F1", 16, 2, 0, 2)[0], fam_cells("F2", 8, 1, -1, 0, 2)[0],
              fam_cells("F2", 4, 3, 2, 1, 4)[0], fam_cells("F3", 8, 0, 0, 0, 0)[0], fam_cells("F3", 16, 5, -2, 1, 0)[0],
              fam_cells("F3", 4, 13, 1, 1, 0)[0], tile(seed, 2, 0, 7), tile(seed, 4, 3, 7), tile(seed, 4, 1, 13)]
    tm = 3_000_000
    hs, out = eval_cells(cells, legal, tm)
    for i, c in enumerate(cells):
        nv = naive(c, legal, tm)
        got = (int(out[i, 0]), int(out[i, 2]), int(out[i, 5]), int(out[i, 6]), int(out[i, 7]), int(out[i, 8]),
               int(out[i, 9]), int(out[i, 10]))
        assert got == nv, (i, got, nv)
    assert int(out[:, 4].sum()) == 0
    print("reference check: 20 configurations agree (status, arrivals, longest fragment, type, k, gap, t0, t1)")
    print("longest fragments:", out[:, 5].tolist())


# ---------------------------------------------------------------- §3.1 Q0 の全数
CH0 = 1 << 20


def q0():
    legal = tables()[0]
    for k in range(32):
        f = os.path.join(OUT, f"q0_{k}.npz")
        if os.path.exists(f): continue
        t0 = time.time()
        c = np.arange(k * CH0, (k + 1) * CH0, dtype=np.int64)
        B = ((c[:, None] >> np.arange(25)[None, :]) & 1).astype(np.uint8).reshape(-1, 5, 5)
        hs, out = eval_boards(B, legal)
        atomic_savez(f, hs=hs, out=out)
        log("q0.log", f"Q0 chunk {k}: {time.time() - t0:.0f}s captured {int((out[:, 0] == 1).sum())} "
                      f"tmax {int((out[:, 0] == 0).sum())} edge {int((out[:, 0] == -1).sum())} "
                      f"mismatch {int(out[:, 4].sum())} max {int(out[:, 5].max())}")


def q0check():
    zs = [np.load(os.path.join(OUT, f"q0_{k}.npz")) for k in range(32)]
    hs = sum(z["hs"] for z in zs); out = np.concatenate([z["out"] for z in zs])
    fz = [np.load(os.path.join(FINEK, f"finek_Q0_{k}.npz")) for k in range(32)]
    fhs = sum(z["hs"] for z in fz); fres = np.concatenate([z["res"] for z in fz])
    same = np.array_equal(hs, fhs) and np.array_equal(out[:, 0], fres[:, 0]) and np.array_equal(out[:, 1], fres[:, 1])
    order = np.lexsort((np.arange(out.shape[0]), -out[:, 5]))
    seeds = order[:100]
    json.dump({"matches_finek_hs_status_A": bool(same), "mismatch": int(out[:, 4].sum()),
               "max_fragment": int(out[:, 5].max()), "seeds": seeds.tolist(),
               "seed_lengths": out[seeds, 5].tolist()},
              open(os.path.join(OUT, "q0_seeds.json"), "w", encoding="utf-8"), indent=1)
    print("Q0 matches finek (fragment histograms, status, A):", same, "max", int(out[:, 5].max()),
          "seed lengths", out[seeds[[0, 9, 49, 99]], 5].tolist())


def q0_seeds():
    return json.load(open(os.path.join(OUT, "q0_seeds.json"), encoding="utf-8"))["seeds"]


# ---------------------------------------------------------------- §3.2 構造化した族
MS = [1, 2, 4, 8, 16, 32, 64, 128, 256]
OFFS = [(a, b) for a in range(-2, 3) for b in range(-2, 3)]
U1 = [(1, 0), (0, 1), (1, 1), (1, -1)]
U4 = [(1, 0), (0, 1), (-1, 0), (0, -1)]         # 東・南・西・北
PAT = [("checker", 0, 0), ("checker", 0, 1)] + [(o, w, ph) for o in ("vert", "horiz") for w in (1, 2) for ph in range(2 * w)]


def line(m, a, b, u):
    i = np.arange(m)
    return np.stack([a + i * u[0], b + i * u[1]], 1)


def fam_cells(fam, m, *p):
    """族と m と他のパラメータから黒マスの配列を返す。戻り値は (cells, params)。"""
    if fam == "F1":
        iu, a, b = p; return line(m, a, b, U1[iu]), p
    if fam == "F2":
        iu, a, b, s = p; u = U1[iu]; q = (0, 1) if iu == 0 else (1, 0)
        return np.concatenate([line(m, a, b, u), line(m, a + q[0] * (s + 1), b + q[1] * (s + 1), u)]), p
    if fam == "F3":
        ip, a, b = p[0], p[1], p[2]; kind, w, ph = PAT[ip]
        x0 = a - m // 2; y0 = b - m // 2
        ii, jj = np.mgrid[0:m, 0:m]
        if kind == "checker": blk = (ii + jj + ph) % 2 == 0
        elif kind == "vert": blk = ((jj + ph) // w) % 2 == 0
        else: blk = ((ii + ph) // w) % 2 == 0
        return np.stack([jj[blk] + x0, ii[blk] + y0], 1), p
    raise ValueError(fam)


def tile(seed_cells, m, iu, D):
    u = U4[iu]
    return np.concatenate([seed_cells + np.array([j * D * u[0], j * D * u[1]]) for j in range(m)])


def fam_list(fam, m):
    if fam == "F1": return [fam_cells("F1", m, iu, a, b) for iu in range(4) for a, b in OFFS]
    if fam == "F2": return [fam_cells("F2", m, iu, a, b, s) for iu in range(4) for a, b in OFFS for s in (1, 2, 3, 4)]
    if fam == "F3": return [fam_cells("F3", m, ip, a, b, 0) for ip in range(len(PAT)) for a, b in OFFS]
    if fam in ("F4a", "F4b"):
        D = 7 if fam == "F4a" else 13; res = []
        for si, c in enumerate(q0_seeds()):
            sc = board_cells(q0_board(c))
            for iu in range(4): res.append((tile(sc, m, iu, D), (si, int(c), iu, D)))
        return res
    raise ValueError(fam)


def fam(fname):
    legal = tables()[0]
    for m in MS:
        f = os.path.join(OUT, f"fam_{fname}_{m}.npz")
        if os.path.exists(f): continue
        t0 = time.time(); L = fam_list(fname, m)
        hs, out = eval_cells([c for c, _ in L], legal)
        atomic_savez(f, out=out, params=np.array([list(p) for _, p in L], np.int64))
        log("fam.log", f"{fname} m={m}: {len(L)} configs {time.time() - t0:.0f}s captured {int((out[:, 0] == 1).sum())} "
                       f"tmax {int((out[:, 0] == 0).sum())} edge {int((out[:, 0] == -1).sum())} "
                       f"mismatch {int(out[:, 4].sum())} f(m) {int(out[:, 5].max())}")


# ---------------------------------------------------------------- §3.3 局所探索
NSZ = [7, 9, 11, 15]; NRUN = 200; CAP = 256; T0 = 8.0; T1 = 0.5; KMAX = 100_000


@njit(cache=True)
def xs64(s):
    s ^= (s << np.uint64(13)); s ^= (s >> np.uint64(7)); s ^= (s << np.uint64(17))
    return s


@njit(parallel=True, cache=True)
def anneal(Bc, fc, Bb, fb, ob, step, rng, imp_B, imp_f, imp_s, imp_o, imp_n, K, nmax, legal, tmax):
    """各本を最大 nmax 評価だけ進める。Bc 現在の配置, fc その値, Bb/fb/ob 最良と記録, step 評価の回数,
    rng xorshift の状態, imp_* 最良を更新した配置の記録（CAP 本まで、imp_n は総数）。"""
    R = Bc.shape[0]; n = Bc.shape[1]
    for r in prange(R):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        hs = np.zeros((NS, HB + 1), np.int64); out = np.zeros(NO, np.int64)
        s = rng[r]
        for e in range(nmax):
            if step[r] >= K: break
            T = T0 * (T1 / T0) ** (step[r] / max(K - 1, 1))
            s = xs64(s); idx = int(s % np.uint64(n * n)); i = idx // n; j = idx % n
            Bc[r, i, j] = 1 - Bc[r, i, j]
            run_board(Bc[r], legal, tmax, g, v, hs, out)
            fn = out[5]; dlt = fn - fc[r]
            s = xs64(s); u = (s >> np.uint64(11)) * (1.0 / 9007199254740992.0)
            if dlt >= 0 or u < np.exp(dlt / T):
                fc[r] = fn
                if fn > fb[r]:
                    fb[r] = fn; Bb[r, :, :] = Bc[r, :, :]; ob[r, :] = out[:]
                    if imp_n[r] < CAP:
                        q = imp_n[r]
                        imp_B[r, q, :, :] = Bc[r, :, :]; imp_f[r, q] = fn; imp_s[r, q] = step[r]; imp_o[r, q, :] = out[:]
                    imp_n[r] += 1
            else:
                Bc[r, i, j] = 1 - Bc[r, i, j]
            step[r] += 1
        rng[r] = s


def starts(n):
    S = np.zeros((NRUN, n, n), np.uint8); h = n // 2
    for si, c in enumerate(q0_seeds()):
        S[si, h - 2:h + 3, h - 2:h + 3] = q0_board(c)
    S[100:] = (np.random.default_rng(20261340 + n).random((100, n, n)) < 0.5).astype(np.uint8)
    return S


def init_state(S, legal, ids, n):
    R = len(ids); Bc = S[ids].copy(); hs, out = eval_boards(Bc, legal)
    return dict(Bc=Bc, fc=out[:, 5].copy(), Bb=Bc.copy(), fb=out[:, 5].copy(), ob=out.copy(),
                step=np.zeros(R, np.int64), rng=np.array([20261350 + 1000 * n + i for i in ids], np.uint64),
                imp_B=np.zeros((R, CAP, n, n), np.uint8), imp_f=np.full((R, CAP), -1, np.int64),
                imp_s=np.full((R, CAP), -1, np.int64), imp_o=np.zeros((R, CAP, NO), np.int64), imp_n=np.zeros(R, np.int64), ids=np.array(ids, np.int64))


def rate():
    legal = tables()[0]; res = {}
    for n in NSZ:
        S = starts(n); st = init_state(S, legal, list(range(12)), n)
        anneal(st["Bc"][:1], st["fc"][:1], st["Bb"][:1], st["fb"][:1], st["ob"][:1], st["step"][:1].copy(),
               st["rng"][:1].copy(), st["imp_B"][:1], st["imp_f"][:1], st["imp_s"][:1], st["imp_o"][:1], st["imp_n"][:1].copy(),
               5, 5, legal, TMAX)                 # コンパイルを済ませる（計測に入れない）
        st = init_state(S, legal, list(range(12)), n)
        t0 = time.time()
        anneal(st["Bc"], st["fc"], st["Bb"], st["fb"], st["ob"], st["step"], st["rng"], st["imp_B"], st["imp_f"],
               st["imp_s"], st["imp_o"], st["imp_n"], 100, 100, legal, TMAX)
        dt = time.time() - t0; r_n = 1200 / dt; K = int(min(KMAX, (3600 * r_n) // NRUN))
        res[str(n)] = {"seconds_1200_evals": round(dt, 2), "r_n": round(r_n, 1), "K_n": K}
        log("anneal.log", f"rate n={n}: 12 runs x 100 evals in {dt:.1f}s, r_n={r_n:.1f}/s, K_n={K}")
    json.dump(res, open(os.path.join(OUT, "rate.json"), "w", encoding="utf-8"), indent=1)


def anneal_n(n, stopafter=None):
    legal = tables()[0]; K = json.load(open(os.path.join(OUT, "rate.json"), encoding="utf-8"))[str(n)]["K_n"]
    S = starts(n); bud = os.path.join(OUT, f"anneal_{n}_budget.json")
    used = json.load(open(bud))["used"] if os.path.exists(bud) else 0.0
    for bi in range((NRUN + NTH - 1) // NTH):
        ids = list(range(bi * NTH, min((bi + 1) * NTH, NRUN)))
        fdone = os.path.join(OUT, f"anneal_{n}_b{bi}.npz"); fck = os.path.join(OUT, f"anneal_{n}_b{bi}.ckpt.npz")
        if os.path.exists(fdone): continue
        if used >= 3600:
            log("anneal.log", f"n={n} batch {bi}: budget exhausted, runs {ids[0]}..{ids[-1]} not run"); continue
        if os.path.exists(fck):
            z = np.load(fck); st = {k: z[k].copy() for k in z.files}
            log("anneal.log", f"n={n} batch {bi}: resumed from checkpoint at steps {st['step'].min()}..{st['step'].max()}")
        else:
            st = init_state(S, legal, ids, n)
        last = time.time()
        while st["step"].min() < K:
            if used >= 3600:
                log("anneal.log", f"n={n} batch {bi}: budget exhausted mid-batch at steps "
                                  f"{st['step'].min()}..{st['step'].max()}"); break
            t0 = time.time()
            anneal(st["Bc"], st["fc"], st["Bb"], st["fb"], st["ob"], st["step"], st["rng"], st["imp_B"],
                   st["imp_f"], st["imp_s"], st["imp_o"], st["imp_n"], K, 500, legal, TMAX)
            used += time.time() - t0
            json.dump({"used": used}, open(bud + ".tmp", "w")); os.replace(bud + ".tmp", bud)
            if time.time() - last >= CKPT:
                atomic_savez(fck, **st); last = time.time()
                log("anneal.log", f"n={n} batch {bi}: checkpoint steps {st['step'].min()}..{st['step'].max()} "
                                  f"best {int(st['fb'].max())} used {used:.0f}s")
            if stopafter and used >= stopafter:
                atomic_savez(fck, **st); log("anneal.log", f"n={n}: stopped on request (test)"); return
        atomic_savez(fdone, **st)
        if os.path.exists(fck): os.remove(fck)
        log("anneal.log", f"n={n} batch {bi} done: steps {st['step'].min()}..{st['step'].max()} best {st['fb'].tolist()} "
                          f"used {used:.0f}s")


# ---------------------------------------------------------------- §4 判定
def judge():
    q = json.load(open(os.path.join(OUT, "q0_seeds.json"), encoding="utf-8"))
    res = {"q0_max": q["max_fragment"], "families": {}, "anneal": {}}
    cand = []                                    # (長さ, 出所, パラメータ, out)

    def addc(out, src, par):
        for i in np.argsort(-out[:, 5], kind="stable")[:1000]:
            cand.append((int(out[i, 5]), src, par(i), out[i].tolist()))

    zs = [np.load(os.path.join(OUT, f"q0_{k}.npz")) for k in range(32)]
    qo = np.concatenate([z["out"] for z in zs]); addc(qo, "Q0", lambda i: [int(i)])
    for fname in ("F1", "F2", "F3", "F4a", "F4b"):
        fs = {}
        for m in MS:
            f = os.path.join(OUT, f"fam_{fname}_{m}.npz")
            if not os.path.exists(f): continue
            z = np.load(f); out = z["out"]; par = z["params"]
            fs[m] = {"f": int(out[:, 5].max()), "edge": int((out[:, 0] == -1).sum()), "tmax": int((out[:, 0] == 0).sum()),
                     "n": int(out.shape[0])}
            addc(out, fname, lambda i, m=m, par=par: [m] + par[i].tolist())
        if not fs: continue
        fm = {m: v["f"] for m, v in fs.items()}
        A = None
        if all(m in fm for m in (16, 32, 64, 128, 256)):
            seq = [fm[m] for m in (16, 32, 64, 128, 256)]
            A = bool(all(seq[i] < seq[i + 1] for i in range(4)) and fm[256] >= 2 * fm[32])
        res["families"][fname] = {"by_m": {str(m): v for m, v in fs.items()}, "A_candidate": A}
    for n in NSZ:
        fl = sorted(glob.glob(os.path.join(OUT, f"anneal_{n}_b*.npz")))
        fl = [f for f in fl if not f.endswith(".ckpt.npz")]
        if not fl: continue
        best = []; nimp = 0; over = 0
        for f in fl:
            z = np.load(f)
            for r in range(len(z["ids"])):
                best.append(int(z["fb"][r]))
                k = min(int(z["imp_n"][r]), CAP); nimp += k; over += max(0, int(z["imp_n"][r]) - CAP)
                if int(z["imp_n"][r]) > CAP:        # 最良が記録の外にあるときだけ、最良を別に入れる
                    cand.append((int(z["fb"][r]), f"anneal{n}", [int(z["ids"][r]), "best"], z["ob"][r].tolist()))
                for j in range(k):
                    cand.append((int(z["imp_f"][r, j]), f"anneal{n}", [int(z["ids"][r]), "imp", int(z["imp_s"][r, j])],
                                 z["imp_o"][r, j].tolist()))
        res["anneal"][str(n)] = {"runs": len(best), "max": max(best), "best_by_run": best, "improvements_stored": nimp,
                                 "improvements_dropped": over}
    cand.sort(key=lambda c: -c[0])
    top = cand[:1000]
    mx = top[0][0] if top else -1
    anyA = any(v["A_candidate"] for v in res["families"].values())
    res["verdict"] = "A" if anyA else ("B" if mx > 272 else "C")
    res["overall_max"] = mx; res["overall_max_source"] = top[0][1:3] if top else None
    ks = [c[3][7] for c in top if c[3] is not None]
    res["top1000_k_hist"] = {str(k): ks.count(k) for k in sorted(set(ks))}
    res["top1000_types"] = {str(t): sum(1 for c in top if c[3] is not None and c[3][6] == t) for t in range(4)}
    json.dump(res, open(os.path.join(OUT, "judge.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    json.dump(top, open(os.path.join(OUT, "top1000.json"), "w", encoding="utf-8"))
    print(json.dumps({k: res[k] for k in ("verdict", "overall_max", "overall_max_source", "q0_max")}, ensure_ascii=False))
    for fname, v in res["families"].items():
        print(fname, {m: x["f"] for m, x in v["by_m"].items()}, "A_candidate", v["A_candidate"])


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "ref": ref()
    elif c == "q0": q0()
    elif c == "q0check": q0check()
    elif c == "fam": fam(sys.argv[2])
    elif c == "rate": rate()
    elif c == "anneal": anneal_n(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else None)
    elif c == "judge": judge()
