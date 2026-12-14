"""paper4：B = 1 での T2 の有限の確かめ（PREREG_T2B1.md、設計 b1-proof-design.md）。リポジトリの根から実行する。
  python paper4/b1check.py check          -> §5 の確認
  python paper4/b1check.py p2 [k0]         -> P2（τ(q) < T0 のすべての q）
  python paper4/b1check.py p3 [k0] [h...]  -> P3（22 個の h で O_0, O_1, O_2 と (i)〜(iv)）
  python paper4/b1check.py report          -> 集計
"""
import sys, os, json, time
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fate_confirm import tables  # noqa: E402
import island_lemma as IL  # noqa: E402

OUT = os.environ.get("B1_OUT", os.path.join(ROOT, "paper4", "out_b1"))
G = 8192; EDGE = G // 2 - 200; TMAX = 40_000_000; NTH = 12
M0 = 116; P = 104; L22 = 22; RHO = 17; LL = 4 + 2 * RHO
T_PER = 10040; TB = 30000
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
os.makedirs(OUT, exist_ok=True)

# 出力の欄
C_ST, C_TC, C_GMAX, C_SIG, C_V, C_A, C_NA, C_TAU1, C_VIOL, C_TEND, C_AVEND, C_CR = range(12); NC = 12


def log(s):
    with open(os.path.join(OUT, "run.log"), "a", encoding="utf-8") as f: f.write(s + "\n")
    print(s, flush=True)


def atomic_savez(path, **kw):
    tmp = path + ".tmp.npz"; np.savez_compressed(tmp, **kw); os.replace(tmp, path)


def blank_data(T=TB + 2 * P):
    turns, pos, gaps, col = IL.blank(T)
    w = np.array(turns[TB:TB + P], np.int64)
    x = y = d = 0; c = {}
    for t in range(TB):
        v = c.get((x, y), 0); d = (d + 1) % 4 if v == 0 else (d + 3) % 4; c[(x, y)] = 1 - v; x += DX[d]; y += DY[d]
    db = d                                                   # 手 30,000 の前の向き
    F = sorted(set((pos[t][0] - pos[TB][0], pos[t][1] - pos[TB][1]) for t in range(TB, TB + P)))
    FX = np.zeros((4, len(F)), np.int64); FY = np.zeros((4, len(F)), np.int64); VX = np.zeros(4, np.int64); VY = np.zeros(4, np.int64)
    for r in range(4):
        for i, (fx, fy) in enumerate(F):
            a, b = fx, fy
            for _ in range(r): a, b = -b, a                  # 向き d → d + 1 は (x, y) → (−y, x)
            FX[r, i] = a; FY[r, i] = b
        a, b = -2, 2
        for _ in range(r): a, b = -b, a
        VX[r] = a; VY[r] = b
    return w, db, FX, FY, VX, VY


def first_visits(T):
    x = y = d = 0; c = {}; first = {}
    for t in range(T):
        if (x, y) not in first: first[(x, y)] = t
        v = c.get((x, y), 0); d = (d + 1) % 4 if v == 0 else (d + 3) % 4; c[(x, y)] = 1 - v; x += DX[d]; y += DY[d]
    return first


@njit(cache=True)
def cert_ok(g, lv, x, y, d, t, db, FX, FY, VX, VY, bx0, bx1, by0, by1):
    """補題Eの証明書：前方の帯の中に、黒で直前 116 手に訪れていないマスが無いこと。"""
    o = G // 2; r = (d - db) & 3; nF = FX.shape[1]
    vx = VX[r]; vy = VY[r]
    k = 0
    while True:
        allpast = True
        for i in range(nF):
            cx = x + FX[r, i] + k * vx; cy = y + FY[r, i] + k * vy
            if (vx > 0 and cx > bx1) or (vx < 0 and cx < bx0) or (vy > 0 and cy > by1) or (vy < 0 and cy < by0):
                continue                                     # 箱を進む向きに抜けた：この先も箱の外（白）
            allpast = False
            if cx < bx0 or cx > bx1 or cy < by0 or cy > by1: continue
            if g[o + cy, o + cx] == 1:
                l = lv[o + cy, o + cx]
                if not (l >= 0 and t - l <= M0): return False
        if allpast: return True
        k += 1


@njit(cache=True)
def run1(g, lv, qx, qy, hasq, cont, legal, w, db, FX, FY, VX, VY, tmax, out, tr, ntr):
    """黒1個（qx, qy）の軌道を、補題Eの証明書が出るまで走らせる。tr に手ごとの記録（ntr 手まで）。"""
    o = G // 2
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; cur = 0
    lens = np.zeros(P, np.int64); nl = np.zeros(P, np.int64)
    bx0 = 0; bx1 = 0; by0 = 0; by1 = 0
    if hasq:
        g[o + qy, o + qx] = 1
        bx0 = min(0, qx); bx1 = max(0, qx); by0 = min(0, qy); by1 = max(0, qy)
    viol = 0
    av = 0; gmax = -1; sig = 0; V = 0; A = 0; na = 0; tau1 = -1; st = 0; tc = -1
    t = 0
    while t < tmax:
        Lm = 0; ph = 0
        for p in range(P):
            if lens[p] > Lm: Lm = lens[p]; ph = p
        matched = Lm >= M0
        if st == 1:
            if not matched: viol += 1                       # 証明書の後の外れ（cont のとき）
        elif matched and ph == 0:
            if cert_ok(g, lv, x, y, d, t, db, FX, FY, VX, VY, bx0, bx1, by0, by1):
                st = 1; tc = t; out[C_CR] = (d - db) & 3
                if not cont: break
        c = g[o + y, o + x]; l = lv[o + y, o + x]
        if t < ntr:
            tr[t, 0] = x; tr[t, 1] = y; tr[t, 2] = 1 if matched else 0; tr[t, 3] = ph; tr[t, 4] = c; tr[t, 5] = l; tr[t, 6] = d; tr[t, 7] = V
        if l < 0:
            A += 1
            if cur < L22: av += 1
        if hasq and x == qx and y == qy and tau1 < 0: tau1 = t
        lv[o + y, o + x] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        tau = 1 if c == 0 else 0
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    if av > gmax: gmax = av
                    sig += av; na += 1; av = 0
            else:
                lastv = t; cur = 0; V += 1
        for p in range(P):
            q = p + 1 if p + 1 < P else 0
            nl[q] = (lens[p] + 1 if lens[p] < 1_000_000 else 1_000_000) if w[p] == tau else 0
        for p in range(P): lens[p] = nl[p]
        if d == 0: y -= 1
        elif d == 1: x += 1
        elif d == 2: y += 1
        else: x -= 1
        if x < bx0: bx0 = x
        if x > bx1: bx1 = x
        if y < by0: by0 = y
        if y > by1: by1 = y
        t += 1
        if abs(x) > EDGE or abs(y) > EDGE:
            if st != 1: st = -1
            break
    out[C_AVEND] = av                                       # 止めた時点の進行中の空白（証明書なら 0 のはず）
    if st != 1:
        if av > gmax: gmax = av                              # 終わらない空白
        sig += av
    out[C_ST] = st; out[C_TC] = tc if st == 1 else t; out[C_GMAX] = gmax; out[C_SIG] = sig; out[C_V] = V
    out[C_A] = A; out[C_NA] = na; out[C_TAU1] = tau1; out[C_VIOL] = viol; out[C_TEND] = t
    for yy in range(by0, by1 + 1):
        for xx in range(bx0, bx1 + 1):
            g[o + yy, o + xx] = 0; lv[o + yy, o + xx] = -1


@njit(parallel=True, cache=True)
def batch1(QX, QY, legal, w, db, FX, FY, VX, VY, tmax, out, cont=False):
    N = QX.size; tr = np.zeros((1, 8), np.int64)
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); lv = np.full((G, G), -1, np.int32)
        for i in range(th, N, NTH):
            run1(g, lv, QX[i], QY[i], True, cont, legal, w, db, FX, FY, VX, VY, tmax, out[i], tr, 0)


def eval_many(Q, legal, BD, tmax=TMAX, cont=False):
    w, db, FX, FY, VX, VY = BD
    Q = np.asarray(Q, np.int64).reshape(-1, 2); out = np.zeros((len(Q), NC), np.int64)
    batch1(np.ascontiguousarray(Q[:, 0]), np.ascontiguousarray(Q[:, 1]), legal, w, db, FX, FY, VX, VY, tmax, out, cont)
    return out


_G1 = {}


def eval_trace(q, legal, BD, ntr=4_000_000, tmax=TMAX, cont=False):
    """q = None なら黒なし（全部白）。cont なら証明書の後も端まで走らせ、外れを数える。"""
    w, db, FX, FY, VX, VY = BD
    if "g" not in _G1:
        _G1["g"] = np.zeros((G, G), np.uint8); _G1["lv"] = np.full((G, G), -1, np.int32)
    out = np.zeros(NC, np.int64); tr = np.zeros((ntr, 8), np.int64)
    hq = q is not None; qx, qy = (int(q[0]), int(q[1])) if hq else (0, 0)
    run1(_G1["g"], _G1["lv"], qx, qy, hq, cont, legal, w, db, FX, FY, VX, VY, tmax, out, tr, ntr)
    n = min(int(out[C_TC]), ntr)
    if ntr > 1 and out[C_ST] == 1 and int(out[C_TC]) > ntr: raise RuntimeError("記録が足りない")
    return out, tr[:n]


def naive_cert(col, lv, x, y, d, t, BD, box):
    """素朴な証明書：箱の中の黒いマスを1つずつ、前方の帯に入るかで調べる（cert_ok と別の書き方）。"""
    w, db, FX, FY, VX, VY = BD
    r = (d - db) % 4; vx, vy = int(VX[r]), int(VY[r])
    foot = {(x + int(FX[r, i]), y + int(FY[r, i])) for i in range(FX.shape[1])}
    for (cx, cy), c in col.items():
        if c != 1: continue
        if not (box[0] <= cx <= box[1] and box[2] <= cy <= box[3]): continue
        l = lv.get((cx, cy), -1)
        if l >= 0 and t - l <= M0: continue
        # (cx, cy) − k·v ∈ foot となる k ≥ 0 があるか
        for k in range(0, 100000):
            if (cx - k * vx, cy - k * vy) in foot: return False
            px, py = cx - k * vx, cy - k * vy
            if all(((vx > 0 and px < fx) or (vx < 0 and px > fx) or (vy > 0 and py < fy) or (vy < 0 and py > fy)) for fx, fy in foot):
                break
    return True


def naive1(q, legal, BD, tmax):
    """素朴な Python：run1 と同じ量と手ごとの記録。"""
    w, db, FX, FY, VX, VY = BD
    col = {} if q is None else {(int(q[0]), int(q[1])): 1}; lv = {}
    if q is None: q = (10 ** 9, 10 ** 9)
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; lens = [0] * P
    bx0, bx1, by0, by1 = (0, 0, 0, 0) if q[0] == 10 ** 9 else (min(0, q[0]), max(0, q[0]), min(0, q[1]), max(0, q[1]))
    av = 0; gmax = -1; sig = 0; V = 0; A = 0; na = 0; tau1 = -1; st = 0; tc = -1; tr = []
    t = 0
    while t < tmax:
        Lm = max(lens); ph = lens.index(Lm) if Lm > 0 else 0
        matched = Lm >= M0
        if matched and ph == 0:
            ok = naive_cert(col, lv, x, y, d, t, BD, (bx0, bx1, by0, by1))
            if ok: st = 1; tc = t; break
        c = col.get((x, y), 0); l = lv.get((x, y), -1)
        tr.append((x, y, 1 if matched else 0, ph, c, l, d, V))
        if l < 0:
            A += 1
            if cur < L22: av += 1
        if (x, y) == (q[0], q[1]) and tau1 < 0: tau1 = t
        lv[(x, y)] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023; tau = 1 if c == 0 else 0
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4; col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22: gmax = max(gmax, av); sig += av; na += 1; av = 0
            else: lastv = t; cur = 0; V += 1
        lens = [(lens[(p - 1) % P] + 1) if w[(p - 1) % P] == tau else 0 for p in range(P)]
        x += DX[d]; y += DY[d]
        bx0, bx1, by0, by1 = min(bx0, x), max(bx1, x), min(by0, y), max(by1, y)
        t += 1
        if abs(x) > EDGE or abs(y) > EDGE: st = -1; break
    avend = av
    if st != 1: gmax = max(gmax, av); sig += av
    out = [st, tc if st == 1 else t, gmax, sig, V, A, na, tau1, 0, t, avend, (d - db) % 4 if st == 1 else 0]
    return np.array(out, np.int64), np.array(tr, np.int64).reshape(-1, 8)


# ---------------------------------------------------------------- 解析（P3）
def a_of(x, y): return -np.asarray(x) + np.asarray(y)


def segments(tr):
    """出来事（位相が一致していない手と、外れた手）と脚に分ける。返り値：[(kind, s, e)]、kind は 'E' か 'L'。"""
    m = tr[:, 2].astype(bool); n = len(m)
    ev = ~m.copy()
    ev[:-1] |= m[:-1] & ~m[1:]                               # 外れた手（その手は一致、次の手で一致が切れる）
    segs = []; s0 = 0
    for t in range(1, n + 1):
        if t == n or ev[t] != ev[s0]:
            segs.append(("E" if ev[s0] else "L", s0, t)); s0 = t
    return segs


def board_at(tr, q, s):
    """手 s の前の盤（黒いマスの集合）を、記録から作り直す。"""
    blk = set() if q is None else {(int(q[0]), int(q[1]))}
    for t in range(s):
        c = (int(tr[t, 0]), int(tr[t, 1]))
        if c in blk: blk.discard(c)
        else: blk.add(c)
    return blk


def analyze(tr, out, q):
    """O_{k₀} の (i)〜(iv) の確かめ（設計 §3、事前登録 §2.3）。"""
    a = a_of(tr[:, 0], tr[:, 1]); segs = segments(tr); aq = int(-q[0] + q[1]); amid = aq / 2
    Vb = np.append(tr[:, 7], out[C_V])
    ev_o = [(s, e) for k, s, e in segs if k == "E" and a[s:e].mean() < amid]
    ev_f = [(s, e) for k, s, e in segs if k == "E" and a[s:e].mean() >= amid]
    A1 = max(int(a[s:e].max()) for s, e in ev_o) if ev_o else -10 ** 9
    A2 = min(int(a[s:e].min()) for s, e in ev_f) if ev_f else 10 ** 9
    lo, hi = A1 + RHO, A2 - RHO
    res = dict(A1=A1, A2=A2, gap_ok=bool(A2 - A1 >= LL), n_ev_o=len(ev_o), n_ev_f=len(ev_f),
               ev_V=[int(Vb[e] - Vb[s]) for k, s, e in segs if k == "E"],
               leg_V=int(sum(int(Vb[e] - Vb[s]) for k, s, e in segs if k == "L")),
               legs=[], ok_ii=True, ok_iv=True, orth=[])
    nseg = len(segs)
    for i, (k, s, e) in enumerate(segs):
        if k != "L": continue
        amin, amax = int(a[s:e].min()), int(a[s:e].max())
        inmid = amax > lo and amin < hi
        last = (i == nseg - 1)
        drift = (int(tr[s + P, 0] - tr[s, 0]), int(tr[s + P, 1] - tr[s, 1])) if e - s > P else None
        cross = amin <= lo and amax >= hi
        leg = dict(s=int(s), e=int(e), amin=amin, amax=amax, inmid=bool(inmid), last=last, drift=drift, cross=bool(cross))
        if inmid:
            axial = drift in ((-2, 2), (2, -2))
            if not axial:
                res["orth"].append(dict(s=int(s), last=last)); res["ok_ii"] &= last
            elif not (cross or last):
                res["ok_ii"] = False
            # (iv)：脚の出発時の盤が、脚が中の区間で読むマスで v 周期
            blk = board_at(tr, q, s); bad = 0; nchk = 0
            for t in range(s, e):
                c = (int(tr[t, 0]), int(tr[t, 1])); ac = a[t]
                if lo < ac and ac + 4 < hi:
                    nchk += 1
                    if (c in blk) != ((c[0] - 2, c[1] + 2) in blk): bad += 1
            leg["iv_checked"] = nchk; leg["iv_bad"] = bad
            if bad: res["ok_iv"] = False
        res["legs"].append(leg)
    res["ok_i"] = True                                       # A₁・A₂ の定義により、中の区間に出来事の読みは無い
    res["closed"] = bool(res["gap_ok"] and res["ok_ii"] and res["ok_iv"] and out[C_ST] == 1)
    return res, segs


def compress(tr, segs):
    """対応の検査のための縮約：出来事は (曲がりの列, 始めの位置, 始めの向き)、脚は長さ。"""
    items = []
    for k, s, e in segs:
        if k == "E":
            items.append(("E", tuple((tr[s:e, 4] == 0).astype(np.int8).tolist()), int(tr[s, 0]), int(tr[s, 1]), int(tr[s, 6])))
        else:
            items.append(("L", e - s, int(tr[s, 0]), int(tr[s, 1])))
    return items


def correspond(I0, I1, i, amid):
    """O_{k₀+i} が O_{k₀} の予言どおりか：出来事は一致（原点側）か i·v の平行移動（遠い側）、脚は同じ長さか 104·i 長い。"""
    if len(I0) != len(I1): return False, "項目の数が違う"
    for n, (u, w_) in enumerate(zip(I0, I1)):
        if u[0] != w_[0]: return False, f"{n}: 種類"
        if u[0] == "E":
            if u[1] != w_[1] or u[4] != w_[4]: return False, f"{n}: 出来事の曲がりの列"
            sh = (w_[2] - u[2], w_[3] - u[3])
            side = "o" if (-u[2] + u[3]) < amid else "f"
            if side == "o" and sh != (0, 0): return False, f"{n}: 原点側の出来事の位置"
            if side == "f" and sh != (-2 * i, 2 * i): return False, f"{n}: 遠い側の出来事の位置"
        else:
            if w_[1] - u[1] not in (0, P * i): return False, f"{n}: 脚の長さ {u[1]} → {w_[1]}"
    return True, ""


# ---------------------------------------------------------------- 場合の集合
def blank_first(T=60000):
    return first_visits(T)


def h_set(first, k0):
    T0 = T_PER + P * k0
    return sorted([p for p, t in first.items() if T0 <= t < T0 + P], key=lambda p: first[p])


def p2_set(first, k0):
    T0 = T_PER + P * k0
    return sorted([p for p, t in first.items() if t < T0], key=lambda p: first[p])


def fill_arrays(tr, q, s):
    """手 s の前の盤と最後の訪問を、_G1 の配列に入れる（証明書の負の試験用）。"""
    g, lv = _G1["g"], _G1["lv"]; o = G // 2
    if q is not None: g[o + q[1], o + q[0]] = 1
    for t in range(s):
        x, y = int(tr[t, 0]), int(tr[t, 1]); g[o + y, o + x] ^= 1; lv[o + y, o + x] = t
    return g, lv


def clear_arrays():
    _G1["g"][:] = 0; _G1["lv"][:] = -1


def legal_arr():
    return np.ascontiguousarray(tables()[0])


def cmd_check():
    legal = legal_arr(); BD = blank_data(); res = {}
    w, db, FX, FY, VX, VY = BD
    # 1. 全部白：証明書、空白の最大、証明書の後に外れない
    out, tr = eval_trace(None, legal, BD)
    res["blank"] = dict(st=int(out[C_ST]), tc=int(out[C_TC]), gmax=int(out[C_GMAX]), V=int(out[C_V]))
    outc, _ = eval_trace(None, legal, BD, cont=True, ntr=1)
    res["blank_cont"] = dict(st=int(outc[C_ST]), tc=int(outc[C_TC]), tend=int(outc[C_TEND]), viol=int(outc[C_VIOL]))
    log(f"全部白：{res['blank']}、端まで続けて {res['blank_cont']}")
    # 2. 初訪問の並びの周期性（10,040 から 60,000 まで）と、過渡の箱を抜けたこと
    first = blank_first(60000); byt = {t: p for p, t in first.items()}
    per = all(first.get((p[0] - 2, p[1] + 2)) == t + P for p, t in first.items() if T_PER <= t < 60000 - 2 * P)
    xs = [p[0] for p, t in first.items() if t < T_PER]; ys = [p[1] for p, t in first.items() if t < T_PER]
    pend = byt[max(t for t in byt if t < 60000)]
    res["first_periodic"] = bool(per); res["transient_box"] = [min(xs), max(xs), min(ys), max(ys)]; res["pos_at_60000"] = pend
    log(f"初訪問の周期性 {per}、過渡の箱 {res['transient_box']}、60,000 手の位置 {pend}")
    # 3. 証明書の負の試験：全部白の証明書の手で、前方の帯の中（窓の外）に黒1個 → 出ない、帯のすぐ外 → 出る
    tc = int(out[C_TC]); x, y, d = int(tr[tc - 1, 0]), int(tr[tc - 1, 1]), int(tr[tc - 1, 6])
    d = (d + 1) % 4 if int(tr[tc - 1, 4]) == 0 else (d + 3) % 4   # 記録の向きは曲がる前：手 tc の前の向きに直す
    x += DX[d]; y += DY[d]                                   # 手 tc で読むマス
    r = (d - db) % 4; foot = {(x + int(FX[r, i]), y + int(FY[r, i])) for i in range(FX.shape[1])}
    vx, vy = int(VX[r]), int(VY[r])
    inband = (x + int(FX[r, 0]) + 30 * vx, y + int(FY[r, 0]) + 30 * vy)
    band30 = {(f[0] + 30 * vx, f[1] + 30 * vy) for f in foot}
    outside = None
    for dd in range(1, 41):
        cand = (inband[0] + dd, inband[1] + dd)
        if all((cand[0] - k * vx, cand[1] - k * vy) not in foot for k in range(0, 200)): outside = cand; break
    tests = {}
    for name, cell in (("in", inband), ("out", outside)):
        g, lv = fill_arrays(tr, None, tc); o = G // 2
        g[o + cell[1], o + cell[0]] = 1
        box = (min(-60, cell[0], x), max(60, cell[0], x), min(-60, cell[1], y), max(60, cell[1], y))
        ok_nb = bool(cert_ok(g, lv, x, y, d, tc, db, FX, FY, VX, VY, box[0], box[1], box[2], box[3]))
        col = {}; lvd = {}
        for t in range(tc):
            c = (int(tr[t, 0]), int(tr[t, 1])); col[c] = 1 - col.get(c, 0); lvd[c] = t
        col[cell] = 1
        ok_nv = naive_cert(col, lvd, x, y, d, tc, BD, box)
        clear_arrays(); tests[name] = (ok_nb, ok_nv)
    res["neg_test"] = dict(inband=tests["in"], outside=tests["out"], cells=[inband, outside])
    log(f"証明書の負の試験：帯の中 → (numba, 素朴) {tests['in']}（どちらも False が正しい）、帯のすぐ外 → {tests['out']}（True が正しい）")
    # 4. 素朴な Python と突き合わせ（P2 から 10、P3 の h から 10、手の上限 150,000）
    k0 = 128; P2 = p2_set(first, k0); H = h_set(first, k0)
    rng = np.random.default_rng(7)
    sample = [P2[i] for i in rng.choice(len(P2), 10, replace=False)] + H[:10]
    nm = 0
    for qq in sample:
        o1, t1 = eval_trace(qq, legal, BD, tmax=150_000, ntr=150_001)
        o2, t2 = naive1(qq, legal, BD, 150_000)
        same = bool(np.array_equal(o1, o2) and np.array_equal(t1, t2[:len(t1)]) and len(t1) == len(t2))
        nm += same
        if not same: log(f"  不一致 q={qq}: {o1.tolist()} / {o2.tolist()}")
    res["naive"] = f"{nm}/{len(sample)}"; log(f"素朴な Python との一致 {nm}/{len(sample)}")
    # 5. 路線6の黒1個（144 マス、j = 64・128）
    import t2search as T2S
    rr = {}
    for j in (64, 128):
        with np.load(os.path.join(ROOT, "paper4", "out_t2reflect", f"screen_b1_j{j}.npz")) as z: ro = z["out"]
        an = T2S.anchor(j); Q = [(an[0] + n % 12 - 6, an[1] + n // 12 - 6) for n in range(144)]
        ob = eval_many(Q, legal, BD)
        okV = int((ob[:, C_V] == ro[:, T2S.F_V]).sum()); okG = int((ob[:, C_GMAX] == ro[:, T2S.F_GMAX]).sum())
        rr[j] = dict(cert=int((ob[:, C_ST] == 1).sum()), route6_confirmed=int((ro[:, 0] == 2).sum()), V_equal=okV, Gmax_equal=okG,
                     Gmax_max=int(ob[:, C_GMAX].max()))
        log(f"路線6 黒1個 j={j}: {rr[j]}")
    res["route6"] = rr
    # 6. 窓の番号 35（j = 128）の出来事ごとの V
    an = T2S.anchor(128); q35 = (an[0] + 35 % 12 - 6, an[1] + 35 // 12 - 6)
    o35, t35 = eval_trace(q35, legal, BD)
    r35, _ = analyze(t35, o35, q35)
    res["win35"] = dict(ev_V=r35["ev_V"], leg_V=r35["leg_V"], V=int(o35[C_V]))
    log(f"窓の番号 35：出来事の V {r35['ev_V']}、脚の V {r35['leg_V']}、合計 {int(o35[C_V])}")
    with open(os.path.join(OUT, "check.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)


def cmd_p2(k0):
    legal = legal_arr(); BD = blank_data(); first = blank_first(60000 if k0 <= 300 else T_PER + P * k0 + 2000)
    Q = p2_set(first, k0); n = len(Q); CH = 240
    f = os.path.join(OUT, f"p2_k{k0}.npz")
    if os.path.exists(f): log(f"p2 k0={k0}: もうある"); return
    log(f"p2 k0={k0}: {n} 配置")
    nch = (n + CH - 1) // CH
    for k in range(nch):
        fc = os.path.join(OUT, f"p2_k{k0}_c{k}.npz")
        if os.path.exists(fc): continue
        t0 = time.time(); lo, hi = k * CH, min(n, (k + 1) * CH)
        ob = eval_many(Q[lo:hi], legal, BD)
        atomic_savez(fc, out=ob, q=np.array(Q[lo:hi], np.int64))
        log(f"p2 塊 {k + 1}/{nch}: {time.time() - t0:.1f}s 証明書 {int((ob[:, C_ST] == 1).sum())}/{hi - lo} "
            f"空白の最大 {int(ob[:, C_GMAX].max())} V の最大 {int(ob[:, C_V].max())} 手の最大 {int(ob[:, C_TC].max())}")
    po, pq = [], []
    for k in range(nch):
        with np.load(os.path.join(OUT, f"p2_k{k0}_c{k}.npz")) as z: po.append(z["out"]); pq.append(z["q"])
    atomic_savez(f, out=np.concatenate(po), q=np.concatenate(pq))
    for k in range(nch): os.remove(os.path.join(OUT, f"p2_k{k0}_c{k}.npz"))
    log(f"p2 k0={k0}: まとめて保存")


def run_h(h, hi, k0, legal, BD, first):
    """h（k₀ の基準の 22 マスの番号 hi）で O_{k₀}, O_{k₀+1}, O_{k₀+2} を走らせ、確かめる。"""
    v = (-2, 2); res = dict(h=list(h), hi=hi, k0=k0)
    o0, t0 = eval_trace(h, legal, BD)
    r0, s0 = analyze(t0, o0, h); I0 = compress(t0, s0)
    amid = (-h[0] + h[1]) / 2
    res.update(st=int(o0[C_ST]), tc=int(o0[C_TC]), gmax=int(o0[C_GMAX]), V=int(o0[C_V]), sig=int(o0[C_SIG]), tau1=int(o0[C_TAU1]),
               analysis=r0)
    corr = []
    for i in (1, 2):
        qi = (h[0] + v[0] * i, h[1] + v[1] * i)
        oi, ti = eval_trace(qi, legal, BD)
        ri, si = analyze(ti, oi, qi); Ii = compress(ti, si)
        ok, why = correspond(I0, Ii, i, amid)
        corr.append(dict(i=i, ok=ok, why=why, gmax=int(oi[C_GMAX]), V=int(oi[C_V]), st=int(oi[C_ST]), tc=int(oi[C_TC]),
                         dtc=int(oi[C_TC] - o0[C_TC])))
    res["corr"] = corr
    res["closed"] = bool(r0["closed"])
    return res


def cmd_p3(k0, only=None):
    legal = legal_arr(); BD = blank_data(); first = blank_first(T_PER + P * (k0 + 3) + 2000)
    H = h_set(first, k0)
    assert len(H) == L22, len(H)
    for hi, h in enumerate(H):
        if only is not None and hi not in only: continue
        f = os.path.join(OUT, f"p3_k{k0}_h{hi}.json")
        if os.path.exists(f): continue
        t0 = time.time(); r = run_h(h, hi, k0, legal, BD, first)
        tmp = f + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh: json.dump(r, fh, ensure_ascii=False, default=str)
        os.replace(tmp, f)
        a = r["analysis"]
        log(f"p3 k0={k0} h{hi} {tuple(h)}: {time.time() - t0:.1f}s 証明書 {r['st']} 手 {r['tc']} 空白の最大 {r['gmax']} V {r['V']} "
            f"A1 {a['A1']} A2 {a['A2']} (iii) {a['gap_ok']} (ii) {a['ok_ii']} (iv) {a['ok_iv']} 直交 {len(a['orth'])} 脚の V {a['leg_V']} "
            f"閉じた {r['closed']} 対応 {[c['ok'] for c in r['corr']]} 手の差 {[c['dtc'] for c in r['corr']]}")


# ---------------------------------------------------------------- 事後の確かめ（事前登録の外。閉じた判定の規則は変えない）
def cmd_post(k0=128):
    legal = legal_arr(); BD = blank_data(); w, db, FX, FY, VX, VY = BD; res = {}
    first = blank_first(T_PER + P * (k0 + 3) + 2000); H = h_set(first, k0)
    # A. 証明書の手の向きと、前方の帯の足跡の a の範囲（O_{k₀}）
    fin = []
    for hi, h in enumerate(H):
        out, tr = eval_trace(h, legal, BD); tc = int(out[C_TC])
        x, y, d, c = int(tr[tc - 1, 0]), int(tr[tc - 1, 1]), int(tr[tc - 1, 6]), int(tr[tc - 1, 4])
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4; x += DX[d]; y += DY[d]; r = (d - db) % 4
        fa = [-(x + int(FX[r, i])) + (y + int(FY[r, i])) for i in range(FX.shape[1])]
        r0, segs = analyze(tr, out, h)
        last = segs[-1]; prev_ev = segs[-2]
        side = "遠い端" if a_of(tr[prev_ev[1]:prev_ev[2], 0], tr[prev_ev[1]:prev_ev[2], 1]).mean() >= (-h[0] + h[1]) / 2 else "原点側"
        fin.append(dict(hi=hi, v=(int(VX[r]), int(VY[r])), foot_a=(min(fa), max(fa)), A1=r0["A1"], A2=r0["A2"],
                        last_len=int(last[2] - last[1]), after=side))
        log(f"事後A h{hi}: 証明書の向き {fin[-1]['v']} 足跡の a {fin[-1]['foot_a']} A1 {r0['A1']} A2 {r0['A2']} 直前の出来事 {side} 最後の脚の長さ {fin[-1]['last_len']}")
    res["final_dir"] = fin
    # B. 独立のコード（t2search の eval2）との突き合わせ：P2 の上位3配置と、Q0 の B = 1 の 25 マス
    import t2search as T2S
    z = np.load(os.path.join(OUT, f"p2_k{k0}.npz")); o2, q2 = z["out"], z["q"]
    idx = {tuple(map(int, q)): i for i, q in enumerate(q2)}
    cells = [(-4, -8), (-13, -6), (12, 1)] + [(b % 5 - 2, b // 5 - 2) for b in range(25)]
    ot = T2S.eval2([np.array([c], np.int64) for c in cells], legal)
    cmp = []
    for c, row in zip(cells, ot):
        i = idx.get(c); mine = (int(o2[i, C_GMAX]), int(o2[i, C_V])) if i is not None else None
        cmp.append(dict(q=c, t2search=(int(row[T2S.F_GMAX]), int(row[T2S.F_V]), int(row[T2S.F_STATUS])), b1=mine))
    nok = sum(1 for e in cmp if e["b1"] is not None and e["b1"] == e["t2search"][:2])
    res["t2search"] = cmp
    log(f"事後B t2search との一致 {nok}/{len(cmp)}、上位3 {[ (e['q'], e['t2search'], e['b1']) for e in cmp[:3]]}、"
        f"Q0 の 25 マスの空白の最大 {max(e['t2search'][0] for e in cmp[3:])}（P2 側 {max(e['b1'][0] for e in cmp[3:] if e['b1'])}）、P2 に無いマス {[e['q'] for e in cmp if e['b1'] is None]}")
    # C. 証明書で止めたときの進行中の空白（C_AVEND を足して全部走らせ直す。証明書の手で cur ≥ 22 なら 0）
    Qall = [tuple(map(int, q)) for q in q2] + H
    oa = eval_many(Qall, legal, BD); ob, _ = eval_trace(None, legal, BD)
    same = bool(np.array_equal(oa[:len(q2), :C_TEND], o2[:, :C_TEND]))
    bad = int((oa[:, C_AVEND] > 0).sum()) + int(ob[C_AVEND] > 0)
    res["av_at_cert"] = dict(nonzero=bad, max=int(max(oa[:, C_AVEND].max(), ob[C_AVEND])), p2_rerun_same=same)
    log(f"事後C 証明書の手で進行中の空白：0 でない本数 {bad}（全部白・P2・P3 の {1 + len(Qall)} 本）、P2 の走らせ直しが前と同じ {same}")
    # D. 負の対照：(iii) が小さい k₀ で落ちるか、correspond が間違った i で落ちるか
    neg = []
    for kk in (0, 1, 2, 4, 8):
        Hk = h_set(first, kk); fails = 0
        for h in Hk:
            out, tr = eval_trace(h, legal, BD); r0, _ = analyze(tr, out, h); fails += not r0["gap_ok"]
        neg.append(dict(k0=kk, gap_fail=fails, n=len(Hk)))
    h = H[0]; o0, t0 = eval_trace(h, legal, BD); r0, s0 = analyze(t0, o0, h); I0 = compress(t0, s0)
    q1 = (h[0] - 2, h[1] + 2); o1, t1 = eval_trace(q1, legal, BD); _, s1 = analyze(t1, o1, q1); I1 = compress(t1, s1)
    wrong = correspond(I0, I1, 2, (-h[0] + h[1]) / 2); right = correspond(I0, I1, 1, (-h[0] + h[1]) / 2)
    res["neg"] = dict(gap=neg, corr_wrong_i=wrong, corr_right_i=right)
    log(f"事後D (iii) の負の対照 {neg}、対応の検査 間違った i → {wrong}、正しい i → {right}")
    with open(os.path.join(OUT, "post.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)


# ---------------------------------------------------------------- 証明の定数（b1-proof-notes.md）
def blank_pos(T):
    x = y = d = 0; c = {}; P_ = np.zeros((T, 2), np.int64)
    for t in range(T):
        P_[t] = (x, y)
        v = c.get((x, y), 0); d = (d + 1) % 4 if v == 0 else (d + 3) % 4; c[(x, y)] = 1 - v; x += DX[d]; y += DY[d]
    return P_


def cmd_consts(k0=128):
    legal = legal_arr(); BD = blank_data(); w, db, FX, FY, VX, VY = BD; res = {}
    TC = 10136; TE = TC + P                                  # 全部白の証明書の手と、その 1 周期後
    T = T_PER + P * (k0 + 4) + 4000; bp = blank_pos(T); ab = -bp[:, 0] + bp[:, 1]
    per = bool(np.all(bp[TC + P:] - bp[TC:-P] == np.array([-2, 2])))
    astar = int(ab[:TE].max()) + 1
    def mfut(t): return int(ab[t:t + P].min())              # 手 t 以後の a の最小（周期で a は 4 ずつ増えるので 1 周期で足りる）
    T0 = T_PER + P * k0
    res.update(periodic_from_TC=per, astar=astar, m_T0=mfut(T0), P3_decomp=bool(mfut(T0) >= astar + 4))
    log(f"定数：位置の周期性（手 {TC} から）{per}、a* = {astar}、手 T0 以後の a の最小 {mfut(T0)}（a* + 4 以上か {mfut(T0) >= astar + 4}）")
    first = blank_first(T); H = h_set(first, k0); rows = []
    for hi, h in enumerate(H):
        out, tr = eval_trace(h, legal, BD); segs = segments(tr); a = a_of(tr[:, 0], tr[:, 1]); tc = int(out[C_TC])
        tau = int(out[C_TAU1]); mt = mfut(tau)
        x, y, d, c = int(tr[tc - 1, 0]), int(tr[tc - 1, 1]), int(tr[tc - 1, 6]), int(tr[tc - 1, 4])
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4; x += DX[d]; y += DY[d]; r = (d - db) % 4
        fa = [-(x + int(FX[r, i])) + (y + int(FY[r, i])) for i in range(FX.shape[1])]; vdir = (int(VX[r]), int(VY[r]))
        E = [(s, e) for k, s, e in segs if k == "E"]; Lg = [(s, e) for k, s, e in segs if k == "L"]
        row = dict(hi=hi, tau=tau, m_tau=mt, n_ev=len(E), dir=vdir, foot=(min(fa), max(fa)), cert=int(out[C_ST]), tc_minus_tau=tc - tau)
        if len(E) == 2:                                      # 出発と遠い端だけ（命題F）
            mB = int(a[tau:tc].min())
            band_ok = vdir != (2, -2) and min(fa) >= astar
            row.update(kind="F", minB=mB, ok=bool(mB >= astar and band_ok and out[C_ST] == 1 and tc - tau >= 116))
        else:                                                # 帰りの渡りあり（命題R）
            (s1, e1) = E[1]; (s, e) = Lg[1]; (e2, _) = E[2]
            AF = int(a[tau:s].min()); leg = np.arange(s, e)
            per_leg = bool(np.all(tr[s + P:e, :2] - tr[s:e - P, :2] == np.array([2, -2])))
            C3 = int(a[s:s + P].min()); C4 = int(a[e - P:e].max())
            hiZ = min(AF, mt); cov = all(any(astar <= a[t] < hiZ for t in range(s + rr, e, P)) for rr in range(P))
            aO = max(int(a[e - 116:tc].max()), max(fa))
            row.update(kind="R", AF=AF, leg=(int(s), int(e)), leg_periodic=per_leg, C3=C3, C4=C4, Z=(astar, hiZ), coverage=cov, aO=aO,
                       ok=bool(AF >= astar and per_leg and C3 >= astar and C4 < astar and cov and aO < min(C3 + 4, AF, mt) and vdir in ((2, 2), (-2, -2)) and out[C_ST] == 1 and tc - e >= 116))
        rows.append(row); log(f"定数 h{hi}: {row}")
    res["h"] = rows; res["all_ok"] = bool(all(r["ok"] for r in rows) and res["P3_decomp"] and per)
    log(f"定数：すべて成り立つ {res['all_ok']}")
    with open(os.path.join(OUT, "consts.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)


def cmd_verify(k0=128, JS=(3, 50, 800)):
    """監査の前の追加の検査（事後）：証明書の後に端まで外れ 0（全本）、向きごとの負の試験、大きい j での命題 F・R の結論。"""
    legal = legal_arr(); BD = blank_data(); w, db, FX, FY, VX, VY = BD; res = {}
    first = blank_first(T_PER + P * (k0 + 4) + 4000); H = h_set(first, k0)
    z = np.load(os.path.join(OUT, f"p2_k{k0}.npz")); q2 = [tuple(map(int, q)) for q in z["q"]]
    # 1. 端まで続けて外れ 0（全部白・P2・P3）と、証明書の向きの本数
    oc = eval_many(q2 + H, legal, BD, cont=True); ob, _ = eval_trace(None, legal, BD, cont=True, ntr=1)
    allo = np.vstack([ob[None, :], oc])
    res["cont"] = dict(n=int(len(allo)), cert=int((allo[:, C_ST] == 1).sum()), viol_nonzero=int((allo[:, C_VIOL] > 0).sum()),
                       viol_max=int(allo[:, C_VIOL].max()), tend_min=int(allo[:, C_TEND].min()),
                       dir_counts={int(r): int((allo[:, C_CR] == r).sum()) for r in range(4)})
    log(f"検査1 端まで続けて：{res['cont']}")
    # 2. 向きごとの負の試験：各向きの1本で、証明書の手に帯の中（30 周期先）へ黒1個 → 出ない、帯の外 → 出る
    neg = {}
    for r in range(4):
        idx = [i for i in range(len(allo)) if allo[i, C_CR] == r and allo[i, C_ST] == 1]
        if not idx: neg[r] = "なし"; continue
        i = idx[0]; q = None if i == 0 else (q2 + H)[i - 1]
        out, tr = eval_trace(q, legal, BD); tc = int(out[C_TC])
        x, y, d, c = int(tr[tc - 1, 0]), int(tr[tc - 1, 1]), int(tr[tc - 1, 6]), int(tr[tc - 1, 4])
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4; x += DX[d]; y += DY[d]; rr = (d - db) % 4
        foot = {(x + int(FX[rr, i_]), y + int(FY[rr, i_])) for i_ in range(FX.shape[1])}; vx, vy = int(VX[rr]), int(VY[rr])
        inb = (x + int(FX[rr, 0]) + 30 * vx, y + int(FY[rr, 0]) + 30 * vy)
        lat = (-vy // 2, vx // 2)                            # 帯に直交する向き
        outb = None
        for dd in range(1, 41):
            cand = (inb[0] + dd * lat[0], inb[1] + dd * lat[1])
            if all((cand[0] - k * vx, cand[1] - k * vy) not in foot for k in range(0, 400)): outb = cand; break
        rs = []
        for cell in (inb, outb):
            g, lv = fill_arrays(tr, q, tc); o = G // 2; g[o + cell[1], o + cell[0]] = 1
            xs = [int(v_) for v_ in tr[:tc, 0]] + [cell[0], 0] + ([q[0]] if q else []); ys = [int(v_) for v_ in tr[:tc, 1]] + [cell[1], 0] + ([q[1]] if q else [])
            rs.append(bool(cert_ok(g, lv, x, y, d, tc, db, FX, FY, VX, VY, min(xs), max(xs), min(ys), max(ys)))); clear_arrays()
        neg[r] = dict(q=q, dir=(vx, vy), inband=rs[0], outside=rs[1])
    res["neg_dir"] = neg; log(f"検査2 向きごとの負の試験（帯の中は False、外は True が正しい）：{neg}")
    # 3. 大きい j で命題 F・R の結論を直接
    big = []
    for hi, h in enumerate(H):
        oX, tX = eval_trace(h, legal, BD); segs = segments(tX); E = [(s_, e_) for k, s_, e_ in segs if k == "E"]
        tau = int(oX[C_TAU1]); tcX = int(oX[C_TC])
        for j in JS:
            q = (h[0] - 2 * j, h[1] + 2 * j); oY, tY = eval_trace(q, legal, BD); tcY = int(oY[C_TC])
            if len(E) == 2:                                  # F 型：[τ, t_c] を j·v ずらして手ごとに
                D = 104 * j; a0, a1 = tX[tau:tcX], tY[tau + D:tcX + D]
                ok = tcY == tcX + D and len(a0) == len(a1) and \
                    np.array_equal(a1[:, 0], a0[:, 0] - 2 * j) and np.array_equal(a1[:, 1], a0[:, 1] + 2 * j) and \
                    np.array_equal(a1[:, 2:5], a0[:, 2:5]) and np.array_equal(a1[:, 6:8], a0[:, 6:8]) and \
                    np.array_equal(np.where(a0[:, 5] < 0, -1, a0[:, 5] + D), a1[:, 5])
            else:                                            # R 型：[e, t_c] を同じ位置で、時刻は 208j ずれ
                D = 208 * j; e = E[2][0]; a0, a1 = tX[e:tcX], tY[e + D:tcX + D]
                rec0 = np.where(a0[:, 5] < 0, -1, np.where(np.arange(e, tcX) - a0[:, 5] <= M0, 1, 0))
                rec1 = np.where(a1[:, 5] < 0, -1, np.where(np.arange(e + D, tcX + D) - a1[:, 5] <= M0, 1, 0))
                ok = tcY == tcX + D and len(a0) == len(a1) and np.array_equal(a1[:, [0, 1, 2, 3, 4, 6, 7]], a0[:, [0, 1, 2, 3, 4, 6, 7]]) and np.array_equal(rec0, rec1)
            ok = bool(ok and oY[C_GMAX] == oX[C_GMAX] and oY[C_V] == oX[C_V] and oY[C_ST] == 1)
            big.append(dict(hi=hi, j=j, ok=ok, tcX=tcX, tcY=tcY))
            if not ok: log(f"  検査3 不一致 h{hi} j={j}: t_c {tcX} → {tcY}")
    res["bigj"] = dict(n=len(big), ok=sum(b["ok"] for b in big))
    log(f"検査3 大きい j（{JS}）での命題 F・R の結論：{res['bigj']['ok']}/{res['bigj']['n']}")
    with open(os.path.join(OUT, "verify.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check": cmd_check()
    elif cmd == "p2": cmd_p2(int(sys.argv[2]) if len(sys.argv) > 2 else 128)
    elif cmd == "p3":
        k0 = int(sys.argv[2]) if len(sys.argv) > 2 else 128
        only = [int(x) for x in sys.argv[3:]] or None
        cmd_p3(k0, only)
    elif cmd == "verify": cmd_verify()
    elif cmd == "consts": cmd_consts(int(sys.argv[2]) if len(sys.argv) > 2 else 128)
    elif cmd == "post": cmd_post(int(sys.argv[2]) if len(sys.argv) > 2 else 128)
