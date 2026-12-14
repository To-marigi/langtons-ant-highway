"""paper4 (b2)（PREREG_T2spread.md、c48f64c）：B を固定して出来事の広がりが伸びる族の探索。
軌道の量（状態、V、G_max、終わりの手）は t2search.sim2（PREREG_T2search2.md の止める規則）で数える。
出来事・A・N・V_e・R_self・R_band は、同じ軌道を同じ手数だけ走らせ直す etrack で数える。
位相の一致は、直前 116 手の曲がり方（116 ビット）を、w の 104 個の位相の型と表で照らして判定する（island_track の lens と同じ判定）。
リポジトリの根から実行する。
  python paper4/t2spread.py check    -> §4 の確認
  python paper4/t2spread.py run      -> 全族（塊ごとに原子的に保存し、再開できる）。T2S_KILLAFTER=k で k 個目の保存の後に強制終了（試験用）
  python paper4/t2spread.py judge    -> §3 の判定
"""
import sys, os, time, json, itertools
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("T2S_OUT", os.path.join(ROOT, "paper4", "out_t2spread"))
os.environ["T2_OUT"] = OUT; os.environ["T2_STOP"] = "edge"
sys.path.insert(0, os.path.join(ROOT, "paper4"))
import t2search as T  # noqa: E402
import t2reflect as R  # noqa: E402
import island_lemma as IL  # noqa: E402
from fate_confirm import tables  # noqa: E402

M0 = 116; P = 104; NE = 32; NEF = 12; NS = 12; NTH = T.NTH; G2 = T.G2
CH = int(os.environ.get("T2S_CH", "2000"))
KILLAFTER = int(os.environ.get("T2S_KILLAFTER", "0")); KILL = [0]
os.makedirs(OUT, exist_ok=True)
# 出来事の欄
E_S, E_E, E_TY, E_V, E_A, E_N, E_RS, E_RB, E_X, E_Y, E_LV, E_G = range(NEF)
# 軌道の欄：出来事の数、開いたまま、V、A_max、N_max、V_max、R_self の最大、R_band の最大、あふれ、例外 a、例外 b、A_max の出来事の番号
S_NE, S_OPEN, S_V, S_AM, S_NM, S_VM, S_RSM, S_RBM, S_OVF, S_EA, S_EB, S_AI = range(NS)
# 族と段
HW_J = [16, 32, 64, 128, 256, 512]; HWJJ = [64, 128, 256, 512]
HW3 = [202, 248, 369]; HW3_J = list(range(16, 513, 16))
KX_N = list(range(20, 321, 2)); KXJJ = [40, 80, 160, 320]
R6_J = [32, 64, 128, 256, 512]; R6JJ = [64, 128, 256, 512]
SA_J = [64, 128, 256, 512]; SA_SCREEN = 128; SA_CAP = 2000
TH = {"A": 1000, "N": 1000, "V": 10000, "G": 200}


def log(s):
    with open(os.path.join(OUT, "run.log"), "a", encoding="utf-8") as f: f.write(s + "\n")
    print(s, flush=True)


def word():
    turns, pos, gaps, col = IL.blank(30000 + P)
    return np.array(turns[30000:30000 + P], np.int64)


MASKHI = (1 << 52) - 1
HB = 13; HSZ = 1 << HB


def phase_table(w):
    """位相 φ（次に来るはずの曲がり方が w[φ]）の型：w[φ−116 .. φ−1] を 116 ビットの登録簿に入れた値。表は開番地法。"""
    tl = np.zeros(HSZ, np.uint64); th = np.zeros(HSZ, np.uint64); tp = np.full(HSZ, -1, np.int64)
    for ph in range(P):
        lo = 0; hi = 0
        for i in range(M0):
            b = int(w[(ph - M0 + i) % P])
            hi = ((hi << 1) | (lo >> 63)) & MASKHI; lo = ((lo << 1) | b) & ((1 << 64) - 1)
        k = int(_hkey(np.uint64(lo), np.uint64(hi)))
        while tp[k] >= 0:
            assert not (tl[k] == lo and th[k] == hi), "w の長さ 116 の因子が位相を一つに決めない"
            k = (k + 1) & (HSZ - 1)
        tl[k] = lo; th[k] = hi; tp[k] = ph
    return tl, th, tp


@njit(cache=True)
def _hkey(lo, hi):
    return np.int64(((lo ^ (hi * np.uint64(0x9E3779B97F4A7C15))) * np.uint64(0xBF58476D1CE4E5B9)) >> np.uint64(64 - HB))


@njit(cache=True)
def _look(lo, hi, tl, th, tp):
    k = _hkey(lo, hi)
    while tp[k] >= 0:
        if tl[k] == lo and th[k] == hi: return np.int64(tp[k])
        k = (k + np.int64(1)) & np.int64(HSZ - 1)
    return np.int64(-1)


@njit(cache=True)
def etrack(g, lv, le, em, cx, cy, lo_, hi_, nsteps, w, tl, th, tp, legal, s, ep):
    """nsteps 手だけ走らせ、出来事の表 ep と軌道の要約 s を書く。出来事の定義は island_track.track と同じ。"""
    o = G2 // 2
    for q in range(lo_, hi_): g[o + cy[q], o + cx[q]] = 1
    for i in range(NE):
        for j in range(NEF): ep[i, j] = 0
    for j in range(NS): s[j] = 0
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; cur = 0
    rlo = np.uint64(0); rhi = np.uint64(0); mhi = np.uint64(MASKHI)
    minx = 0; maxx = 0; miny = 0; maxy = 0
    ne = 1; cure = 0; in_ep = True; lastep = 0
    ep[0, E_S] = 0; ep[0, E_E] = -1; ep[0, E_TY] = 0; ep[0, E_LV] = -1
    V = 0; ea = 0; eb = 0; ovf = 0; ph = -1
    for t in range(nsteps):
        matched = ph >= 0
        c = g[o + y, o + x]
        lvt = lv[o + y, o + x]
        inwin = lvt >= 0 and t - lvt <= M0
        tau = 1 if c == 0 else 0
        dev = matched and tau != w[ph]
        expct = matched and c == 1 and not inwin
        if dev and not expct: ea += 1
        if expct and not dev: eb += 1
        if dev:
            if ne < NE:
                ep[ne, E_S] = t; ep[ne, E_E] = -1; ep[ne, E_TY] = 1 if lvt < 0 else 2
                ep[ne, E_X] = x; ep[ne, E_Y] = y; ep[ne, E_LV] = lvt
            else:
                ovf = 1
            cure = ne; ne += 1; in_ep = True; lastep = cure
        if in_ep and cure < NE:
            if em[o + y, o + x] != cure + 1:
                em[o + y, o + x] = cure + 1; ep[cure, E_A] += 1
                if lvt < 0: ep[cure, E_N] += 1
            if c == 1 and lvt >= 0 and not inwin:
                lab = le[o + y, o + x]
                if lab == cure + 1: ep[cure, E_RS] += 1
                elif lab < 0: ep[cure, E_RB] += 1
            if lvt < 0 and cur < 22: ep[cure, E_G] += 1
        lv[o + y, o + x] = t
        le[o + y, o + x] = (cure + 1) if in_ep else -(lastep + 1)
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
            else:
                lastv = t; cur = 0; V += 1
                if in_ep and cure < NE: ep[cure, E_V] += 1
        rhi = ((rhi << np.uint64(1)) | (rlo >> np.uint64(63))) & mhi
        rlo = (rlo << np.uint64(1)) | np.uint64(tau)
        ph = _look(rlo, rhi, tl, th, tp) if t + 1 >= M0 else -1
        if in_ep and ph >= 0:
            in_ep = False
            if cure < NE: ep[cure, E_E] = t
        if d == 0: y -= 1
        elif d == 1: x += 1
        elif d == 2: y += 1
        else: x -= 1
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
    am = 0; nm = 0; vm = 0; rsm = 0; rbm = 0; ai = 0
    for i in range(min(ne, NE)):
        if ep[i, E_A] > am: am = ep[i, E_A]; ai = i
        if ep[i, E_N] > nm: nm = ep[i, E_N]
        if ep[i, E_V] > vm: vm = ep[i, E_V]
        if ep[i, E_RS] > rsm: rsm = ep[i, E_RS]
        if ep[i, E_RB] > rbm: rbm = ep[i, E_RB]
    s[S_NE] = ne; s[S_OPEN] = 1 if in_ep else 0; s[S_V] = V; s[S_AM] = am; s[S_NM] = nm; s[S_VM] = vm
    s[S_RSM] = rsm; s[S_RBM] = rbm; s[S_OVF] = ovf; s[S_EA] = ea; s[S_EB] = eb; s[S_AI] = ai
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; lv[o + yy, o + xx] = -1; le[o + yy, o + xx] = 0; em[o + yy, o + xx] = 0
    for q in range(lo_, hi_):
        g[o + cy[q], o + cx[q]] = 0; lv[o + cy[q], o + cx[q]] = -1; le[o + cy[q], o + cx[q]] = 0; em[o + cy[q], o + cx[q]] = 0


@njit(parallel=True, cache=True)
def ebatch(cx, cy, off, nst, w, tl, th, tp, legal, S, EP):
    N = off.size - 1
    for k in prange(NTH):
        g = np.zeros((G2, G2), np.uint8); lv = np.full((G2, G2), -1, np.int32)
        le = np.zeros((G2, G2), np.int32); em = np.zeros((G2, G2), np.int32)
        for i in range(k, N, NTH):
            etrack(g, lv, le, em, cx, cy, off[i], off[i + 1], nst[i], w, tl, th, tp, legal, S[i], EP[i])


_W = {}


def _wt():
    if "w" not in _W:
        w = word(); _W["w"] = w; _W["t"] = phase_table(w); _W["legal"] = tables()[0]
    return _W["w"], _W["t"], _W["legal"]


def evalS(cells_list):
    """sim2 の出力 o2 と、etrack の要約 S・出来事の表 EP。"""
    w, (tl, th, tp), legal = _wt()
    o2 = T.eval2(cells_list, legal, T.TMAX, cap=False)
    cl = [T.uniq(c) for c in cells_list]
    off = np.zeros(len(cl) + 1, np.int64); off[1:] = np.cumsum([len(c) for c in cl])
    cat = np.concatenate(cl) if off[-1] else np.zeros((0, 2), np.int64)
    nst = np.where(o2[:, T.F_STATUS] == 0, T.TMAX, o2[:, T.F_TEND] + 1).astype(np.int64)
    S = np.zeros((len(cl), NS), np.int64); EP = np.zeros((len(cl), NE, NEF), np.int64)
    ebatch(np.ascontiguousarray(cat[:, 0]), np.ascontiguousarray(cat[:, 1]), off, nst, w, tl, th, tp, legal, S, EP)
    return o2, S, EP


# ---------------------------------------------------------------- 素朴な Python（lens の判定、独立の書き方）
def naive(cells, nsteps):
    w, _, legal = _wt()
    col = {(int(a), int(b)): 1 for a, b in T.uniq(cells)}; lv = {}; le = {}
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; lens = [0] * P
    eps = [dict(s=0, e=-1, ty=0, V=0, A=set(), N=0, RS=0, RB=0)]; in_ep = True; cure = 0; lastep = 0; V = 0
    for t in range(nsteps):
        Lm = max(lens); ph = lens.index(Lm)
        c = col.get((x, y), 0); lvt = lv.get((x, y), -1); inwin = lvt >= 0 and t - lvt <= M0
        tau = 1 if c == 0 else 0
        if Lm >= M0 and tau != w[ph]:
            eps.append(dict(s=t, e=-1, ty=1 if lvt < 0 else 2, V=0, A=set(), N=0, RS=0, RB=0)); cure = len(eps) - 1; lastep = cure; in_ep = True
        if in_ep:
            e = eps[cure]
            if (x, y) not in e["A"]:
                e["A"].add((x, y))
                if lvt < 0: e["N"] += 1
            if c == 1 and lvt >= 0 and not inwin:
                lab = le[(x, y)]
                if lab == cure + 1: e["RS"] += 1
                elif lab < 0: e["RB"] += 1
        lv[(x, y)] = t; le[(x, y)] = (cure + 1) if in_ep else -(lastep + 1)
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]: cur = t - lastv
            else:
                lastv = t; cur = 0; V += 1
                if in_ep: eps[cure]["V"] += 1
        lens = [(lens[(p - 1) % P] + 1) if w[(p - 1) % P] == tau else 0 for p in range(P)]
        if in_ep and max(lens) >= M0:
            in_ep = False; eps[cure]["e"] = t
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
    return [(e["s"], e["e"], e["ty"], e["V"], len(e["A"]), e["N"], e["RS"], e["RB"]) for e in eps], V, in_ep


def _tab(EP, S, i):
    return [tuple(int(v) for v in EP[i, k, [E_S, E_E, E_TY, E_V, E_A, E_N, E_RS, E_RB]]) for k in range(min(int(S[i, S_NE]), NE))]


# ---------------------------------------------------------------- 族
def r6_combos(bmax):
    L = []
    for b in range(1, bmax + 1): L += list(itertools.combinations(range(144), b))
    return L


def fam_cells(fam, st, sel=None):
    if fam == "HW":
        S = T.seeds25(); return [T.hw_cells(st, s, l, m, S) for s, l, m in T.hw_params()]
    if fam == "HW3":
        S = T.seeds25(); Pp = T.hw_params(); return [T.hw_cells(st, *Pp[i], S) for i in HW3]
    if fam == "KX": return [T.kx_cells(st)]
    if fam == "R6": return [R.cells_of(c, st) for c in r6_combos(2)]
    if fam == "SA": C = r6_combos(3); return [R.cells_of(C[i], st) for i in sel]
    raise ValueError(fam)


def _bump():
    KILL[0] += 1
    if KILLAFTER and KILL[0] >= KILLAFTER:
        log(f"試験：塊を {KILL[0]} 個保存したところで強制終了"); os._exit(3)


def stage(tag, cells_fn, n, keep_ep=True):
    f = os.path.join(OUT, f"{tag}.npz")
    if os.path.exists(f): return
    nch = (n + CH - 1) // CH
    for k in range(nch):
        fc = os.path.join(OUT, f"{tag}_c{k}.npz")
        if os.path.exists(fc): continue
        t0 = time.time(); lo, hi = k * CH, min(n, (k + 1) * CH)
        o2, S, EP = evalS(cells_fn(lo, hi))
        bad = int((S[:, S_V] != o2[:, T.F_V]).sum()); exc = int(S[:, S_EA].sum() + S[:, S_EB].sum())
        kw = dict(o2=o2, S=S)
        if keep_ep: kw["EP"] = EP
        T.atomic_savez(fc, **kw)
        log(f"{tag} 塊 {k + 1}/{nch}: {hi - lo} 本 {time.time() - t0:.1f}s 確定 {int((o2[:, 0] == 2).sum())} 端(未確定) {int((o2[:, 0] == -1).sum())} "
            f"tmax {int((o2[:, 0] == 0).sum())} A_max {int(S[:, S_AM].max())} N_max {int(S[:, S_NM].max())} V_max {int(S[:, S_VM].max())} "
            f"G_max {int(o2[:, T.F_GMAX].max())} R_band の最大 {int(S[:, S_RBM].max())} あふれ {int(S[:, S_OVF].sum())} V の不一致 {bad} 補題の例外 {exc}")
        if bad or exc:
            log("V の不一致か補題の例外：コードの誤りとして止める（§4）"); sys.exit(1)
        _bump()
    parts = {}
    for k in range(nch):
        with np.load(os.path.join(OUT, f"{tag}_c{k}.npz")) as z:
            for key in z.files: parts.setdefault(key, []).append(z[key])
    T.atomic_savez(f, **{key: np.concatenate(v) for key, v in parts.items()})
    for k in range(nch): os.remove(os.path.join(OUT, f"{tag}_c{k}.npz"))
    log(f"{tag}: まとめて保存（{n} 本）")


def sa_select():
    """§2 SA：j = 128 のふるいで R_band の最大 ≥ 1。2,000 を超えたら、R_band の最大の降順、A_max の降順、番号の昇順。
    番号は b = 1, 2, 3 の順に itertools.combinations(range(144), b) を並べたもの。"""
    f = os.path.join(OUT, "SA_select.npz")
    if os.path.exists(f):
        with np.load(f) as z: return z["sel"]
    with np.load(os.path.join(OUT, f"SA_screen_j{SA_SCREEN}.npz")) as z: S = z["S"]
    idx = np.nonzero(S[:, S_RBM] >= 1)[0]
    order = sorted(idx.tolist(), key=lambda i: (-int(S[i, S_RBM]), -int(S[i, S_AM]), i))
    sel = np.array(order[:SA_CAP], np.int64)
    T.atomic_savez(f, sel=sel, n_candidates=np.array([len(idx)]))
    log(f"SA：ふるいで R_band の最大 ≥ 1 は {len(idx)} 配置、選んだのは {len(sel)} 配置")
    return sel


TEST = os.environ.get("T2S_TEST", "") == "1"   # 強制終了→再開の試験用：HW3 の 4 段だけ（塊 1 本ずつ）


def run():
    if TEST:
        for st in HW3_J[:4]: stage(f"HW3_{st}", lambda lo, hi, st=st: fam_cells("HW3", st)[lo:hi], 3)
        log("試験：終わり"); return
    for st in HW3_J: stage(f"HW3_{st}", lambda lo, hi, st=st: fam_cells("HW3", st)[lo:hi], 3)
    for n in KX_N: stage(f"KX_{n}", lambda lo, hi, n=n: fam_cells("KX", n)[lo:hi], 1)
    for j in HW_J: stage(f"HW_{j}", lambda lo, hi, j=j: fam_cells("HW", j)[lo:hi], 450)
    C2 = r6_combos(2)
    for j in R6_J: stage(f"R6_{j}", lambda lo, hi, j=j: [R.cells_of(c, j) for c in C2[lo:hi]], len(C2))
    C3 = r6_combos(3)
    stage(f"SA_screen_j{SA_SCREEN}", lambda lo, hi: [R.cells_of(c, SA_SCREEN) for c in C3[lo:hi]], len(C3), keep_ep=False)
    sel = sa_select()
    if len(sel):
        for j in SA_J: stage(f"SA_{j}", lambda lo, hi, j=j: [R.cells_of(C3[i], j) for i in sel[lo:hi]], len(sel))
    log("全族：終わり")


# ---------------------------------------------------------------- §4 の確認
def check():
    res = {}
    # 1. B = 1 の 12 配置：b1episodes の出来事の表と一致するか（b1episodes は t_c まで、こちらは端まで。t_c の後に外れは無い）
    z = np.load(os.path.join(ROOT, "paper4", "out_b1", "episodes.npz")); EPb, Ob, names, q = z["EP"], z["OUTS"], z["names"], z["q"]
    pk = json.load(open(os.path.join(ROOT, "paper4", "out_b1", "episodes_check.json"), encoding="utf-8"))["rows"]
    picks = []
    for r in pk:
        i = [k for k in range(len(names)) if names[k] == r["case"] and (r["q"] is None or tuple(q[k]) == tuple(r["q"]))][0]
        picks.append(i)
    cl = [np.zeros((0, 2), np.int64) if names[i] == "blank" else np.array([q[i]], np.int64) for i in picks]
    o2, S, EP = evalS(cl)
    bad1 = 0
    for k, i in enumerate(picks):
        mine = [tuple(int(v) for v in EP[k, e, [E_S, E_E, E_TY, E_V, E_A, E_N]]) for e in range(int(S[k, S_NE]))]
        ref = [tuple(int(v) for v in EPb[i, e, [0, 1, 2, 3, 5, 6]]) for e in range(int(Ob[i, 0]))]
        if mine != ref: bad1 += 1; print("B=1 不一致", names[i], q[i], mine, ref)
    res["b1_12"] = dict(n=len(picks), mismatches=bad1)
    print("1. B = 1 の 12 配置：不一致", bad1, flush=True)
    # 2. 島の集計の HW（S5）・KX（S4）の出来事ごとの始まり・終わり・型・V
    zi = np.load(os.path.join(ROOT, "paper4", "out_island", "island.npz"), allow_pickle=True)
    rows = [i for i in range(len(zi["kind"])) if zi["kind"][i] in ("S4", "S5")]
    Pp = T.hw_params(); cl = []
    for i in rows:
        if zi["kind"][i] == "S4": cl.append(T.kx_cells(int(zi["key"][i])))
        else: cl.append(T.hw_cells(int(zi["par"][i]), *Pp[int(zi["key"][i])]))
    o2, S, EP = evalS(cl); bad2 = 0
    for k, i in enumerate(rows):
        ne = int(zi["out"][i, 0])
        ref = [tuple(int(v) for v in zi["ep"][i, e, [0, 1, 2, 3]]) for e in range(ne)]
        mine = [tuple(int(v) for v in EP[k, e, [E_S, E_E, E_TY, E_V]]) for e in range(int(S[k, S_NE]))]
        if mine != ref: bad2 += 1; print("島 不一致", zi["tag"][i], zi["key"][i], mine, ref)
    res["island_S4_S5"] = dict(n=len(rows), mismatches=bad2)
    print("2. 島の HW・KX：", len(rows), "本、不一致", bad2, flush=True)
    # 3・4. 素朴な Python と 20 配置（R6 の j = 128 から、R_band の最大が 0 と 1 以上の両方を含める）
    C3 = r6_combos(3); rng = np.random.default_rng(20261613)
    cand = rng.choice(len(C3), 400, replace=False)
    o2, S, EP = evalS([R.cells_of(C3[i], SA_SCREEN) for i in cand])
    pos = [int(k) for k in np.nonzero(S[:, S_RBM] >= 1)[0][:10]]; neg = [int(k) for k in np.nonzero(S[:, S_RBM] == 0)[0][:20 - len(pos)]]
    bad3 = 0; detail = []
    for k in pos + neg:
        nst = T.TMAX if o2[k, 0] == 0 else int(o2[k, T.F_TEND]) + 1
        eps, V, op = naive(R.cells_of(C3[cand[k]], SA_SCREEN), nst)
        ok = eps == _tab(EP, S, k) and V == S[k, S_V] and int(op) == int(S[k, S_OPEN])
        bad3 += 0 if ok else 1
        detail.append(dict(idx=int(cand[k]), RBM=int(S[k, S_RBM]), RSM=int(S[k, S_RSM]), ok=ok))
        print("素朴", int(cand[k]), "R_band", int(S[k, S_RBM]), "R_self", int(S[k, S_RSM]), "一致" if ok else "不一致", flush=True)
    res["naive"] = dict(n=len(pos) + len(neg), with_Rband=len(pos), mismatches=bad3, rows=detail)
    # 5. 路線6の結果：j = 64・128、b = 1 の全部と b = 2 の先頭 2,000 で、V と G_max（と G_post）が一致するか
    bad5 = 0; n5 = 0
    for j in (64, 128):
        for b, lim in ((1, 144), (2, 2000)):
            with np.load(os.path.join(ROOT, "paper4", "out_t2reflect", f"screen_b{b}_j{j}.npz")) as zr: ref = zr["out"][:lim]
            C = list(itertools.combinations(range(144), b))[:lim]
            o2, S, EP = evalS([R.cells_of(c, j) for c in C])
            for col in (T.F_V, T.F_GMAX, T.F_GPOST, T.F_STATUS):
                bad5 += int((o2[:, col] != ref[:, col]).sum())
            bad5 += int((S[:, S_V] != ref[:, T.F_V]).sum()); n5 += lim
    res["route6"] = dict(n=n5, mismatches=bad5)
    print("5. 路線6との照合：", n5, "本、不一致", bad5, flush=True)
    res["ok"] = bad1 == 0 and bad2 == 0 and bad3 == 0 and bad5 == 0 and len(pos) >= 1
    with open(os.path.join(OUT, "check.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print("確認：", "合格" if res["ok"] else "不合格")


# ---------------------------------------------------------------- §3 判定
def _grows(seq, th):
    seq = np.asarray(seq)
    return bool(np.all(seq[1:] > seq[:-1]) and seq[-1] - seq[0] >= th)


def judge():
    def load(tag):
        with np.load(os.path.join(OUT, f"{tag}.npz")) as z: return z["o2"], z["S"]
    fams = {"HW": ([f"HW_{j}" for j in HWJJ], 450), "KX": ([f"KX_{n}" for n in KXJJ], 1), "R6": ([f"R6_{j}" for j in R6JJ], None)}
    if os.path.exists(os.path.join(OUT, f"SA_{SA_J[0]}.npz")): fams["SA"] = ([f"SA_{j}" for j in SA_J], None)
    res = {"families": {}}
    for fam, (tags, _) in fams.items():
        L = [load(t) for t in tags]; n = L[0][0].shape[0]
        cnt = dict(configs=n, G=0, S=0, V=0, edge_any=0, examples=[])
        for i in range(n):
            O = np.stack([l[0][i] for l in L]); Sx = np.stack([l[1][i] for l in L])
            if np.any(O[:, T.F_STATUS] == -1): cnt["edge_any"] += 1
            g = _grows(O[:, T.F_GMAX], TH["G"]); a = _grows(Sx[:, S_AM], TH["A"]); nn = _grows(Sx[:, S_NM], TH["N"]); v = _grows(Sx[:, S_VM], TH["V"])
            if g: cnt["G"] += 1
            elif a or nn: cnt["S"] += 1
            if v: cnt["V"] += 1
            if (g or a or nn or v) and len(cnt["examples"]) < 20:
                cnt["examples"].append(dict(i=i, G=O[:, T.F_GMAX].tolist(), A=Sx[:, S_AM].tolist(), N=Sx[:, S_NM].tolist(), V=Sx[:, S_VM].tolist()))
        cnt["max"] = {k: int(max(l[1][:, c].max() for l in L)) for k, c in (("A", S_AM), ("N", S_NM), ("V", S_VM), ("R_self", S_RSM), ("R_band", S_RBM))}
        cnt["max"]["G"] = int(max(l[0][:, T.F_GMAX].max() for l in L))
        res["families"][fam] = cnt
    tot = {k: sum(c[k] for c in res["families"].values()) for k in ("G", "S", "V")}
    res["verdict"] = "G" if tot["G"] else ("S" if tot["S"] else "C")
    res["V_count"] = tot["V"]
    with open(os.path.join(OUT, "judge.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps(res, ensure_ascii=False, indent=1, default=str)[:6000])


if __name__ == "__main__":
    {"check": check, "run": run, "judge": judge}[sys.argv[1]]()
