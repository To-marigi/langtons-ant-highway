"""paper4：F1 の証人（縦の直線 x = X0、y = -1..m-2）で、偶数の m について最長の空白が一次式になることの
証明の有限の検査（f1-proof-notes.md の補題 S・事実 F0〜F4）。
  X0 = 2：黒を読み終えた後の k = 0 の空白が 4m+6（段は6つ）。
  X0 = 0：黒を読みながらの空白が 5m+3、k = m-4（段は3つ。f1-proof-notes.md §8）。
  dash：縦の破線（x = -1、y = 2, 4, …, 2m）で、軌道の始まりからの空白が 10m+13、k = m（段は1つ。§9。m は 1 ずつ）。
定義は finek_run.py / fragsearch.py と同じ（L = 22、lastv = 8、捕獲は合法ラン 2,000）。
  python paper4/f1_proof.py [2|0|dash]  （リポジトリの根から。既定は 2）
"""
import sys, os, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fragsearch import L22, LCAP, OUT  # noqa: E402
from fate_confirm import tables  # noqa: E402

DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)


X0 = 2
CASES = {2: dict(sig=[(4, 2), (4, -2), (4, 2), (20, -2), (4, 2), (4, -2)], a=4, b=6, k=lambda m: 0, out="f1_proof.json",
                 Ps=(4, 20), mstep=2),
         0: dict(sig=[(4, 2), (4, -2), (20, 2)], a=5, b=3, k=lambda m: m - 4, out="f1_proof_x0.json", Ps=(4, 20), mstep=2),
         "dash": dict(sig=[(24, 2)], a=10, b=13, k=lambda m: m, out="f1_proof_dash.json", Ps=(24,), mstep=1)}


def line_cells(m):
    if X0 == "dash": return {(-1, 2 + 2 * i) for i in range(m)}
    return {(X0, y) for y in range(-1, m - 1)}


class Orbit:
    """1手ごとの完全な記録。状態 = 盤面の色・訪問済みか・未読の初期の黒か、アリの位置・向き・直前10の読み・ランの位相。"""

    def __init__(self, m, legal, tmax=200_000):
        init = line_cells(m); col = {z: 1 for z in init}; vis = set(); unread = set(init)
        x = y = d = 0; win = 0; lastv = 8; cur = 0; av = 0; kk = 0
        self.rec = []          # (t, x, y, d, win_before, phase_before, color_read, new, initblack, cur_after, arrival)
        self.snap = {}         # 時刻 -> (col, vis, unread) のコピー（要求された時刻だけ）
        self.gaps = []; gstart = 0
        self.m = m; self.init = init
        self._want = set()
        self.col, self.vis, self.unread = col, vis, unread
        for t in range(tmax):
            if t in self._want: self.snap[t] = (dict(col), set(vis), set(unread))
            c = col.get((x, y), 0); new = (x, y) not in vis; ib = (x, y) in unread
            ph = min(t - lastv, 99)
            if new:
                vis.add((x, y))
                if cur < L22:
                    av += 1
                    if c == 1: kk += 1
            unread.discard((x, y))
            win_b = win
            win = ((win << 1) | (1 if c == 0 else 0)) & 1023
            d = (d + 1) & 3 if c == 0 else (d + 3) & 3
            col[(x, y)] = 1 - c
            arr = False
            if t >= 9:
                if legal[win]:
                    cur = t - lastv
                    if cur == L22: self.gaps.append((gstart, t, av, kk)); av = 0; kk = 0; gstart = t + 1; arr = True
                    if cur >= LCAP: self.rec.append((t, x, y, d, win_b, ph, c, new, ib, cur, arr)); break
                else:
                    lastv = t; cur = 0
            self.rec.append((t, x, y, d, win_b, ph, c, new, ib, cur, arr))
            x += DX[d]; y += DY[d]
        self.T = len(self.rec)

    def pos(self, t): return self.rec[t][1], self.rec[t][2]


def rerun_with_snaps(m, legal, times):
    o = Orbit.__new__(Orbit)
    o._want = set(times)
    Orbit.__init__.__wrapped__ if False else None
    # 素直にもう一度走らせて、指定の時刻の盤面を写す
    o2 = _Snap(m, legal, set(times))
    return o2.snap


class _Snap:
    def __init__(self, m, legal, want, tmax=200_000):
        init = line_cells(m); col = {z: 1 for z in init}; vis = set(); unread = set(init)
        x = y = d = 0; win = 0; lastv = 8; cur = 0; self.snap = {}
        last = max(want)
        for t in range(last + 1):
            if t in want: self.snap[t] = (dict(col), set(vis), set(unread), (x, y, d, win, min(t - lastv, 99)))
            c = col.get((x, y), 0); vis.add((x, y)); unread.discard((x, y))
            win = ((win << 1) | (1 if c == 0 else 0)) & 1023
            d = (d + 1) & 3 if c == 0 else (d + 3) & 3
            col[(x, y)] = 1 - c
            if t >= 9:
                if legal[win]: cur = t - lastv
                else: lastv = t; cur = 0
            x += DX[d]; y += DY[d]


def phases(o):
    """周期的な段：pos(t+P) = pos(t) + (0, ±2) が少なくとも 3 周期続く最大の区間。"""
    segs = []; t = 0; T = o.T
    while t < T - 200:
        found = None
        for P in CASES[X0]["Ps"]:
            ok = True
            for k in range(1, 4):
                if t + k * P >= T or o.rec[t + k * P][1] != o.rec[t][1] or o.rec[t + k * P][2] - o.rec[t][2] != k * (o.rec[t + P][2] - o.rec[t][2]):
                    ok = False; break
            dy = o.rec[t + P][2] - o.rec[t][2] if t + P < T else 0
            if ok and abs(dy) == 2:
                e = t
                while e + P < T and o.rec[e + P][1] == o.rec[e][1] and o.rec[e + P][2] - o.rec[e][2] == dy \
                        and o.rec[e + P][3] == o.rec[e][3]:
                    e += 1
                if e - t >= 3 * P: found = (P, dy, t, (e - t) // P); break
        if found:
            segs.append(found); t = found[2] + found[3] * found[0]
        else:
            t += 1
    return segs        # (P, dy, 開始時刻 a, 周期の数 n)：[a, a + nP) が周期的


def state(snap, z):
    col, vis, unread, _ = snap
    return (col.get(z, 0), z in vis, z in unread)


def main():
    legal = tables()[0]
    report = {}
    M0 = None
    ref = {}
    for m in range(20, 121, CASES[X0]["mstep"]):
        o = Orbit(m, legal)
        segs = phases(o)
        g = max(o.gaps, key=lambda q: q[2])
        ref[m] = (o, segs, g)
    # 事実 F0：段の構成（6段、周期と向き）と、空白の長さ
    rows = []
    for m, (o, segs, g) in ref.items():
        sig = [(P, dy) for P, dy, a, n in segs[:6]]
        rows.append((m, sig, [n for *_, n in segs[:6]], [a for _, _, a, _ in segs[:6]], g[2], g[3]))
    C = CASES[X0]; NSEG = len(C["sig"])
    rows = [(m, sig[:NSEG], ns[:NSEG], st[:NSEG], gl, gk) for m, sig, ns, st, gl, gk in rows]
    want_sig = C["sig"]
    good = [r for r in rows if r[1] == want_sig and r[4] == C["a"] * r[0] + C["b"] and r[5] == C["k"](r[0])]
    M0 = min(r[0] for r in good)
    assert all(r in good for r in rows if r[0] >= M0), "structure must hold from M0 on"
    report["F0_structure_from_m"] = M0
    report["F0_rows"] = [{"m": r[0], "periods": r[2], "starts": r[3], "gap": r[4]} for r in rows if r[0] in (M0, M0 + 2, 100, 120)]
    # 周期の数が m とともに 1 ずつ増え、開始時刻・終了時刻の差が一定であること（折り返しが同じ長さ）
    base = next(r for r in rows if r[0] == M0)
    inc_ok = True; trans_len = None
    for r in rows:
        if r[0] < M0: continue
        dm = (r[0] - M0) // C["mstep"]
        if [n - b for n, b in zip(r[2], base[2])] != [dm] * NSEG: inc_ok = False
        o, segs, g = ref[r[0]]
        tl = [segs[i + 1][2] - (segs[i][2] + segs[i][3] * segs[i][0]) for i in range(NSEG - 1)]
        tl = [segs[0][2]] + tl + [g[1] + 1 - (segs[NSEG - 1][2] + segs[NSEG - 1][3] * segs[NSEG - 1][0])]
        if X0 == 0: tl.append(g[0])        # 空白の始まりは段0の中（X0 = 2 では U2 の中なので m とともに動く）
        if trans_len is None: trans_len = tl
        elif tl != trans_len: inc_ok = False
    report["F0_periods_increase_by_one_and_turn_lengths_constant"] = inc_ok
    report["turn_lengths"] = trans_len
    # 以下、基準の m0 = M0 + 20（端の領域と中間が十分に離れる）で有限の事実を検査する
    m0 = M0 + 20
    o, segs, g = ref[m0]
    segs = segs[:NSEG]
    # 事実 F1：各段の1周期で補題 S の (i)(iii) と、到来がないこと、ランの位相が 22 未満
    # 検査する周期は、差し込みの行 YCUT をまたぐ周期（段の始まりは前の折り返しの影響が残る）
    YCUT = 40 if X0 == "dash" else 24      # 差し込みの行（直線・破線の中ほど）
    YMID = m0 if X0 == "dash" else m0 // 2
    mids = []
    for P, dy, a, n in segs:
        j = min(range(n), key=lambda j: abs(o.rec[a + j * P][2] - YCUT))
        mids.append((P, dy, a + j * P, n))
    times = set()
    for P, dy, a, n in mids:
        times |= {a, a + P}
    for P, dy, a, n in segs:
        times.add(a)
    snaps = _Snap(m0, legal, times).snap
    f1 = []
    for P, dy, a, n in mids:
        R = {o.pos(t) for t in range(a, a + P)}
        sa, sb = snaps[a], snaps[a + P]
        i_ok = all(state(sb, (zx, zy + dy)) == state(sa, (zx, zy)) for zx, zy in R)
        iii_ok = sa[3][2:] == sb[3][2:]                 # 向き・直前10の読み・ランの位相
        no_arr = not any(o.rec[t][10] for t in range(a, a + P))
        maxcur = max(o.rec[t][9] for t in range(a, a + P))
        newc = sum(1 for t in range(a, a + P) if o.rec[t][7] and o.rec[t][9] < L22)
        ibc = sum(1 for t in range(a, a + P) if o.rec[t][8])
        ry = [z[1] for z in R]
        Phi = {(zx, zy + dy) for zx, zy in R} - R
        ray_ok = all((fx, fy + i * dy) not in R for fx, fy in Phi for i in range(1, 400))
        f1.append({"P": P, "dy": dy, "a": a, "R": len(R), "i": i_ok, "iii": iii_ok, "no_arrival": no_arr,
                   "max_run_in_period": maxcur, "new_cells_per_period": newc, "initial_black_reads": ibc, "R_rows": [min(ry), max(ry)],
                   "front_rays_avoid_R": ray_ok})
    report["m0"] = m0; report["F1_one_period"] = f1
    # 事実 F2：折り返し（段と段の間）と段0が読むマスが、上端か下端の領域に収まること
    ends = [(0, segs[0][2])] + [(segs[i][2] + segs[i][3] * segs[i][0], segs[i + 1][2]) for i in range(NSEG - 1)] + \
           [(segs[-1][2] + segs[-1][3] * segs[-1][0], g[1] + 1)]
    f2 = []
    for (s, e) in ends:
        ys = [o.rec[t][2] for t in range(s, e)]
        f2.append({"t": [s, e], "y_min": min(ys), "y_max": max(ys), "x": [min(o.rec[t][1] for t in range(s, e)), max(o.rec[t][1] for t in range(s, e))]})
    report["F2_turns"] = f2
    # 事実 F3：各段の始まりで、中間の行（上端・下端の領域から 4 行以上離れた行）が (0,2) 周期的であること
    ytop = max(max(r["y_max"] for r in f2 if r["y_max"] < YMID), 0) + 4
    ybot = min(r["y_min"] for r in f2 if r["y_min"] > YMID) - 4
    xs = [z[0] for z in snaps[segs[-1][2]][1]] + [r["x"][0] for r in f2] + [r["x"][1] for r in f2]
    xlo, xhi = min(xs) - 3, max(xs) + 3
    f3 = []
    for P, dy, a, n in segs:
        sa = snaps[a]
        bad = [(x, y) for x in range(xlo, xhi + 1) for y in range(ytop, ybot - 2)
               if state(sa, (x, y)) != state(sa, (x, y + 2))]
        f3.append({"a": a, "rows": [ytop, ybot], "x": [xlo, xhi], "violations": len(bad), "first": bad[:5]})
    report["F3_middle_periodic"] = f3
    # 事実 F4：長い空白の中の新しいマスと初期の黒の読みの内訳（段ごと、それ以外の定数）
    gs, ge = g[0], g[1]
    tot = g[2]; per = []
    for P, dy, a, n in segs:
        rng = range(max(a, gs), min(a + n * P, ge + 1))
        per.append({"P": P, "n": n, "new_inside_gap": sum(1 for t in rng if o.rec[t][7] and o.rec[t][9] < L22),
                    "initial_black_reads_inside_gap": sum(1 for t in rng if o.rec[t][8])})
    K_end = sum(1 for t in range(0, ge + 1) if o.rec[t][8])
    report["F4_gap"] = {"gap": [gs, ge], "gap_len": tot, "per_phase": per, "rest": tot - sum(q["new_inside_gap"] for q in per),
                        "check_formula": tot == C["a"] * m0 + C["b"], "formula": f"{C['a']}m+{C['b']}", "gap_k": g[3],
                        "K_at_gap_end": K_end, "all_line_blacks_read_by_gap_end": K_end == m0}
    json.dump(report, open(os.path.join(OUT, C["out"]), "w", encoding="utf-8"), indent=1)
    print(json.dumps(report, indent=1)[:6000])


if __name__ == "__main__":
    if len(sys.argv) > 1: X0 = sys.argv[1] if sys.argv[1] == "dash" else int(sys.argv[1])
    main()
