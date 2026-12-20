"""線 B §6 手順 3・4（lineB-conditions-20261215.md）：骨組みの手続き（§3）の実装と、玉突き配置の構成・確認。
座標・規則は b1check と同じ（北 = −y）。塊 C は空（全部白の軌道）。遠い黒は m 個。

骨組みの手続き skeleton(blacks)：入力は遠い黒の座標の列だけ。§3 の K0〜K3 を、表（out_lineB/table.json, table_cells.npz）で行う。
  - 半直線 = 周期の頭の姿勢 (p, r, t_head, leg_start)。r は全部白のハイウェイからの回転（(x, y) → (−y, x) を r 回）。
  - 帯の中の黒 b は、ある h と k ≥ 0 で b = p + R^r(off_h) + k·R^r(v) と書けるときに限る（帯のマスはどれも、ちょうど一度新しく読まれる）。
    そのとき、きっかけの手は t_head + 104k + Δ_h。
  - (a*) きっかけの手 − leg_start ≥ L*(h)。
  - (b*) R*(h) を回して b に置いた範囲に、ほかの初期の黒も、Vis（今の脚の跡を除く）のマスも無い。
  - (c*) 今の脚の跡（周期の足跡を並べたもの、脚の始まりからきっかけの周期の終わりまで）に、Vis のマスも、ほかの未使用の黒も無い。
    ここで Vis からは、直前の出来事の局所の盤（その R* と、入ってきた脚の最後の LKEEP 手の跡）を除く。そこは局所の証明書が扱っている。
  - K3：最後の半直線の帯に、使っていない黒も Vis のマスも無い（どちらも調べる）。
実際の軌道の確認 real(blacks, sk)：配置を実際に走らせ、各黒を読む手・空白の最大・最後の違法窓を、骨組みの予言と比べる（測定）。
使い方：python paper4/lineB_chain.py M N_TRIALS   （M = 遠い黒の数の上限）
"""
import sys, os, json, random
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "paper3"), os.path.join(ROOT, "paper4")]
import b1check as B  # noqa: E402
from fate_confirm import tables  # noqa: E402

OUT = os.path.join(ROOT, "paper6", "out_lineB")
legal = tables()[0]
P = 104; DX = B.DX; DY = B.DY
TB = 10136; LEG0 = 10092           # 全部白の証明書の手と、その脚の始まり（出発の出来事の終わり）
LKEEP = 4000
TRIES = []
WHY = {}
REC = False   # True なら、各段の物（R*・脚の跡・黒）を events に残す（lineB_window.py が使う）
# 決まった族：LB_FIXED="P3h1:10,P3h14:10" のように並べると、その並びを周期として繰り返す
FIXSEQ = [(x.split(":")[0], int(x.split(":")[1])) for x in os.environ["LB_FIXED"].split(",")] if os.environ.get("LB_FIXED") else None
FIXED = os.environ.get("LB_FIXED") or None
KR = (int(os.environ.get("LB_KMIN", "45")), int(os.environ.get("LB_KMAX", "70")))


def rot(v, r):
    x, y = v
    for _ in range(r % 4): x, y = -y, x
    return (x, y)


def add(a, b): return (a[0] + b[0], a[1] + b[1])


def reference():
    """全部白の軌道：手 TB の姿勢、1 周期の足跡 F、ずれ v、h ごとの off_h・Δ_h、塊 V_C（手 TB までに訪れたマス）。"""
    x = y = d = 0; c = {}; pos = {}; first = {}
    for t in range(24000):
        pos[t] = (x, y, d)
        if (x, y) not in first: first[(x, y)] = t
        v = c.get((x, y), 0); d = (d + 1) % 4 if v == 0 else (d + 3) % 4; c[(x, y)] = 1 - v; x += DX[d]; y += DY[d]
    p0 = pos[TB][:2]; d0 = pos[TB][2]; vv = (pos[TB + P][0] - p0[0], pos[TB + P][1] - p0[1])
    F = sorted({(pos[t][0] - p0[0], pos[t][1] - p0[1]) for t in range(TB, TB + P)})
    VC = {cc for cc, f in first.items() if f < TB}
    return dict(pos=pos, p0=p0, d0=d0, v=vv, F=F, VC=VC)


def load_table(ref):
    T = json.load(open(os.path.join(OUT, "table.json"), encoding="utf-8"))["rows"]
    Z = np.load(os.path.join(OUT, "table_cells.npz"))
    H = []
    for r in T:
        tau = r["tau"]; th = TB + P * ((tau - TB) // P)
        ph = ref["pos"][th]
        off = (r["q"][0] - ph[0], r["q"][1] - ph[1])
        s = [k for k in range(4) if rot(ref["v"], k) == tuple(r["v_out"])][0]
        H.append(dict(name=r["h"], off=off, dt=tau - th, Ls=r["L_star"], g=r["gap_max"], exit_rel=tuple(r["exit_rel"]), exit_dir=r["exit_dir"],
                      s=s, dur=r["t_cert"] - tau, R=[tuple(c) for c in Z[r["h"] + "_R"]]))
    return H


class Ray:
    def __init__(s, p, r, t_head, leg_start, local): s.p, s.r, s.t, s.leg, s.local = p, r, t_head, leg_start, local


def trail(ref, ray, k_to):
    """周期の頭 0..k_to の足跡（回した F を、k·R^r(v) ずつ並べたもの）。"""
    F = [rot(f, ray.r) for f in ref["F"]]; v = rot(ref["v"], ray.r); S = set()
    for k in range(k_to + 1):
        b = (ray.p[0] + k * v[0], ray.p[1] + k * v[1])
        for f in F: S.add(add(b, f))
    return S


def in_band(ref, ray, c):
    """c が帯の中なら、純粋なハイウェイが c を初めて読む周期の番号 k（無ければ None）。"""
    v = rot(ref["v"], ray.r); best = None
    for f in ref["F"]:
        f = rot(f, ray.r); dx = c[0] - ray.p[0] - f[0]; dy = c[1] - ray.p[1] - f[1]
        k = dx // v[0] if v[0] else None
        if k is not None and k >= 0 and dx == k * v[0] and dy == k * v[1]:
            best = k if best is None else min(best, k)
    return best


def trigger_of(ref, H, ray, b):
    v = rot(ref["v"], ray.r)
    for hi, h in enumerate(H):
        o = rot(h["off"], ray.r); dx = b[0] - ray.p[0] - o[0]; dy = b[1] - ray.p[1] - o[1]
        if v[0] and dx % v[0] == 0:
            k = dx // v[0]
            if k >= 0 and dy == k * v[1]: return hi, k, ray.t + P * k + h["dt"]
    return None


def skeleton(ref, H, blacks):
    ray = Ray(ref["p0"], 0, TB, LEG0, set(ref["VC"]))   # 最初の局所の盤 = 塊 C の軌道（全部白の証明書が扱う）
    Vis = set(ref["VC"]); unused = list(range(len(blacks))); bset = set(blacks); events = []
    if any(b in ref["VC"] for b in blacks): return dict(ok=False, why="K0", events=events)
    while True:
        cand = []
        for i in unused:
            tr = trigger_of(ref, H, ray, blacks[i])
            if tr: cand.append((tr[2], i, tr[0], tr[1]))
        Vchk = Vis - ray.local
        if not cand:
            # K3：帯に Vis のマスが無いこと（帯は無限なので、Vis の各マスを帯の式で調べる）
            bad = [c for c in Vchk if in_band(ref, ray, c) is not None]
            bad += [blacks[j] for j in unused if in_band(ref, ray, blacks[j]) is not None]   # 未使用の黒も帯に無いこと
            return dict(ok=not bad, why=None if not bad else f"K3 ({len(bad)} cells)", events=events, final=(ray.p, ray.r, ray.t))
        t_tr, i, hi, k = min(cand); h = H[hi]; b = blacks[i]
        if t_tr - ray.leg < h["Ls"]: return dict(ok=False, why=f"(a*) event {len(events)}", events=events)
        Rb = {add(b, rot(c, ray.r)) for c in h["R"]}
        tr_before = trail(ref, ray, k - 1) if k >= 1 else set()   # 周期 k の頭より前に脚が読んだマス
        # (b*)：R* のうち今の脚の跡でないマスは、実際の盤で白・未訪問でなければならない
        if (Rb & (bset - {b})) or ((Rb - tr_before) & Vis): return dict(ok=False, why=f"(b*) event {len(events)}", events=events)
        tr_cells = trail(ref, ray, k)
        others = {blacks[j] for j in unused if j != i}
        if (tr_cells & Vchk) or (tr_cells & others): return dict(ok=False, why=f"(c*) event {len(events)}", events=events)
        events.append(dict(i=i, h=h["name"], t_trig=t_tr, k=k, r=ray.r, t_cert=t_tr + h["dur"], v=rot(ref["v"], ray.r),
                           objs=(Rb | tr_cells | {b}) if REC else None, ray_in=(ray.p, ray.r, ray.t) if REC else None,
                           pose_cert=(*add(b, rot(h["exit_rel"], ray.r)), (h["exit_dir"] + ray.r) % 4)))
        # 局所の盤：R* と、入ってきた脚の最後の LKEEP 手の跡
        # 表の局所の盤と同じ規則：脚の中で、初めて訪れた手が [τ − LKEEP, τ) のマス
        v = rot(ref["v"], ray.r); recent = set()
        for hh in H:
            o = add(ray.p, rot(hh["off"], ray.r))
            for j in range(max(0, k - LKEEP // P - 2), k + 1):
                tf = ray.t + P * j + hh["dt"]
                if t_tr - LKEEP <= tf < t_tr: recent.add((o[0] + j * v[0], o[1] + j * v[1]))
        Vis |= tr_cells | Rb
        unused.remove(i)
        p2 = add(b, rot(h["exit_rel"], ray.r)); t2 = t_tr + h["dur"]
        ray = Ray(p2, ray.r + h["s"], t2, t2, Rb | recent)


def real(blacks, tmax, ask=()):
    """実際の軌道（全部の黒）：各黒を初めて読む手、空白の最大、最後の違法窓の手。"""
    col = {b: 1 for b in blacks}; seen = set(); x = y = d = 0; cd = 0; lastv = 8; cur = 0; av = 0; gmax = 0
    first_read = {}; bs = set(blacks); ask = set(ask); poses = {}
    for t in range(tmax):
        if t in ask: poses[t] = (x, y, d)
        c = col.get((x, y), 0)
        if (x, y) not in seen:
            seen.add((x, y))
            if cur < 22: av += 1
            if (x, y) in bs: first_read[(x, y)] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4; col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == 22: gmax = max(gmax, av); av = 0
            else: lastv = t; cur = 0
        x += DX[d]; y += DY[d]
    return dict(first_read=first_read, gmax=max(gmax, av), last_illegal=lastv, ongoing=av, poses=poses)


def build_chain(ref, H, m, rng, K=None, allowed=None):
    K = K or KR
    """玉突きの配置を、1個ずつ足して作る。各段で、骨組みの手続きに合格する置き方を乱択で探す。"""
    blacks = []; ray = Ray(ref["p0"], 0, TB, LEG0, set()); TRIES.clear(); WHY.clear()
    for n in range(m):
        ok = False
        for tr_i in range(400):
            if FIXED:
                nm, k = FIXSEQ[n % len(FIXSEQ)]; hi = [x["name"] for x in H].index(nm)
            else:
                hi = rng.choice(allowed if allowed else range(len(H))); k = rng.randint(*K)
            h = H[hi]; v = rot(ref["v"], ray.r)
            b = add(add(ray.p, rot(h["off"], ray.r)), (k * v[0], k * v[1]))
            sk = skeleton(ref, H, blacks + [b])
            if not (sk["ok"] and len(sk["events"]) == n + 1):
                wy = (sk["why"] or "other").split()[0] if not sk["ok"] else "missed"
                WHY[wy] = WHY.get(wy, 0) + 1
            if sk["ok"] and len(sk["events"]) == n + 1:
                blacks.append(b); ok = True; TRIES.append(tr_i + 1)
                t2 = sk["events"][-1]["t_trig"] + h["dur"]; p2 = add(b, rot(h["exit_rel"], ray.r))
                ray = Ray(p2, ray.r + h["s"], t2, t2, None)
                break
            if FIXED: break
        if not ok: return blacks, f"stuck at {n}"
    return blacks, None


def main():
    global GC
    M = int(sys.argv[1]); NT = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    ref = reference(); H = load_table(ref)
    GC = real([], TB + 300)["gmax"]; print("g(C) blank =", GC, flush=True)
    res = []
    for trial in range(NT):
        rng = random.Random(20261215 + trial)
        blacks, why = build_chain(ref, H, M, rng)
        sk = skeleton(ref, H, blacks)
        tend = (sk["events"][-1]["t_trig"] + H[[h["name"] for h in H].index(sk["events"][-1]["h"])]["dur"] if sk["events"] else TB) + 30000
        rl = real(blacks, tend, [e["t_cert"] for e in sk["events"]])
        pred = {blacks[e["i"]]: e["t_trig"] for e in sk["events"]}
        match = all(rl["first_read"].get(b) == t for b, t in pred.items())
        pose_ok = all(rl["poses"].get(e["t_cert"]) == e["pose_cert"] for e in sk["events"])
        tail_ok = (rl["last_illegal"] < sk["events"][-1]["t_cert"]) if sk["events"] else (rl["last_illegal"] < TB)
        gpred = max([GC] + [H[[h["name"] for h in H].index(e["h"])]["g"] for e in sk["events"]])
        row = dict(trial=trial, m=len(blacks), build_stop=why, skeleton_ok=sk["ok"], skeleton_why=sk["why"], n_events=len(sk["events"]),
                   triggers_match=match, poses_match=pose_ok, no_illegal_after_last_cert=tail_ok, gap_real=rl["gmax"], gap_bound=gpred, last_illegal=rl["last_illegal"], t_end=tend,
                   tries=list(TRIES), fail_why=dict(WHY), K=list(KR), fixed=FIXED, steps=sorted({(blacks[n+len(FIXSEQ or [1])][0]-blacks[n][0], blacks[n+len(FIXSEQ or [1])][1]-blacks[n][1]) for n in range(len(blacks)-len(FIXSEQ or [1]))}), hs=[e["h"] for e in sk["events"]], extent=[min(b[0] for b in blacks), max(b[0] for b in blacks), min(b[1] for b in blacks), max(b[1] for b in blacks)] if blacks else None)
        res.append(row); print(json.dumps(row, ensure_ascii=False), flush=True)
        with open(os.path.join(OUT, f"chain_M{M}_K{KR[0]}-{KR[1]}{'_F'+FIXED.replace(':','-').replace(',','_') if FIXED else ''}_t{trial}.json"), "w", encoding="utf-8") as f: json.dump(dict(row=row, blacks=blacks), f)
    with open(os.path.join(OUT, f"chain_M{M}_K{KR[0]}-{KR[1]}{'_F'+FIXED.replace(':','-').replace(',','_') if FIXED else ''}.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
