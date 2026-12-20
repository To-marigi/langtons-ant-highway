"""線 B §6 手順 1（lineB-conditions-20261215.md §2）：22 個の h の表 Λ(h) を作る。
座標・規則は b1check と同じ（北 = −y、白で右折）。

Λ(h) の作り方：
  - B = 1 の基準の軌道 O(h)（全部白の軌道の前方に黒 q(h) を1個置いたもの）は、手 τ(h) で初めて q を読む。手 τ(h) までは全部白の軌道と同じ。
  - 手 τ(h) の盤から、初めて訪れた手が τ(h) − LKEEP より前のマスをすべて消す（白・未訪問にする）。原点の過渡の残骸は消える。
    これを「局所の盤」とよび、そこから補題E の証明書（b1check.naive_cert）が出るまで走らせたものを Λ(h) とする。
  - R*(h) = Λ(h) が手 τ(h) から証明書の手までに読むマス。消したマスが R*(h) に入っていたら、その h は失敗とする（LKEEP を増やす）。
  - L*(h) = τ(h) − min{全部白の軌道での初訪問の手 : c ∈ R*(h)、初訪問 < τ(h)}。
  - 21 個の h（h2 以外）では、Λ(h) の位置の列が O(h) と、手 τ(h) から両者の証明書の早いほうまで一致するかを確かめる。
出力：out_lineB/table.json（h ごとの値）、out_lineB/table_cells.npz（R*(h) と塊の相対座標）
使い方：python paper4/lineB_table.py
"""
import sys, os, json
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "paper3"), os.path.join(ROOT, "paper4")]
import b1check as B  # noqa: E402
from fate_confirm import tables  # noqa: E402

OUT = os.path.join(ROOT, "paper6", "out_lineB"); os.makedirs(OUT, exist_ok=True)
LKEEP = int(os.environ.get("LB_LKEEP", "4000"))
legal = tables()[0]
P = B.P; M0 = B.M0; DX = B.DX; DY = B.DY


def step_state():
    return dict(x=0, y=0, d=0, cd=0, lastv=8, cur=0, lens=[0] * P, t=0)


def advance(S, col, lv, w, first=None, rec=None):
    """1手進める。読んだマスの色・新しいマスかを返す。"""
    x, y, t = S["x"], S["y"], S["t"]
    c = col.get((x, y), 0)
    if first is not None and (x, y) not in first: first[(x, y)] = t
    if rec is not None: rec.append((x, y))
    lv[(x, y)] = t
    S["cd"] = ((S["cd"] << 1) | (1 if c == 0 else 0)) & 1023; tau = 1 if c == 0 else 0
    S["d"] = (S["d"] + 1) % 4 if c == 0 else (S["d"] + 3) % 4; col[(x, y)] = 1 - c
    if t >= 9:
        if legal[S["cd"]]: S["cur"] = t - S["lastv"]
        else: S["lastv"] = t; S["cur"] = 0
    L = S["lens"]; S["lens"] = [(L[(p - 1) % P] + 1) if w[(p - 1) % P] == tau else 0 for p in range(P)]
    S["x"] += DX[S["d"]]; S["y"] += DY[S["d"]]; S["t"] = t + 1
    return c


def matched(S):
    Lm = max(S["lens"]); return Lm >= M0, (S["lens"].index(Lm) if Lm > 0 else -1)


def build(h_name, q, tau, BD):
    w = BD[0]
    # 全部白の軌道を手 τ まで（q は読まれない）
    col = {}; lv = {}; first = {}; S = step_state()
    while S["t"] < tau: advance(S, col, lv, w, first)
    assert (S["x"], S["y"]) == q, (h_name, (S["x"], S["y"]), q)
    keep = {c for c, f in first.items() if f >= tau - LKEEP}
    colL = {c: v for c, v in col.items() if c in keep}; lvL = {c: v for c, v in lv.items() if c in keep}
    colL[q] = 1
    pose_in = (S["d"], matched(S)[1])
    # 入ってくる向きのずれ（1周期）
    # Λ(h)：局所の盤で、証明書まで
    SL = dict(S); SL["lens"] = list(S["lens"])
    run_in = SL["t"] - SL["lastv"]
    av = 0; gmax = 0; reads = []; rset = set()
    bx = [min(c[0] for c in colL), max(c[0] for c in colL), min(c[1] for c in colL), max(c[1] for c in colL)]
    tcert = None; tmax = tau + 300000; ep_end = None; dev = []
    while SL["t"] < tmax:
        m, ph = matched(SL)
        if m and ph == 0 and SL["t"] > tau:
            if ep_end is None: ep_end = SL["t"]
            if B.naive_cert(colL, lvL, SL["x"], SL["y"], SL["d"], SL["t"], BD, tuple(bx)):
                tcert = SL["t"]; break
        x, y = SL["x"], SL["y"]; c = colL.get((x, y), 0)
        if m and ((1 if c == 0 else 0) != w[ph]): dev.append(SL["t"])
        if (x, y) not in lvL and SL["cur"] < 22: av += 1
        rset.add((x, y))
        advance(SL, colL, lvL, w)
        if SL["t"] - 1 >= 9 and legal[SL["cd"]] and SL["t"] - 1 - SL["lastv"] == 22: gmax = max(gmax, av); av = 0
        bx = [min(bx[0], SL["x"]), max(bx[1], SL["x"]), min(bx[2], SL["y"]), max(bx[3], SL["y"])]
    res = dict(h=h_name, q=list(q), tau=tau, pose_in_dir=pose_in[0], phase_in=pose_in[1], run_in=run_in, t_cert=tcert, dev_times=dev[:10], n_dev=len(dev))
    if tcert is None: res["fail"] = "no certificate"; return res, None
    erased_hit = [c for c in rset if c in first and first[c] < tau - LKEEP]
    Lstar = tau - min([first[c] for c in rset if c in first and first[c] < tau] + [tau])
    # 出口の姿勢と、出口のずれ（1周期）
    x0, y0, d0 = SL["x"], SL["y"], SL["d"]
    S2 = dict(SL); S2["lens"] = list(SL["lens"]); c2 = dict(colL); l2 = dict(lvL)
    for _ in range(P): advance(S2, c2, l2, w)
    vout = (S2["x"] - x0, S2["y"] - y0)
    res.update(R_star=len(rset), erased_in_R=len(erased_hit), L_star=Lstar, gap_max=gmax, av_at_cert=av, run_at_cert=SL["t"] - SL["lastv"],
               exit_rel=[x0 - q[0], y0 - q[1]], exit_dir=d0, v_out=list(vout), cheb_R=max(max(abs(c[0] - q[0]), abs(c[1] - q[1])) for c in rset),
               t_cert_minus_tau=tcert - tau)
    cells = dict(R=np.array([(c[0] - q[0], c[1] - q[1]) for c in sorted(rset)], np.int64),
                 black_at_cert=np.array([(c[0] - q[0], c[1] - q[1]) for c, v in sorted(colL.items()) if v == 1], np.int64))
    return res, cells


def compare_O(q, tau, tstop, BD):
    """O(h)（全部白 + q、消さない盤）の位置の列と Λ(h) を比べるため、O(h) の手 τ..tstop の位置を返す。"""
    w = BD[0]; col = {q: 1}; lv = {}; S = step_state(); pos = []
    while S["t"] <= tstop:
        if S["t"] >= tau: pos.append((S["x"], S["y"]))
        advance(S, col, lv, w)
    return pos


def lam_positions(q, tau, tstop, BD):
    w = BD[0]; col = {}; lv = {}; first = {}; S = step_state()
    while S["t"] < tau: advance(S, col, lv, w, first)
    keep = {c for c, f in first.items() if f >= tau - LKEEP}
    colL = {c: v for c, v in col.items() if c in keep}; lvL = {c: v for c, v in lv.items() if c in keep}; colL[q] = 1
    pos = []
    while S["t"] <= tstop:
        pos.append((S["x"], S["y"])); advance(S, colL, lvL, w)
    return pos


def main():
    BD = B.blank_data()
    z = np.load(os.path.join(OUT, "episodes.npz")); names = z["names"]; Q = z["q"]; EP = z["EP"]; TC = z["tc"]
    rows = []; cells = {}
    for i in range(len(names)):
        nm = str(names[i])
        if not nm.startswith("P3h"): continue
        q = (int(Q[i][0]), int(Q[i][1])); tau = int(EP[i, 1, 0])
        r, c = build(nm, q, tau, BD)
        if c is not None:
            stop = min(r["t_cert"], int(TC[i]))
            same = lam_positions(q, tau, stop, BD) == compare_O(q, tau, stop, BD)
            r["same_as_O_until"] = stop if same else "differs"; r["tc_O"] = int(TC[i])
            for k, v in c.items(): cells[f"{nm}_{k}"] = v
        rows.append(r); print(json.dumps(r, ensure_ascii=False), flush=True)
    with open(os.path.join(OUT, "table.json"), "w", encoding="utf-8") as f: json.dump(dict(LKEEP=LKEEP, rows=rows), f, ensure_ascii=False, indent=1)
    np.savez(os.path.join(OUT, "table_cells.npz"), **cells)


if __name__ == "__main__":
    main()
