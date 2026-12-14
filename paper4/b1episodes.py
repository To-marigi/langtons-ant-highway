"""paper4 目標X：B = 1 の 4,232 本（全部白 1、P2 4,209、P3 の基準 22）の、出来事ごとの広がり A_e・N_e の集計（事後、[measured]）。
出来事の切り分けは island_track.track と同じ（手 0 か外れの手から、直前 116 手が w の位相と一致する手まで。終わりの手を含む）。
各軌道は、b1check の証明書の手 t_c まで走らせる（系E により、その後に外れは無い）。リポジトリの根から実行する。
  python paper4/b1episodes.py check  -> 素朴な Python と 12 配置で突き合わせ、V・空白の合計を b1check の値と照合
  python paper4/b1episodes.py run    -> 全 4,232 本（out_b1/episodes.npz、episodes.json）
"""
import sys, os, json, time
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "paper4"))
import b1check as B1  # noqa: E402

OUT = B1.OUT
G = 6144; HALF = G // 2; NTH = 6
M0 = 116; P = 104; NE = 32
# 出来事の欄：始まり、終わり、型（0 出発 1 初期の黒 2 残骸）、V、空白、A、N、きっかけ x、y、
#            （型1のみ）きっかけからのチェビシェフ半径、L1 半径、a の差の最小、a の差の最大
NEF = 13
# 軌道の欄：出来事の数、開いたまま、V の合計、空白の合計、外れの例外 a、b、端に近づいた
NO = 7


@njit(cache=True)
def track(g, lv, em, qx, qy, hasq, legal, w, tend, ep, out):
    o = HALF
    if hasq: g[o + qy, o + qx] = 1
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; cur = 0
    lens = np.zeros(P, np.int64); nl = np.zeros(P, np.int64)
    minx = 0; maxx = 0; miny = 0; maxy = 0
    for i in range(NE):
        for j in range(NEF): ep[i, j] = 0
    ep[0, 1] = -1
    ne = 1; cure = 0; in_ep = True
    Vc = 0; Gc = 0; ea = 0; eb = 0; edge = 0
    for t in range(tend + 1):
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
            if ne < NE:
                ep[ne, 0] = t; ep[ne, 1] = -1; ep[ne, 2] = 1 if lvt < 0 else 2
                ep[ne, 7] = x; ep[ne, 8] = y
                ep[ne, 11] = 1 << 40; ep[ne, 12] = -(1 << 40)
            cure = ne; ne += 1; in_ep = True
        if in_ep and cure < NE:
            if em[o + y, o + x] != cure + 1:
                em[o + y, o + x] = cure + 1; ep[cure, 5] += 1
                if lvt < 0: ep[cure, 6] += 1
                if ep[cure, 2] == 1:
                    dx = x - ep[cure, 7]; dy = y - ep[cure, 8]
                    adx = dx if dx >= 0 else -dx; ady = dy if dy >= 0 else -dy
                    ch = adx if adx > ady else ady
                    if ch > ep[cure, 9]: ep[cure, 9] = ch
                    if adx + ady > ep[cure, 10]: ep[cure, 10] = adx + ady
                    da = -dx + dy
                    if da < ep[cure, 11]: ep[cure, 11] = da
                    if da > ep[cure, 12]: ep[cure, 12] = da
        if lvt < 0 and cur < 22:
            Gc += 1
            if in_ep and cure < NE: ep[cure, 4] += 1
        lv[o + y, o + x] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
            else:
                lastv = t; cur = 0; Vc += 1
                if in_ep and cure < NE: ep[cure, 3] += 1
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
        if d == 0: y -= 1
        elif d == 1: x += 1
        elif d == 2: y += 1
        else: x -= 1
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if x < -HALF + 4 or x > HALF - 4 or y < -HALF + 4 or y > HALF - 4:
            edge = 1; break
    out[0] = ne; out[1] = 1 if in_ep else 0; out[2] = Vc; out[3] = Gc; out[4] = ea; out[5] = eb; out[6] = edge
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; lv[o + yy, o + xx] = -1; em[o + yy, o + xx] = 0
    if hasq:
        g[o + qy, o + qx] = 0; lv[o + qy, o + qx] = -1; em[o + qy, o + qx] = 0


@njit(parallel=True, cache=True)
def batch(QX, QY, HQ, TE, legal, w, EP, OUTS):
    n = QX.size
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); lv = np.full((G, G), -1, np.int32); em = np.zeros((G, G), np.int32)
        for i in range(th, n, NTH):
            track(g, lv, em, QX[i], QY[i], HQ[i], legal, w, TE[i], EP[i], OUTS[i])


def naive(q, legal, w, tend):
    """素朴な Python：同じ定義で出来事・A・N・空白・V を数える。"""
    col = {}; lv = {}
    if q is not None: col[q] = 1
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; lens = [0] * P
    eps = [[0, -1, 0, 0, 0, set(), 0]]; in_ep = True; V = 0; Gs = 0
    for t in range(tend + 1):
        Lm = max(lens); ph = lens.index(Lm)
        c = col.get((x, y), 0); lvt = lv.get((x, y), -1)
        tau = 1 if c == 0 else 0
        if Lm >= M0 and tau != w[ph]:
            eps.append([t, -1, 1 if lvt < 0 else 2, 0, 0, set(), 0]); in_ep = True
        e = eps[-1]
        if in_ep and (x, y) not in e[5]:
            e[5].add((x, y))
            if lvt < 0: e[6] += 1
        if lvt < 0 and cur < 22:
            Gs += 1
            if in_ep: e[4] += 1
        lv[(x, y)] = t
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]: cur = t - lastv
            else:
                lastv = t; cur = 0; V += 1
                if in_ep: e[3] += 1
        lens = [(lens[(p - 1) % P] + 1) if w[(p - 1) % P] == tau else 0 for p in range(P)]
        if in_ep and max(lens) >= M0:
            in_ep = False; e[1] = t
        x += B1.DX[d]; y += B1.DY[d]
    return [(e[0], e[1], e[2], e[3], e[4], len(e[5]), e[6]) for e in eps], V, Gs, in_ep


def cases():
    """全部白 1、P2（p2_k128.npz）、P3 の基準 22（p3_k128_h*.json）。t_c は b1check の値。"""
    L = [("blank", None, 10136, None)]
    with np.load(os.path.join(OUT, "p2_k128.npz")) as z:
        o, q = z["out"], z["q"]
    for i in range(len(q)):
        L.append(("P2", (int(q[i, 0]), int(q[i, 1])), int(o[i, B1.C_TC]), o[i]))
    for hi in range(22):
        with open(os.path.join(OUT, f"p3_k128_h{hi}.json"), encoding="utf-8") as f: r = json.load(f)
        L.append((f"P3h{hi}", tuple(r["h"]), int(r["tc"]), r))
    return L


def run_cases(L):
    legal = B1.legal_arr(); w = B1.blank_data()[0]
    n = len(L)
    QX = np.array([c[1][0] if c[1] else 0 for c in L], np.int64); QY = np.array([c[1][1] if c[1] else 0 for c in L], np.int64)
    HQ = np.array([c[1] is not None for c in L], np.bool_); TE = np.array([c[2] for c in L], np.int64)
    EP = np.zeros((n, NE, NEF), np.int64); OUTS = np.zeros((n, NO), np.int64)
    batch(QX, QY, HQ, TE, legal, w, EP, OUTS)
    return EP, OUTS, legal, w


def cmd_check():
    L = cases()
    pick = [0] + [1 + i for i in (0, 7, 500, 2000, 4208)]
    # P2 の空白の最大の上位3（(−4, −8) を含む）と、P3 の h2・h0・h21
    with np.load(os.path.join(OUT, "p2_k128.npz")) as z:
        top = np.argsort(-z["out"][:, B1.C_GMAX])[:3]
    pick += [1 + int(i) for i in top] + [len(L) - 22 + k for k in (0, 2, 21)]
    sub = [L[i] for i in pick]
    EP, OUTS, legal, w = run_cases(sub)
    bad = 0; rows = []
    for k, c in enumerate(sub):
        eps, V, Gs, op = naive(c[1], legal, w, c[2])
        ne = int(OUTS[k, 0]); mine = [tuple(int(v) for v in EP[k, i, [0, 1, 2, 3, 4, 5, 6]]) for i in range(ne)]
        ok = mine == eps and V == OUTS[k, 2] and Gs == OUTS[k, 3] and int(OUTS[k, 1]) == int(op)
        bad += 0 if ok else 1
        rows.append(dict(case=c[0], q=c[1], ok=ok, ne=ne, V=int(OUTS[k, 2]), G=int(OUTS[k, 3]), open=int(OUTS[k, 1])))
        print(c[0], c[1], "一致" if ok else f"不一致 {mine} vs {eps}", flush=True)
    res = dict(n=len(sub), mismatches=bad, rows=rows)
    with open(os.path.join(OUT, "episodes_check.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print("素朴な Python との突き合わせ：", len(sub), "配置、不一致", bad)


def cmd_run():
    L = cases(); t0 = time.time()
    EP, OUTS, legal, w = run_cases(L)
    tmp = os.path.join(OUT, "episodes.tmp.npz")
    np.savez_compressed(tmp, EP=EP, OUTS=OUTS, names=np.array([c[0] for c in L]),
                        q=np.array([c[1] if c[1] else (0, 0) for c in L], np.int64), tc=np.array([c[2] for c in L], np.int64))
    os.replace(tmp, os.path.join(OUT, "episodes.npz"))
    # b1check の値との照合：V と空白の合計（P2 は C_V・C_SIG、P3 は V・sig）
    cmpbad = 0
    for i, c in enumerate(L):
        if c[0] == "P2":
            Vb, Sb = int(c[3][B1.C_V]), int(c[3][B1.C_SIG])
        elif c[0].startswith("P3"):
            Vb, Sb = int(c[3]["V"]), int(c[3]["sig"])
        else:
            Vb, Sb = 4542, None
        if OUTS[i, 2] != Vb or (Sb is not None and OUTS[i, 3] != Sb): cmpbad += 1
    allE = [(i, k) for i in range(len(L)) for k in range(int(OUTS[i, 0]))]
    A = np.array([EP[i, k, 5] for i, k in allE]); Nn = np.array([EP[i, k, 6] for i, k in allE])
    ia = int(np.argmax(A)); imax = allE[ia]
    bytype = {}
    for ty in (0, 1, 2):
        sel = [(i, k) for i, k in allE if EP[i, k, 2] == ty]
        if sel:
            aa = [int(EP[i, k, 5]) for i, k in sel]; nn = [int(EP[i, k, 6]) for i, k in sel]
            j = int(np.argmax(aa))
            bytype[ty] = dict(count=len(sel), A_max=max(aa), N_max=max(nn), at=L[sel[j][0]][0], q=L[sel[j][0]][1])
    # 命題I の基準：P3 の基準 22 本の型1の出来事 E₁(h)
    E1 = []
    for i, c in enumerate(L):
        if not c[0].startswith("P3"): continue
        ks = [k for k in range(int(OUTS[i, 0])) if EP[i, k, 2] == 1]
        assert len(ks) == 1, (c[0], ks)
        k = ks[0]
        E1.append(dict(h=c[0], q=c[1], start=int(EP[i, k, 0]), end=int(EP[i, k, 1]), V=int(EP[i, k, 3]), gap=int(EP[i, k, 4]),
                       A=int(EP[i, k, 5]), N=int(EP[i, k, 6]), cheb=int(EP[i, k, 9]), l1=int(EP[i, k, 10]),
                       da_min=int(EP[i, k, 11]), da_max=int(EP[i, k, 12])))
    res = dict(
        n=len(L), episodes=len(allE), open_at_tc=int(OUTS[:, 1].sum()), edge=int(OUTS[:, 6].sum()),
        lemma_exceptions_a=int(OUTS[:, 4].sum()), lemma_exceptions_b=int(OUTS[:, 5].sum()), mismatch_with_b1check=cmpbad,
        episodes_per_orbit_max=int(OUTS[:, 0].max()),
        A1=int(A.max()), A1_at=dict(case=L[imax[0]][0], q=L[imax[0]][1], episode=imax[1], type=int(EP[imax[0], imax[1], 2]),
                                    N=int(EP[imax[0], imax[1], 6]), V=int(EP[imax[0], imax[1], 3])),
        N1=int(Nn.max()), by_type=bytype,
        E1=E1, E1_cheb_max=max(e["cheb"] for e in E1), E1_l1_max=max(e["l1"] for e in E1),
        E1_da_min=min(e["da_min"] for e in E1), E1_da_max=max(e["da_max"] for e in E1), E1_A_max=max(e["A"] for e in E1),
        seconds=round(time.time() - t0, 1))
    with open(os.path.join(OUT, "episodes.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({k: v for k, v in res.items() if k != "E1"}, ensure_ascii=False, indent=1, default=str))


if __name__ == "__main__":
    {"check": cmd_check, "run": cmd_run}[sys.argv[1]]()
