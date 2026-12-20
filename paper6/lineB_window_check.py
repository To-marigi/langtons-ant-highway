"""線 B：窓の補題（lineB-conditions-20261215.md §13）の仮定を、有限個の確認で判定する。

決まった族は、手続きを使わずに漸化式で定義する（§13.1）：
  半直線 0 = 全部白の証明書の姿勢 (p0, r = 0, t = TB)。
  q_n = p_n + R^{r_n}(off_{h_n}) + k_n R^{r_n}(v)、きっかけの手 T_n = t_n + 104 k_n + Δ_{h_n}。
  半直線 n+1 = (q_n + R^{r_n}(exit_rel_{h_n}), r_n + s_{h_n}, T_n + dur_{h_n})。
物 O_n = R*(h_n) の置き場所 ∪ trail(半直線 n, k_n) ∪ {q_n}（手続き skeleton() の (b*)・(c*) が見る範囲と同じ）。

確かめること（§13.3 の (F1)〜(F6)）：
  (F1) 周期の回転の和 ≡ 0 (mod 4)。D = p_p − p_0、|D|² > 0。
  (F2) 周期の中のすべての帯の向きで ⟨R^{r_n} v, D⟩ > 0（n ∈ [0, p)）。
  (F3) 窓 w：j ∈ [0, p)、d ∈ [w, w + p) で hi_j < lo_{j+d}。
  (F4) 帯の窓 w_b：j ∈ [0, p)、d ∈ [w_b, w_b + p) で hi_j < blo_{j+d}。
  (F5) きっかけの窓 w_t：n ∈ [0, p)、d ∈ [w_t, w_t + p) で tlow(n, n + d) > T_n。
  (F6) n0：n ∈ [n0, n0 + p) で max u(V_C) < lo_n。n0b：同じく blo_n。
  照合（証明では使わない）：O_{n+p} = O_n + D、t_{n+p} − t_n が一定、local の並進（n ≥ 1）を、n < NCHK で計算して確かめる。
そのうえで M* = N* + p + W（N* = max(1, n0, n0b, w − 1, w_b − 1)、W = max(w, w_t)）を出し、
m = 1, …, M*（と M* + p）で skeleton() を走らせ、合格して黒を q_0, q_1, … の順に使うことを確かめる。
使い方：python paper4/lineB_window_check.py "P3h1:20,P3h15:20" [...]
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lineB_chain as L

P = L.P; rot = L.rot; add = L.add


def formal(ref, H, seq, N):
    names = [h["name"] for h in H]
    rays, qs, T, objs, local = [], [], [], [], []
    p, r, t = ref["p0"], 0, L.TB
    for n in range(N):
        nm, k = seq[n % len(seq)]; h = H[names.index(nm)]
        v = rot(ref["v"], r)
        q = add(add(p, rot(h["off"], r)), (k * v[0], k * v[1]))
        Tn = t + P * k + h["dt"]
        ray = L.Ray(p, r, t, t, None)
        Rb = {add(q, rot(c, r)) for c in h["R"]}
        tr = L.trail(ref, ray, k)
        rec = set()   # 次の段の免除のうち脚の部分（skeleton() と同じ規則）
        for hh in H:
            o = add(p, rot(hh["off"], r))
            for j in range(max(0, k - L.LKEEP // P - 2), k + 1):
                tf = t + P * j + hh["dt"]
                if Tn - L.LKEEP <= tf < Tn: rec.add((o[0] + j * v[0], o[1] + j * v[1]))
        rays.append((p, r, t)); qs.append(q); T.append(Tn); objs.append(Rb | tr | {q}); local.append(Rb | rec)
        p = add(q, rot(h["exit_rel"], r)); r = (r + h["s"]) % 4; t = Tn + h["dur"]
    rays.append((p, r, t))
    return rays, qs, T, objs, local


def check(fam, NCHK=None):
    seq = [(x.split(":")[0], int(x.split(":")[1])) for x in fam.split(",")]
    p = len(seq)
    ref = L.reference(); H = L.load_table(ref); names = [h["name"] for h in H]
    NCHK = NCHK or 8 * p + 12
    rays, qs, T, objs, local = formal(ref, H, seq, NCHK)
    S = sum(H[names.index(nm)]["s"] for nm, _ in seq) % 4
    D = (rays[p][0][0] - rays[0][0][0], rays[p][0][1] - rays[0][0][1])
    u = lambda c: c[0] * D[0] + c[1] * D[1]
    DD = u(D)
    vd = [u(rot(ref["v"], rays[n][1])) for n in range(p)]
    lo = [min(u(c) for c in o) for o in objs]; hi = [max(u(c) for c in o) for o in objs]
    blo = [u(ry[0]) + min(u(rot(f, ry[1])) for f in ref["F"]) for ry in rays]
    hVC = max(u(c) for c in ref["VC"])
    mindt = min(h["dt"] for h in H)

    def later(n, j):
        """tlow(n, j) > T_n を整数で判定：104 (u(q_j) − u(p_n) − A_n) > (T_n − t_n − min Δ) ⟨R v, D⟩（⟨R v, D⟩ > 0 のとき）。"""
        pp, r, t = rays[n]; A = max(u(rot(h["off"], r)) for h in H); vdn = u(rot(ref["v"], r))
        return vdn > 0 and P * (u(qs[j]) - u(pp) - A) > (T[n] - t - mindt) * vdn

    def least(pred, start=1):
        for w in range(start, NCHK - 2 * p):
            if pred(w): return w
        return None
    w = least(lambda w: all(hi[j] < lo[j + d] for j in range(p) for d in range(w, w + p)))
    wb = least(lambda w: all(hi[j] < blo[j + d] for j in range(p) for d in range(w, w + p)))
    wt = least(lambda w: all(later(n, n + d) for n in range(p) for d in range(w, w + p)))
    n0 = least(lambda n: all(hVC < lo[m] for m in range(n, n + p)), 0)
    n0b = least(lambda n: all(hVC < blo[m] for m in range(n, n + p)), 0)
    # 照合（漸化式から恒等式として従うことの計算での確認。証明では使わない）
    TT = rays[p][2] - rays[0][2]
    tr_ok = all(rays[n + p][1] == rays[n][1] and rays[n + p][0] == add(rays[n][0], D) and rays[n + p][2] - rays[n][2] == TT for n in range(NCHK - p))
    obj_ok = all({add(c, D) for c in objs[n]} == objs[n + p] for n in range(NCHK - p))
    loc_ok = all({add(c, D) for c in local[n]} == local[n + p] for n in range(NCHK - p))
    hyp = S == 0 and DD > 0 and all(x > 0 for x in vd) and None not in (w, wb, wt, n0, n0b)
    if not hyp:
        return dict(family=fam, p=p, hypotheses=False, rot_sum_mod4=S, D=D, vD=vd, w=w, w_b=wb, w_t=wt, n0=n0, n0b=n0b)
    W = max(w, wt); Ns = max(1, n0, n0b, w - 1, wb - 1); Ms = Ns + p + W
    # 有限の確認：m = 1..M* + p で手続きに合格し、黒を順に使う
    fin = []
    for m in range(1, Ms + p + 1):
        sk = L.skeleton(ref, H, qs[:m])
        fin.append(bool(sk["ok"] and [e["i"] for e in sk["events"]] == list(range(m))))
    g = max([61] + [H[names.index(nm)]["g"] for nm, _ in seq])
    return dict(family=fam, p=p, hypotheses=True, rot_sum_mod4=S, D=D, D2=DD, vD=vd, w=w, w_b=wb, w_t=wt, n0=n0, n0b=n0b,
                N_star=Ns, W=W, M_star=Ms, finite_pass_1_to_Mstar_plus_p=all(fin), finite_pass_list=fin,
                gap_bound=g, check_translate_rays=tr_ok, check_translate_objs=obj_ok, check_translate_local=loc_ok,
                period_time=TT, NCHK=NCHK)


if __name__ == "__main__":
    out = [check(f) for f in sys.argv[1:]]
    for row in out: print(json.dumps(row, ensure_ascii=False, default=int))
    with open(os.path.join(L.OUT, "window_check.json"), "w", encoding="utf-8") as f: json.dump(out, f, ensure_ascii=False, indent=1, default=int)
