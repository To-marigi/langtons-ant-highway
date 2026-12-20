"""線 B：決まった族（周期 p の並び、並進 D）の「窓」を測る（lineB-conditions-20261215.md §10・§11）。
u(c) = ⟨c, D⟩ とする。各段 n の物 O_n = R*(h_n) の置き場所 ∪ 脚の跡 ∪ 黒 q_n について lo_n = min u、hi_n = max u。
  - 条件 (W1)：周期の中のすべての帯の向き v_i で ⟨v_i, D⟩ > 0。
  - 窓 w：すべての j で hi_j < lo_{j+w} となる最小の w（測った範囲で）。
  - n0：hi(V_C) < lo_n がすべての n ≥ n0 で成り立つ最小の n0。
  - 並進の確認：q_{n+p} = q_n + D、O_{n+p} = O_n + D（n ≥ 1）。
使い方：LB_FIXED="P3h1:20,P3h15:20" python paper4/lineB_window.py M
"""
import sys, os, json, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lineB_chain as L
P = L.P

def main():
    M = int(sys.argv[1]); L.REC = True
    ref = L.reference(); H = L.load_table(ref)
    seq = L.FIXSEQ; p = len(seq)
    blacks, why = L.build_chain(ref, H, M, random.Random(0))
    sk = L.skeleton(ref, H, blacks); ev = sk["events"]
    D = (blacks[p][0] - blacks[0][0], blacks[p][1] - blacks[0][1])
    u = lambda c: c[0] * D[0] + c[1] * D[1]
    W1 = sorted({e["v"][0] * D[0] + e["v"][1] * D[1] for e in ev})
    lo = [min(u(c) for c in e["objs"]) for e in ev]; hi = [max(u(c) for c in e["objs"]) for e in ev]
    w = None
    for ww in range(1, len(ev)):
        if all(hi[j] < lo[j + ww] for j in range(len(ev) - ww)): w = ww; break
    hVC = max(u(c) for c in ref["VC"])
    n0 = next((n for n in range(len(ev)) if all(lo[m] > hVC for m in range(n, len(ev)))), None)
    trans = all((blacks[n + p][0] - blacks[n][0], blacks[n + p][1] - blacks[n][1]) == D for n in range(len(blacks) - p))
    objs_trans = all({(c[0] + D[0], c[1] + D[1]) for c in ev[n]["objs"]} == ev[n + p]["objs"] for n in range(1, len(ev) - p))
    # 帯の下端：段 n の帯（段 n の黒を読む半直線、最後は最後の半直線）の u の最小
    rays = [e["ray_in"] for e in ev] + [sk["final"]]
    def bandlo(ray):
        pp, r, _ = ray; return u(pp) + min(u(L.rot(f, r)) for f in ref["F"])
    blo = [bandlo(ry) for ry in rays]
    w_band = None
    for ww in range(1, len(rays)):
        if all(hi[j] < blo[j + ww] for j in range(len(rays) - ww)): w_band = ww; break
    n0_band = next((n for n in range(len(rays)) if all(blo[m] > hVC for m in range(n, len(rays)))), None)
    # きっかけの時刻の単調性：半直線 n の上で、u(c) の値から読む時刻の下界を作る
    #   c = p + R(off_h) + k v ならば 時刻 = t_n + 104 k + dt_h、u(c) = u(p) + u(R off_h) + k <v,D>
    #   下界 = t_n + 104 (u(c) − u(p) − A) / <v,D> + min dt（A = max_h u(R off_h)）
    mindt = min(h["dt"] for h in H)
    def tlow(ray, c):
        pp, r, tt = ray; vd = u(L.rot(ref["v"], r)); A = max(u(L.rot(h["off"], r)) for h in H)
        return tt + P * (u(c) - u(pp) - A) / vd + mindt
    w_trig = None
    for ww in range(2, len(ev)):
        if all(tlow(rays[n], blacks[ev[j]["i"]]) > ev[n]["t_trig"] for n in range(len(ev)) for j in range(n + ww, len(ev))): w_trig = ww; break
    row = dict(fixed=L.FIXED, m=len(blacks), build_stop=why, skeleton_ok=sk["ok"], p=p, D=D, W1_dots=W1, window=w, n0_VC=n0,
               black_translate=trans, objs_translate_from_1=objs_trans, lo_step=[lo[n + p] - lo[n] for n in range(min(4, len(ev) - p))],
               spread_max=max(h - l for h, l in zip(hi, lo)), du_per_period=u(D), window_band=w_band, n0_band_VC=n0_band, window_trigger=w_trig)
    print(json.dumps(row, ensure_ascii=False, default=int))

if __name__ == "__main__":
    main()
