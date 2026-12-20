"""線 B：当たらない黒（傍観者）を足した配置で、§3 の手続きの健全さを試す（lineB-conditions-20261215.md §9・§12）。
合格した鎖（乱択、k ∈ [0, 70]）に、余分な黒を 1〜3 個、次の場所から乱択で足す。
  (a) どこかの段の R* の置き場所の中、またはその縁（±3）
  (b) どこかの段の脚の跡の上、またはその縁
  (c) 最後の帯の上（k ∈ [0, 300]）、またはその縁
  (d) 全部白の軌道の塊 V_C の上、またはその縁
  (e) 鎖を囲む箱（各辺 +150）の中の一様な位置
手続きが合格した配置は、すべて実際に走らせて 4 点を照合する：
  骨組みの各当たりの黒を初めて読む手、各証明書の手での姿勢、最後の証明書の後に違法窓が無いこと、空白の最大 = 上界。
合格して 1 点でも一致しなければ、手続きは不健全（出力 unsound > 0）。
使い方：python paper4/lineB_bystander.py N_CHAINS N_PER_CHAIN
"""
import sys, os, json, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lineB_chain as L

def main():
    NC = int(sys.argv[1]); NP = int(sys.argv[2])
    L.REC = True
    ref = L.reference(); H = L.load_table(ref); names = [h["name"] for h in H]
    GC = L.real([], L.TB + 300)["gmax"]
    out = os.path.join(L.OUT, "bystander.jsonl"); f = open(out, "a", encoding="utf-8")
    tot = dict(tried=0, passed=0, unsound=0, by_src={}, fail_why={}, bystander_triggered=0, bystander_read_real=0)
    for ci in range(NC):
        rng = random.Random(777 + ci)
        L.KR = (0, 70)
        base, why = L.build_chain(ref, H, rng.randint(3, 8), rng, K=(0, 70))
        sk0 = L.skeleton(ref, H, base); ev0 = sk0["events"]
        pr, rr, _ = sk0["final"]; v = L.rot(ref["v"], rr)
        VC = sorted(ref["VC"])
        for pi in range(NP):
            extra = []; srcs = []
            for _ in range(rng.randint(1, 3)):
                src = rng.choice("abcde")
                if src == "a" or src == "b":
                    e = rng.choice(ev0); cells = sorted(e["objs"]); c = rng.choice(cells)
                elif src == "c":
                    k = rng.randint(0, 300); fc = L.rot(rng.choice(ref["F"]), rr); c = (pr[0] + fc[0] + k * v[0], pr[1] + fc[1] + k * v[1])
                elif src == "d":
                    c = rng.choice(VC)
                else:
                    xs = [b[0] for b in base]; ys = [b[1] for b in base]
                    c = (rng.randint(min(xs) - 150, max(xs) + 150), rng.randint(min(ys) - 150, max(ys) + 150))
                c = (c[0] + rng.randint(-3, 3), c[1] + rng.randint(-3, 3)) if rng.random() < 0.6 else c
                if c not in base and c not in extra: extra.append(c); srcs.append(src)
            if not extra: continue
            bl = base + extra; tot["tried"] += 1
            sk = L.skeleton(ref, H, bl)
            if not sk["ok"]:
                wy = (sk["why"] or "?").split()[0]; tot["fail_why"][wy] = tot["fail_why"].get(wy, 0) + 1; continue
            tot["passed"] += 1
            for s_ in srcs: tot["by_src"][s_] = tot["by_src"].get(s_, 0) + 1
            evs = sk["events"]
            used = {bl[e["i"]] for e in evs}
            if any(c in used for c in extra): tot["bystander_triggered"] += 1
            tend = (evs[-1]["t_cert"] if evs else L.TB) + 30000
            rl = L.real(bl, tend, [e["t_cert"] for e in evs])
            m1 = all(rl["first_read"].get(bl[e["i"]]) == e["t_trig"] for e in evs)
            m2 = all(rl["poses"].get(e["t_cert"]) == e["pose_cert"] for e in evs)
            m3 = rl["last_illegal"] < (evs[-1]["t_cert"] if evs else L.TB)
            gb = max([GC] + [H[names.index(e["h"])]["g"] for e in evs]); m4 = rl["gmax"] == gb
            if any(c in rl["first_read"] and c not in used for c in extra): tot["bystander_read_real"] += 1
            ok = m1 and m2 and m3 and m4
            if not ok: tot["unsound"] += 1
            f.write(json.dumps(dict(chain=ci, extra=extra, srcs=srcs, ok=ok, m=[m1, m2, m3, m4], gap=rl["gmax"], bound=gb, n_ev=len(evs)), default=int) + "\n"); f.flush()
        print(json.dumps(dict(chain=ci, **tot)), flush=True)
    f.close()

if __name__ == "__main__":
    main()
