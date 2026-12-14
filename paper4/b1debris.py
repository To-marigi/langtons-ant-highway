"""paper4 目標X：B = 1 の D の出来事（残骸がきっかけ）を、きっかけのマスと読んだマスの出どころで分ける集計（事後、[measured]）。
出来事の切り分けは b1episodes.py（out_b1/episodes.npz）のまま。軌道は b1check.eval_trace で t_c まで走らせ直す。
出どころの分類：そのマスを最後に訪れた手が、どの区分（S・I・D の出来事か、その後の脚）に入るか。初めて訪れるマスは「新しい」。
  python paper4/b1debris.py   -> out_b1/debris.json
"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b1check as B1  # noqa: E402

NAMES = {0: "S", 1: "I", 2: "D"}


def label(t, eps):
    """手 t が入る区分：('ep', 型) か ('leg', 直前の出来事の型)。"""
    for k in range(len(eps) - 1, -1, -1):
        s, e, ty = eps[k]
        if t >= s:
            return (NAMES[ty] + "-ep") if t <= e else (NAMES[ty] + "-leg")
    raise ValueError(t)


def main():
    z = np.load(os.path.join(B1.OUT, "episodes.npz"))
    EP, OUTS, names, q, tc = z["EP"], z["OUTS"], z["names"], z["q"], z["tc"]
    legal = B1.legal_arr(); BD = B1.blank_data()
    rows = []
    for i in range(len(names)):
        ne = int(OUTS[i, 0])
        eps = [(int(EP[i, k, 0]), int(EP[i, k, 1]), int(EP[i, k, 2])) for k in range(ne)]
        if not any(ty == 2 for _, _, ty in eps): continue
        qq = None if names[i] == "blank" else (int(q[i, 0]), int(q[i, 1]))
        o, tr = B1.eval_trace(qq, legal, BD)
        assert int(o[B1.C_TC]) == int(tc[i])
        last = {}; prev = np.full(len(tr), -1, np.int64)
        for t in range(len(tr)):
            c = (int(tr[t, 0]), int(tr[t, 1])); prev[t] = last.get(c, -1); last[c] = t
        for k, (s, e, ty) in enumerate(eps):
            if ty != 2: continue
            tp = int(prev[s]); trig = label(tp, eps)
            seen = set(); comp = {}
            for t in range(s, min(e, len(tr) - 1) + 1):
                c = (int(tr[t, 0]), int(tr[t, 1]))
                if c in seen: continue
                seen.add(c)
                # 出来事の始まりの前に最後に訪れた手（出来事の中の訪問は数えない）
                tt = int(prev[t])
                while tt >= s: tt = int(prev[tt])
                lab = "new" if tt < 0 else label(tt, eps)
                comp[lab] = comp.get(lab, 0) + 1
            rows.append(dict(case=str(names[i]), q=qq, k=k, start=s, end=e, age=s - tp, trigger_src=trig,
                             trigger=(int(tr[s, 0]), int(tr[s, 1])), A=len(seen), comp=comp,
                             V=int(EP[i, k, 3]), gap=int(EP[i, k, 4])))
    agg = {}
    for r in rows: agg[r["trigger_src"]] = agg.get(r["trigger_src"], 0) + 1
    tot = {}
    for r in rows:
        for kk, v in r["comp"].items(): tot[kk] = tot.get(kk, 0) + v
    h2 = [r for r in rows if r["case"] == "P3h2"]
    res = dict(n_D=len(rows), trigger_src=agg, comp_total=tot, age_min=min(r["age"] for r in rows), age_max=max(r["age"] for r in rows),
               A_max=max(r["A"] for r in rows), h2=h2, rows=rows)
    with open(os.path.join(B1.OUT, "debris.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({kk: v for kk, v in res.items() if kk != "rows"}, ensure_ascii=False, indent=1, default=str))


if __name__ == "__main__":
    main()
