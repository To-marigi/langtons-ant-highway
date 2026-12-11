"""Exact, from the entrance letters alone: the highway alignment offset m = the smallest number of leading letters to
drop so that the rest of the 30-letter entrance (rel -8..21) is a factor of the periodic highway word. Compared with the
exploratory success probability of the 54 entrances seen on the s5 sample (entrance_words.json, runs reaching 100)."""
import json
from ke_cert import standard_word
from fate_confirm import tables
W = standard_word()
WS = ["".join(m[c] for c in W) * 3 for m in ({1: "R", -1: "L"}, {1: "L", -1: "R"})]
# which orientation is the highway's? the one in which every frozen entrance's windows are legal factors
legal, good, bad, known = tables()
def m_of(e, s): return next(m for m in range(len(e) + 1) if e[m:] in s)
rows = json.load(open("entrance_words.json", encoding="utf-8"))
G = {format(int(c), "030b").replace("1", "R").replace("0", "L") for c in good}
B = {format(int(c), "030b").replace("1", "R").replace("0", "L") for c in bad}
for i, s in enumerate(WS):
    print(f"orientation {i}: frozen G offsets {sorted(m_of(e, s) for e in G)}; B offsets {sorted(m_of(e, s) for e in B)}")
s = WS[[sum(m_of(e, t) for e in G) for t in WS].index(min(sum(m_of(e, t) for e in G) for t in WS))]
print("\nentrance | class | offset m (highway from rel m-8) | p_success (s5, runs reaching 100) | n")
out = []
for r in sorted(rows, key=lambda r: -r["success"] - r["fail_l_ge_100"]):
    e = r["entrance"]; n = r["success"] + r["fail_l_ge_100"]; m = m_of(e, s)
    cl = "G" if e in G else "B" if e in B else "-"
    out.append((m, r["p_success"], n, cl))
    print(f"{e} | {cl} | {m} | {r['p_success']:.3f} | {n}")
import numpy as np
o = np.array([(m, p, n) for m, p, n, _ in out])
for lo, hi in ((0, 3), (4, 15), (16, 30)):
    k = (o[:, 0] >= lo) & (o[:, 0] <= hi)
    if k.any():
        print(f"offset {lo}-{hi}: entrances {int(k.sum())}, runs {int(o[k, 2].sum())}, pooled success {(o[k, 1] * o[k, 2]).sum() / o[k, 2].sum():.4f}, "
              f"per-entrance p range {o[k, 1].min():.3f}-{o[k, 1].max():.3f}")
