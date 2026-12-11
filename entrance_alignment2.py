"""Exploratory follow-up to entrance_alignment.py (orientation fixed by ke_cert: tr = 1 = white = R).
(1) For each frozen entrance: offset m, the junction on the recorded success word (or the tree's words), and the
    highway phase (start position mod 104 of the factor) of the prefix part and of the suffix part.
(2) Re-anchoring: for recorded B / G runs reaching 100 that fail, the length of the longest suffix of the run's legal
    letters (rel -8 .. failing step - 1) that is a factor of the highway word (= the 'highway-factor length').
(4) Rule-only: per entrance, how many enumerated success words (entrance_tree.json) are junction-free, i.e. the
    entrance from its offset plus the word is one highway factor.
(7) Offsets vs the per-entrance success on the fresh §17 sample (geom_confirm_results.json).
"""
import json, numpy as np
from collections import Counter
from ke_cert import standard_word
from fate_confirm import tables
PRE = 60
W = "".join("R" if c == 1 else "L" for c in standard_word()); WW = W * 4


def m_of(e): return next(m for m in range(len(e) + 1) if e[m:] in WW)
def phases(f): return sorted({i % 104 for i in range(104) if WW.startswith(f, i)})
def longest_factor_suffix(w):
    lo = 0
    while w[lo:] not in WW: lo += 1
    return len(w) - lo


legal, good, bad, known = tables()
cls = {format(int(c), "030b").replace("1", "R").replace("0", "L"): "G" for c in good}
cls.update({format(int(c), "030b").replace("1", "R").replace("0", "L"): "B" for c in bad})
T = json.load(open("entrance_tree.json", encoding="utf-8"))
F = json.load(open("geom_confirm_results.json", encoding="utf-8"))["per_entrance"]

print("(1)+(4)+(7) entrance | class | offset m | prefix (rel -8..m-9) a factor? phases | suffix phases | enumerated success words: junction-free / all | s5 p | s17 p (n)")
s5 = {r["entrance"]: r["p_success"] for r in json.load(open("entrance_words.json", encoding="utf-8"))}
for e, c in sorted(cls.items(), key=lambda kv: (kv[1], m_of(kv[0]))):
    m = m_of(e); pre = e[:m]; suf = e[m:]
    pf = (pre in WW) if m else None
    tw = T[f"{c} {e}"]["success"]
    jf = sum(1 for p in tw if (suf + p["word_22_114"]) in WW)
    f17 = F.get(f"{c} {e}", {})
    print(f"{e} | {c} | {m} | {pf} {phases(pre) if m and pf else ''} | {phases(suf)} | {jf} / {len(tw)} | {s5.get(e, float('nan')):.3f} | "
          f"{f17.get('success', float('nan')):.3f} ({f17.get('n', 0)})")

print("\n(2) highway-factor length at failure (recorded runs of s5 reaching 100 that failed; G = first 20,000 orbits)")
for fn, k in (("explore_geom_B.npz", 1), ("explore_geom_G.npz", 0)):
    z = np.load(fn); R = z["runs"]; L = z["lets"]
    sel = np.nonzero((R[:, 0] == k) & (R[:, 1] >= 100) & (R[:, 1] < 114))[0]
    hf = []
    for r in sel:
        lend = int(R[r, 1])
        w = "".join("R" if x else "L" for x in L[r, PRE - 8:PRE + lend + 1])      # legal letters rel -8 .. lend
        hf.append(longest_factor_suffix(w))
    hf = np.array(hf)
    print(f"   {fn}: failures {len(sel)}; highway-factor length >= 104: {(hf >= 104).mean():.4f}; "
          f"quantiles {np.quantile(hf, [0.05, 0.5, 0.95]).tolist()}; top {Counter(hf.tolist()).most_common(5)}")
    succ = np.nonzero((R[:, 0] == k) & (R[:, 1] == 114))[0]
    hs = np.array([longest_factor_suffix("".join("R" if x else "L" for x in L[r, PRE - 8:PRE + 115])) for r in succ])
    print(f"   {fn}: successes {len(succ)}; highway-factor length at length 114: quantiles {np.quantile(hs, [0.05, 0.5, 0.95]).tolist()}")
