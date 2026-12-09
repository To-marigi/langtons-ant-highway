"""Positive control for the search: the standard highway word, rotated to its cycle-lemma phase,
must be found by search_from (via run_all) when given its first K symbols as prefix, n=104."""
import numpy as np
from period_validate import standard_word
from period_search import run_all
sw, _ = standard_word()
H = np.concatenate([[0], np.cumsum(sw)])
j = int(np.argmin(H[:-1]))
rot = sw[j:] + sw[:j]
assert min(np.cumsum(rot)) >= 0 and rot[0] == 1
for K in (95, 85, 75):
    for gmin in (0, 4):
        pre = np.array([rot[:K]], np.int64)
        per = np.zeros((1, 4), np.int64)
        hits, nh = run_all(pre, K, 104, gmin, per)
        found = [list(hits[0, i]) for i in range(min(int(nh[0, 0]), 4))]
        print(f"K={K} gmin={gmin}: nodes {per[0,0]} leaves {per[0,1]} accepted {per[0,3]}  "
              f"standard word among hits: {rot in found}")
