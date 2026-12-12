"""E1-E3 tables from paper3/exit/<pop>_*.npz (exploratory). Run from the repository root:
  python paper3/exit_analysis.py > paper3/exit_analysis.log   (also writes paper3/exit_analysis.json)
Target runs are those whose rel-22 read happens at or before the stand-in capture run's start (pre-capture runs).
"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from paper3.exit_rec import *

POPS = ["s5", "k6s", "sparse"]
OFFSETS = {-18, -11, -10, -9, 4, 5, 6, 7}


def load(pop):
    fs = sorted(glob.glob(f"paper3/exit/{pop}_*.npz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))
    if not fs: return None
    z = [np.load(f) for f in fs]
    return dict(R=np.concatenate([q["rows"] for q in z]).astype(np.int64), O=np.concatenate([q["out"] for q in z]),
                T=np.concatenate([q["T"] for q in z]), over=sum(int(q["overflow"]) for q in z))


def col(R, c): return R[:, 1 + c]


def analyse(pop):
    D = load(pop)
    if D is None: return None
    R, O, T = D["R"], D["O"], D["T"]
    res = {"orbits": int(len(O)), "status": {int(k): int(v) for k, v in zip(*np.unique(O[:, 0], return_counts=True))},
           "overflow": D["over"], "bbox_fail": int((O[:, 8] != 0).sum())}
    Tc = O[:, 3] - 103                                  # census T recomputed inline
    tcap = O[:, 1]
    # ---- E1
    e1 = dict(lcap_runs_per_orbit={int(k): int(v) for k, v in zip(*np.unique(O[:, 4], return_counts=True))})
    if (T >= 0).all():
        e1["inline_T_mismatch"] = int((Tc != T).sum())
    off = tcap - Tc; u, c = np.unique(off, return_counts=True)
    e1["capture_start_minus_T"] = {int(a): int(b) for a, b in zip(u, c)}
    e1["offset_outside_5x5_set"] = int((~np.isin(off, list(OFFSETS))).sum())
    capr = R[col(R, C_FINAL) == LCAP]
    e1["capture_is_target_run"] = int(np.unique(capr[:, 0]).size)
    res["E1"] = e1
    # ---- pre-capture target runs
    pre = R[col(R, C_TBIRTH) <= tcap[R[:, 0]]]
    r114 = pre[col(pre, C_LEN114) == 114]; cap = col(r114, C_FINAL) == LCAP; nc = r114[~cap]
    A = col(r114, C_ABIRTH)
    e2 = dict(target_runs=int(len(pre)), reached114=int(len(r114)), captured=int(cap.sum()), not_captured=int(len(nc)),
              not_captured_per_target_run=float(len(nc) / max(len(pre), 1)), not_captured_per_114=float(len(nc) / max(len(r114), 1)),
              break_class={nm: int((col(nc, C_BCLS) == k).sum()) for k, nm in ((0, "visited"), (1, "untouched_initial_black"), (2, "never_visited_white"), (-1, "no_break_found"))})
    if len(nc):
        L = col(nc, C_FINAL); dd = np.maximum(np.abs(col(nc, C_BDX)), np.abs(col(nc, C_BDY)))
        e2["break_length_pct_10_50_90"] = np.percentile(L, [10, 50, 90]).tolist()
        e2["break_displacement_pct_10_50_90"] = np.percentile(dd, [10, 50, 90]).tolist()
        e2["break_length_top"] = [(int(a), int(b)) for a, b in sorted(zip(*np.unique(L, return_counts=True)), key=lambda t: -t[1])[:6]]
        e2["by_entrance_not_captured"] = {int(a): int(b) for a, b in zip(*np.unique(col(nc, C_J), return_counts=True))}
    bins = [0, 1000, 2000, 4000, 8000, 16000, 32000, 10 ** 9]
    e2["by_A_birth"] = {}
    for a, b in zip(bins[:-1], bins[1:]):
        m = (A >= a) & (A < b); n = nc[(col(nc, C_ABIRTH) >= a) & (col(nc, C_ABIRTH) < b)]
        if m.sum(): e2["by_A_birth"][f"{a}-{b}"] = dict(reached114=int(m.sum()), not_captured=int(len(n)), share=float(len(n) / m.sum()),
                                                        visited=int((col(n, C_BCLS) == 0).sum()), untouched_black=int((col(n, C_BCLS) == 1).sum()))
    res["E2"] = e2
    # ---- E3: extended windows
    capd = col(pre, C_FINAL) == LCAP
    e3 = {}
    for k, K in enumerate(KS):
        Z = col(pre, C_M0 + k) == 0
        e3[f"K={int(K)}"] = dict(Z=int(Z.sum()), Z_not_captured=int((Z & ~capd).sum()), notZ_captured=int((~Z & capd).sum()),
                                 Z_not_captured_by_class={nm: int((Z & ~capd & (col(pre, C_LEN114) == 114) & (col(pre, C_BCLS) == kk)).sum())
                                                          for kk, nm in ((0, "visited"), (1, "untouched_black"))},
                                 Z_failed_before_114=int((Z & (col(pre, C_LEN114) != 114)).sum()))
    # which K first predicts each not-captured 114-reacher
    if len(nc):
        firstK = np.full(len(nc), -1)
        for k in range(NK - 1, -1, -1):
            firstK[col(nc, C_M0 + k) > 0] = k
        e3["not_captured_first_K_with_a_mine"] = {("none" if k < 0 else int(KS[k])): int((firstK == k).sum()) for k in range(-1, NK)}
        for cls, nm in ((0, "visited"), (1, "untouched_black")):
            m = col(nc, C_BCLS) == cls
            e3[f"predicted_by_K520_{nm}"] = float((col(nc[m], C_M5) > 0).mean()) if m.any() else None
        # does the first extended mine sit where the run broke?
        fm_rel = col(nc, C_FMS); brk = col(nc, C_FINAL) + 1
        e3["first_ext_mine_at_break_step"] = int((fm_rel == brk).sum())
        e3["first_ext_mine_before_break_or_at"] = int(((fm_rel > 0) & (fm_rel <= brk)).sum())
    res["E3"] = e3
    return res


if __name__ == "__main__":
    out = {p: analyse(p) for p in POPS}
    json.dump(out, open("paper3/exit_analysis.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
