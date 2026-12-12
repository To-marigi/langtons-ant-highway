"""Q1-Q5 of the longest-transient dissection from paper3/dissect_<name>.npz (exploratory, n = 1).
  python paper3/dissect_analysis.py  -> paper3/dissect_analysis.json and stdout
Reference rates use the s5 records of explore_frontier (read only, main checkout).
"""
import glob, json, sys
import numpy as np
sys.path.insert(0, ".")
from paper3.dissect import MAIN, T_J, T_BIRTH, T_T22, T_ABIRTH, T_A22, T_LEN, T_TEND, T_NMIS, T_FMREL, T_FMX, T_FMY, \
    T_FMLAST, T_FMFIRST, T_FMINIT, T_COS, T_KHOLE, T_FAILX, T_FAILY, T_X22, T_Y22

CLS = ["target", "G_offpath22", "B", "other_known", "unknown"]


def A_of_t(fv, t):
    return np.searchsorted(fv, t, side="right")


def analyse(name):
    z = np.load(f"paper3/dissect_{name}.npz"); tr = z["tr"]; ar = z["ar"]; fv = z["firstv"]; xs = z["xs"].astype(int); ys = z["ys"].astype(int)
    T = int(z["s"]) - 103; lastv = int(z["lastv_final"]); tcap = lastv + 1
    res = {"T": T, "capture_run_start": tcap, "A_T": int(A_of_t(fv, T)), "steps": int(z["tstop"])}
    pre = tr[tr[:, T_BIRTH] <= T + 50]
    succ = pre[:, T_LEN] == 114; cap = pre[:, T_BIRTH] == tcap
    res["Q1"] = dict(target_runs=int(len(pre)), reached114=int(succ.sum()), captured=int(cap.sum()),
                     failed=int((~succ).sum()), reached114_not_captured=int((succ & ~cap).sum()),
                     per_1000_steps=1000 * len(pre) / T, per_1000_new_cells=1000 * len(pre) / max(res["A_T"], 1),
                     runs21_by_class={c: int((ar[ar[:, 0] <= T + 50, 1] == k).sum()) for k, c in enumerate(CLS)},
                     capture_run_class=int(ar[ar[:, 0] == tcap, 1][0]) if (ar[:, 0] == tcap).any() else None)
    f = pre[~succ]
    if len(f):
        failrel = f[:, T_LEN] + 1
        cons = int((f[:, T_FMREL] == failrel).sum())
        age_first = f[:, T_TEND] - f[:, T_FMFIRST]; age_last = f[:, T_TEND] - f[:, T_FMLAST]
        never = f[:, T_FMFIRST] < 0
        res["Q2"] = dict(n=int(len(f)), fail_len_quantiles=np.percentile(f[:, T_LEN], [0, 10, 25, 50, 75, 90, 100]).tolist(),
                         fail_len_hist={f"{a}-{b}": int(((f[:, T_LEN] >= a) & (f[:, T_LEN] < b)).sum()) for a, b in ((21, 30), (30, 60), (60, 100), (100, 114))},
                         mines_quantiles=np.percentile(f[:, T_NMIS], [0, 10, 25, 50, 75, 90, 100]).tolist(),
                         mines_zero_failed=int((f[:, T_NMIS] == 0).sum()),
                         first_mine_is_fail_cell=cons,
                         C_share=float((f[:, T_KHOLE] <= 1).mean()), inward_share=float((f[:, T_COS] > 0).mean()),
                         t22=f[:, T_T22].tolist(), A22=f[:, T_A22].tolist(), len=f[:, T_LEN].tolist(), mines=f[:, T_NMIS].tolist(),
                         Q5_age_first=dict(never_visited=int(never.sum()), quantiles=np.percentile(age_first[~never], [10, 50, 90]).tolist() if (~never).any() else None),
                         Q5_age_last=dict(quantiles=np.percentile(age_last[~never], [10, 50, 90]).tolist() if (~never).any() else None,
                                          share_gt60=float((age_last[~never] > 60).mean()) if (~never).any() else None),
                         Q5_initial_black=dict(first_mine_on_initial_black=int((f[:, T_FMINIT] >= 0).sum()),
                                               of_which_never_visited=int(((f[:, T_FMINIT] >= 0) & never).sum())),
                         fm_xy=np.column_stack([f[:, T_FMX], f[:, T_FMY]]).tolist(), age_first=age_first.tolist(), age_last=age_last.tolist())
    c = pre[cap]
    if len(c):
        c = c[0]
        res["Q3"] = dict(entrance=int(c[T_J]), t_birth=int(c[T_BIRTH]), t22=int(c[T_T22]), A_birth=int(c[T_ABIRTH]), A22=int(c[T_A22]),
                         mines=int(c[T_NMIS]), C=bool(c[T_KHOLE] <= 1), inward=bool(c[T_COS] > 0), cos=int(c[T_COS]),
                         xy22=[int(c[T_X22]), int(c[T_Y22])], tcap_minus_T=tcap - T)
    # Q4: A(t)
    grid = np.unique(np.r_[np.arange(0, T + 1, 1000), T])
    At = A_of_t(fv, grid)
    win = 10000
    w = np.arange(0, T, win); dA = A_of_t(fv, np.minimum(w + win, T)) - A_of_t(fv, w)
    # longest stretch without reaching a new cell
    nv = fv[fv <= T]; gaps = np.diff(np.r_[nv, T]); ig = int(np.argmax(gaps))
    # time between bbox extensions
    ivt = z["ivt"]; ivt = ivt[ivt <= T]; ig2 = np.diff(np.r_[ivt, T])
    res["Q4"] = dict(A_grid_t=grid.tolist(), A_grid=At.tolist(), dA_per_10k=dA.tolist(),
                     longest_no_new_cell=dict(steps=int(gaps[ig]), start=int(nv[ig])),
                     bbox_extensions=int(len(ivt) - 1), longest_no_extension=dict(steps=int(ig2.max()), start=int(ivt[int(np.argmax(ig2))])),
                     bbox_final=[int(xs[:T + 1].min()), int(xs[:T + 1].max()), int(ys[:T + 1].min()), int(ys[:T + 1].max())],
                     powerlaw_ref_A=1.343 * T ** 0.747)
    # initial black cells: first visit
    bx, by = z["bx"], z["by"]
    fvis = []
    for x0, y0 in zip(bx, by):
        hit = np.nonzero((xs[:T + 1] == x0) & (ys[:T + 1] == y0))[0]
        fvis.append(int(hit[0]) if hit.size else None)
    res["initial_black_first_visit"] = fvis
    return res


def reference_rates():
    tot_runs = 0; tot_T = 0
    for fn in glob.glob(f"{MAIN}/explore_frontier_raw_200000_*.npz"):
        z = np.load(fn); tot_runs += len(z["rows"]); tot_T += int(z["T"].sum())
    return dict(target_runs_per_1000_steps_s5=1000 * tot_runs / tot_T, note="s5 sample, 200,000 5x5 orbits, target runs with lastv+1 <= T+50 (cap 160/orbit)")


if __name__ == "__main__":
    out = {n: analyse(n) for n in ("longest", "blank", "median")}
    out["reference"] = reference_rates()
    json.dump(out, open("paper3/dissect_analysis.json", "w"), indent=1)
    for n in ("longest", "blank", "median"):
        r = out[n]; print(f"== {n}: T {r['T']} A_T {r['A_T']} capture start {r['capture_run_start']}")
        print(" Q1", r["Q1"]);
        if "Q2" in r: print(" Q2", {k: v for k, v in r["Q2"].items() if k not in ("t22", "A22", "len", "mines", "fm_xy", "age_first", "age_last")})
        print(" Q3", r.get("Q3")); q = r["Q4"]
        print(" Q4", {k: v for k, v in q.items() if k not in ("A_grid_t", "A_grid")}); print(" init", r["initial_black_first_visit"])
    print(out["reference"])
