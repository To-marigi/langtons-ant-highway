"""Exploratory analysis of explore_p2v_200000.npz (s5). Not preregistered."""
import numpy as np
from explore_mines import main_words
P = np.load("explore_p2v_200000.npz")["rows"]
ent = P[:, 1]; A = P[:, 2]; s = P[:, 3] == 114; nm = P[:, 4]; fm = P[:, 5]; vis = P[:, 6] == 1; age = P[:, 7]
rec = P[:, 8] == 1; col = P[:, 9]; onrel = P[:, 10]; need = P[:, 11]; qmine = P[:, 12] == 1; nreads = P[:, 13]
nbold = P[:, 14]; inbox = P[:, 19] == 1
L = open("explore_p2v_analysis.log", "w", encoding="utf-8")
def log(*a):
    t = " ".join(str(x) for x in a); print(t); L.write(t + "\n")
log("target runs", len(P), "p+2v visited", int(vis.sum()), "success | visited", round(s[vis].mean(), 5), "| not", round(s[~vis].mean(), 4))
log("== does the main path read p+2v? (by entrance, rule-only: same for every run of an entrance)")
gc, gw = main_words()
for e in np.unique(ent):
    m = ent == e
    log(f"  entrance {e}: runs {m.sum()}  path reads p+2v at rel {np.unique(onrel[m]).tolist()} needs {np.unique(need[m]).tolist()} reads {np.unique(nreads[m]).tolist()}")
log("== visited p+2v: is it a mine at the main-path read?")
m = vis
log("  share in own window (last visit >= lastv-8):", round(rec[m].mean(), 4))
log("  among visited and outside the window: mine at p+2v", round(qmine[m & ~rec].mean(), 4), "n", int((m & ~rec).sum()))
log("  among visited and inside the window (not counted as mine by definition):", int((m & rec).sum()), "success", round(s[m & rec].mean(), 4))
log("  colour of visited p+2v now (1 = black): ", np.bincount(col[m], minlength=2).tolist(), " needed letter (1 = R = white):", np.bincount(need[m][need[m] >= 0], minlength=2).tolist())
log("  first mine at the rel where the path reads p+2v:", round((fm[m] == onrel[m]).mean(), 4))
log("== unvisited p+2v (C): success", round(s[~vis].mean(), 4), " mines>0 share", round((nm[~vis] > 0).mean(), 4))
log("== exceptions: visited p+2v and success:", int((vis & s).sum()))
for r in P[vis & s][:60]:
    log("   ent", r[1], "A", r[2], "age", r[7], "in_window", r[8], "colour", r[9], "path_rel", r[10], "need", r[11], "qmine", r[12], "nb_old", r[14], "in_initial_box", r[19])
log("== C-share decline: why is p+2v visited? (A_birth bins)")
for a, b in ((0, 1000), (1000, 1500), (1500, 2000), (2000, 3000), (3000, 6000)):
    mm = (A >= a) & (A < b)
    log(f"  [{a},{b}): runs {mm.sum()}  visited {vis[mm].mean():.4f}  = in own window {(vis & rec)[mm].mean():.4f} + older {(vis & ~rec)[mm].mean():.4f};"
        f"  older age median {np.median(age[mm & vis & ~rec]) if (mm & vis & ~rec).any() else -1:.0f}")
log("== visited p+2v as a marker: old cells on the main path (explore_frontier column n_old: path cells last visited before lastv-8)")
import glob
E = np.concatenate([np.load(f)["rows"] for f in sorted(glob.glob("explore_frontier_raw_200000_*.npz"), key=lambda f: int(f.split("_")[-1][:-4]))]).astype(np.int64)
E = E[np.lexsort((E[:, 24], E[:, 0]))]; Pp = P[np.lexsort((P[:, 20], P[:, 0]))]
assert (E[:, 0] == Pp[:, 0]).all() and (E[:, 4] == Pp[:, 4]).all()
v = Pp[:, 6] == 1; e = Pp[:, 1]; nold = E[:, 25]; nmis = E[:, 4]; ss = E[:, 3] == 114
for ee in np.unique(e):
    a = (e == ee) & ~v; b = (e == ee) & v
    if b.sum() < 30: continue
    log(f"  entrance {ee}: n_old median not-visited {np.median(nold[a]):.0f} / visited {np.median(nold[b]):.0f};"
        f"  mean mines {nmis[a].mean():.2f} / {nmis[b].mean():.2f};  success {ss[a].mean():.3f} / {ss[b].mean():.4f}")
# within entrance and n_old, does visited p+2v still matter?
num = den = 0.0
for ee in np.unique(e):
    for k in np.unique(nold[e == ee]):
        m = (e == ee) & (nold == k)
        if (m & v).sum() >= 20 and (m & ~v).sum() >= 20:
            w = (m & v).sum(); num += w * (ss[m & ~v].mean() - ss[m & v].mean()); den += w
log(f"  success gap (not visited - visited) matched on entrance x n_old: {num / den:.3f}  (covers {int(den)} of {int(v.sum())} visited runs)")
