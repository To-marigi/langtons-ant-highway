"""paper3 F3§2 A (exploratory, DESIGN_color_stage1.md): black share = composition by first-visit age + excess within bands.
Run from the repository root of the checkout holding the data:  python <path>/paper3/p3_blackdecomp.py
"""
import glob
import numpy as np

fs = sorted(glob.glob("paper3/p3_color_m1_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
H = np.concatenate([z["head"] for z in Z]); R = np.concatenate([z["r1"] for z in Z]).astype(float)
log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

fb = R[:, 64:79].reshape(-1, 5, 3)
nb = fb[:, :, 0]; n = nb.sum(1); w = nb / n[:, None]
fbar = fb[:, :, 2].sum(0) / nb.sum(0)
f = fb[:, :, 2].sum(1) / n
fcomp = (w * fbar[None, :]).sum(1); fexc = f - fcomp; y300 = w[:, 0] + w[:, 1]
j = H[:, 1]; A = H[:, 2].astype(float); succ = (H[:, 3] == 114).astype(float); C = H[:, 4] == 1; v21 = H[:, 5] / 441
x = np.log(A); win = (A >= 1000) & (A < 6000)
orb = H[:, 0]; NO = int(orb.max()) + 1
p(f"boards {len(H)}; pooled band black shares {np.round(fbar, 4).tolist()}")
edges = np.array([1000, 1250, 1500, 1750, 2000, 2500, 3000, 4000, 6000])
abin = np.clip(np.searchsorted(edges, A, side="right") - 1, 0, len(edges) - 2)
cellJA = j * 16 + abin


def wsd(v, grp, sel):
    G = int(grp.max()) + 1; c = np.bincount(grp[sel], minlength=G); m = np.bincount(grp[sel], v[sel], G) / np.maximum(c, 1)
    return np.std(v[sel] - m[grp[sel]])


for nm, v in (("f", f), ("f_comp", fcomp), ("f_exc", fexc), ("y300", y300)):
    p(f"  {nm}: mean {v[win].mean():.4f}, within-entrance sd (window) {wsd(v, j, win):.4f}, "
      f"corr with log A (window) {np.corrcoef(v[win], x[win])[0, 1]:+.3f}")
p(f"  corr(f_comp, f_exc) window {np.corrcoef(fcomp[win], fexc[win])[0, 1]:+.3f}; corr(f_comp, y300) {np.corrcoef(fcomp[win], y300[win])[0, 1]:+.3f}")


def fe_ols(y, Xs, grp, sel, ww):
    ww = ww * sel; G = int(grp.max()) + 1
    def dm(v):
        s = np.bincount(grp, ww * v, G); c = np.bincount(grp, ww, G); return v - (s / np.maximum(c, 1e-12))[grp]
    X = np.stack([dm(v) for v in Xs], 1); yd = dm(y)
    return np.linalg.solve((X * ww[:, None]).T @ X, (X * ww[:, None]).T @ yd)


rng = np.random.default_rng(1); NB = 200
WB = rng.multinomial(NO, np.ones(NO) / NO, size=NB).astype(float)
sc = {"f_comp": wsd(fcomp, j, win), "f_exc": wsd(fexc, j, win), "y300": wsd(y300, j, win), "f": wsd(f, j, win)}
settings = [("all, FE entrance", j, win, []), ("all, FE entrance x A bin", cellJA, win, []),
            ("C only, FE entrance", j, win & C, []), ("all, FE entrance, + 21x21 share", j, win, [v21]),
            ("C only, FE entrance, + 21x21 share", j, win & C, [v21])]
for label, main in (("success ~ f_comp + f_exc", [("f_comp", fcomp), ("f_exc", fexc)]),
                    ("success ~ y300 + f_exc", [("y300", y300), ("f_exc", fexc)]),
                    ("success ~ f (reference)", [("f", f)])):
    p(f"\n{label}  (per within-entrance sd; [95% orbit bootstrap]); and the log A slope with these regressors")
    for nm, grp, sel, extra in settings:
        Xs = [v for _, v in main] + extra
        fn = lambda ww: fe_ols(succ, Xs, grp, sel, ww[orb])
        fx = lambda ww: fe_ols(succ, [x] + Xs, grp, sel, ww[orb])[0]
        e = fn(np.ones(NO)); bs = np.array([fn(WB[b]) for b in range(NB)])
        ex = fx(np.ones(NO)); bx = np.array([fx(WB[b]) for b in range(NB)])
        parts = [f"{k} {e[i] * sc[k]:+.4f} [{np.quantile(bs[:, i], .025) * sc[k]:+.4f},{np.quantile(bs[:, i], .975) * sc[k]:+.4f}]"
                 for i, (k, _) in enumerate(main)]
        p(f"  {nm}: " + "; ".join(parts) + (f"; log A slope {ex:+.4f} [{np.quantile(bx, .025):+.4f},{np.quantile(bx, .975):+.4f}]"
                                             if "x A bin" not in nm else ""))
open("paper3/p3_blackdecomp.log", "w", encoding="utf-8").write("\n".join(log) + "\n")
