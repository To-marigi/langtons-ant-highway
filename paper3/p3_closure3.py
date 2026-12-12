"""paper3 F3§2 B (exploratory, DESIGN_color_stage1.md): closures with pairs chosen by board distance, given the run's
visited/fresh pattern. Data: F§24 records explore_closure_*.npz. Run from the repository root of the checkout holding them.
  V0      prod_{s ext} q[s, u_s],  q = P(no mine | external, u), u = visited flag          (independent given u)
  Vr      V0 * prod_{pairs, Chebyshev distance <= r, both ext} P00(pair | u_a, u_b) / (q[a,u_a] q[b,u_b])   r = 1, 2
  Pr      as Vr, the both-visited pair tables split by same pass (|age difference| <= 200)
V1-P2 (pair-product) diverge on loopy pair graphs; T/TP (added after that, tree closures): each external read\nconditioned on one parent = the nearest earlier external read within distance r (ties: the most recent), its table\nper (s, parent, u_s, u_parent[, same pass]); prediction prod P(m_s=0 | m_parent=0, ...) is a proper probability.\nA pair correction is used only when its table cell has >= 20 runs (in the unweighted data); otherwise factor 1.
Board positions of the checklist cells come from the main-path walk of each entrance (rotation does not change distances).
ratio = observed P(no mine) / mean prediction, per entrance and pooled. Orbit bootstrap, 200 replicates.
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from explore_mines import main_words

fs = sorted(glob.glob("explore_closure_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
orb = np.concatenate([z["orb"] for z in Z]); H = np.concatenate([z["head"] for z in Z]); RD = np.concatenate([z["reads"] for z in Z])
k = H[:, 3] == 1
orb, H, RD = orb[k], H[k], RD[k]
j = H[:, 0]; ext = RD >= 0; mis = ext & ((RD & 1) == 1); vis = ext & (((RD >> 1) & 1) == 1); age = np.where(ext, RD >> 2, -1)
nomine = ~mis.any(1); NJ = int(j.max()) + 1; NS = RD.shape[1]
gcodes, gwords = main_words()
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.append(s)


def positions(e):
    x = DX[0]; y = DY[0]; d = 0; P = []
    for s in range(23, 115):
        P.append((x, y)); q = gwords[e, s - 22]
        d = (d + 1) & 3 if q == 1 else (d + 3) & 3
        x += DX[d]; y += DY[d]
    return np.array(P)


uo, oi = np.unique(orb, return_inverse=True); NO = len(uo)
MODELS = ["V0", "V1", "V2", "P1", "P2", "T1", "T2", "TP1", "TP2"]
pre = []                     # per entrance: run rows, pair lists and flattened codes
for e in range(NJ):
    r = np.where(j == e)[0]; P = positions(e)
    cheb = np.max(np.abs(P[:, None, :] - P[None, :, :]), 2)
    E = ext[r]; V = vis[r].astype(np.int64); M = mis[r]; Ag = age[r]
    d = dict(r=r, E=E, V=V, M=M)
    for rad in (1, 2):
        a, b = np.where(np.triu(cheb <= rad, 1) & (cheb > 0))
        both = E[:, a] & E[:, b]
        ri, pi = np.nonzero(both)
        uc = V[ri, a[pi]] * 2 + V[ri, b[pi]]                                  # 0..3
        same = np.abs(Ag[ri, a[pi]] - Ag[ri, b[pi]]) <= 200
        pc = np.where(uc == 3, np.where(same, 3, 4), uc)                     # 0..4
        z00 = ~M[ri, a[pi]] & ~M[ri, b[pi]]
        d[rad] = dict(a=a, b=b, ri=ri, pi=pi, uc=uc, pc=pc, z00=z00, npair=len(a))
        # tree: parent of s = the external earlier read within distance rad, nearest first, then the most recent
        par = np.full(E.shape, -1)
        for s_ in range(NS):
            cand = [t for t in range(s_) if 0 < cheb[s_, t] <= rad]
            cand.sort(key=lambda t: (cheb[s_, t], -t))
            for t in reversed(cand):
                par[:, s_] = np.where(E[:, t], t, par[:, s_])
        ri2, si2 = np.nonzero(E & (par >= 0))
        pt = par[ri2, si2]
        uc2 = V[ri2, si2] * 2 + V[ri2, pt]
        same2 = np.abs(Ag[ri2, si2] - Ag[ri2, pt]) <= 200
        pc2 = np.where(uc2 == 3, np.where(same2, 3, 4), uc2)
        d[f"t{rad}"] = dict(ri=ri2, si=si2, pt=pt, uc=uc2, pc=pc2, zs=~M[ri2, si2], zp=~M[ri2, pt])
    pre.append(d)
ne = sum(int(pre[e]["E"].sum()) for e in range(NJ))
n1 = sum(len(pre[e]["t1"]["ri"]) for e in range(NJ)); n2 = sum(len(pre[e]["t2"]["ri"]) for e in range(NJ))
p(f"external reads {ne}: with a parent at distance 1 {n1 / ne:.3f}; at distance <= 2 {n2 / ne:.3f}")
p(f"runs {len(H)}; pairs per entrance at distance 1: {[pre[e][1]['npair'] for e in range(NJ)]}; "
  f"<= 2: {[pre[e][2]['npair'] for e in range(NJ)]}")


def predictions(w):
    out = {m: np.ones(len(H)) for m in MODELS}
    for e in range(NJ):
        d = pre[e]; r = d["r"]; ww = w[r]; E, V, M = d["E"], d["V"], d["M"]
        num = np.zeros((NS, 2)); den = np.zeros((NS, 2))
        for u in (0, 1):
            sel = E & (V == u)
            den[:, u] = (ww[:, None] * sel).sum(0); num[:, u] = (ww[:, None] * (sel & ~M)).sum(0)
        q = num / np.maximum(den, 1e-12)
        lq = np.log(np.maximum(q, 1e-300))
        s_idx = np.broadcast_to(np.arange(NS)[None, :], E.shape)
        base = np.where(E, lq[s_idx, V], 0.0).sum(1)
        out["V0"][r] = np.exp(base)
        for rad in (1, 2):
            g = d[rad]; npair = g["npair"]
            for split, nm in ((False, f"V{rad}"), (True, f"P{rad}")):
                code = g["pc"] if split else g["uc"]; NC = 5 if split else 4
                idx = g["pi"] * NC + code
                n_w = np.bincount(idx, ww[g["ri"]], npair * NC); z_w = np.bincount(idx, ww[g["ri"]] * g["z00"], npair * NC)
                n_u = np.bincount(idx, minlength=npair * NC)
                l00 = np.log(np.maximum(z_w / np.maximum(n_w, 1e-12), 1e-300))
                ua = g["uc"] // 2; ub = g["uc"] % 2
                corr = l00[idx] - lq[g["a"][g["pi"]], ua] - lq[g["b"][g["pi"]], ub]
                corr = np.where(n_u[idx] >= 20, corr, 0.0)
                out[nm][r] = np.exp(base + np.bincount(g["ri"], corr, len(r)))
        for rad in (1, 2):
            g = d[f"t{rad}"]
            for split, nm in ((False, f"T{rad}"), (True, f"TP{rad}")):
                code = g["pc"] if split else g["uc"]; NC = 5 if split else 4
                idx = (g["si"] * NS + g["pt"]) * NC + code; L = NS * NS * NC
                wr = ww[g["ri"]] * g["zp"]                                  # condition on the parent having no mine
                den = np.bincount(idx, wr, L); num = np.bincount(idx, wr * g["zs"], L)
                n_u = np.bincount(idx, g["zp"].astype(float), L)
                lc = np.log(np.maximum(num / np.maximum(den, 1e-12), 1e-300))
                lm = lq[g["si"], g["uc"] // 2]
                term = np.where(n_u[idx] >= 20, lc[idx], lm) - lm           # replace the marginal by the conditional
                out[nm][r] = np.exp(base + np.bincount(g["ri"], term, len(r)))
    return out


def summary(w):
    P = predictions(w); res = {}
    for e in list(range(NJ)) + ["pooled"]:
        m = (j == e) if e != "pooled" else np.ones(len(H), bool)
        ww = w[m]; res[e] = [np.sum(ww * nomine[m]) / ww.sum()] + [np.sum(ww * P[key][m]) / ww.sum() for key in MODELS]
    return res


if os.environ.get("P3SPLIT"):
    # post hoc out-of-sample check: fit on orbits with even index, evaluate on odd, and the reverse
    for half in (0, 1):
        wtr = ((oi % 2) == half).astype(float); te = ~wtr.astype(bool)
        P = predictions(wtr)
        o = nomine[te].mean()
        p(f"fit on half {half}, evaluate on the other ({int(te.sum())} runs): observed {o:.4f}; ratios " +
          ", ".join(f"{m} {o / P[m][te].mean():.2f}" for m in ("V0", "T1", "TP1", "T2", "TP2")))
        for e in range(NJ):
            m_ = te & (j == e)
            p(f"   entrance {e}: " + ", ".join(f"{m} {nomine[m_].mean() / P[m][m_].mean():.2f}" for m in ("V0", "T1", "TP1")))
    open("paper3/p3_closure3_split.log", "w", encoding="utf-8").write("\n".join(log) + "\n")
    sys.exit(0)
est = summary(np.ones(len(H)))
rng = np.random.default_rng(1); B = int(os.environ.get("P3B", 200)); bs = []
for b in range(B):
    bs.append(summary(rng.multinomial(NO, np.ones(NO) / NO)[oi].astype(float)))
    if (b + 1) % 50 == 0: print(f"  bootstrap {b + 1}/{B}", flush=True)
p("\nobserved P(no mine) and observed/predicted ratio [95% orbit bootstrap]")
p("entrance   runs  observed  " + "  ".join(f"{k:>20s}" for k in MODELS))
for e in list(range(NJ)) + ["pooled"]:
    m = (j == e) if e != "pooled" else np.ones(len(H), bool)
    row = f"{str(e):>8s} {int(m.sum()):6d}  {est[e][0]:.4f}  "
    for i in range(1, len(MODELS) + 1):
        rr = est[e][0] / est[e][i]; rb = np.array([x[e][0] / x[e][i] for x in bs])
        row += f"  {rr:7.2f} [{np.quantile(rb, .025):.2f},{np.quantile(rb, .975):.2f}]"
    p(row)
open("paper3/p3_closure3.log", "w", encoding="utf-8").write("\n".join(log) + "\n")
