"""Analysis of attempts_200000.npz following PREREG_attempts.md.
Part A = preregistered quantities. Part B = post-hoc (labelled as such)."""
import json, sys
import numpy as np

z = np.load(sys.argv[1] if len(sys.argv) > 1 else "attempts_200000.npz")
T, runs, info = z["T"], z["runs"], z["info"]
M = len(T); CAP = runs.shape[1]
nr, flag, A, lastv = info.T
rng = np.random.default_rng(0)
out = {"M": int(M)}
out["edge_aborts"] = int((flag == -1).sum())
out["overflow"] = int((flag > 0).sum())
out["last_violation_ge_T_plus_9"] = int((lastv >= T + 9).sum())
fin = runs[:, CAP - 1]
out["final_run_lt_208"] = int((fin[:, 0] < 208).sum())
ok = flag >= 0
A = A.astype(float)
lam = ok.sum() / A[ok].sum() * 1e3
out["lambda_per_1000_cells"] = lam

idx = np.arange(CAP - 1)[None, :]
valid = (idx < nr[:, None]) & ok[:, None]


def boot(f, n=400):
    v = []
    for _ in range(n):
        s = rng.integers(0, M, M)
        v.append(f(s))
    return [float(np.quantile(v, .025)), float(np.quantile(v, .975))]


out["thresholds"] = {}
for L in (52, 104, 156, 208):
    F = ((runs[:, :CAP - 1, 0] >= L) & valid).sum(1)
    F = F[ok]; Ao = A[ok]; K = F + 1
    rate = K.sum() / Ao.sum() * 1e3; p = len(K) / K.sum()
    # (4a) F vs geometric with the same p: variance ratio
    def vr(s):
        f = F[s]; pp = len(f) / (f + 1).sum()
        return f.var() / ((1 - pp) / pp ** 2)
    # (4b) attempt-rate dispersion: within area deciles, var(K)/mean(K)  (prereg)
    q = np.quantile(Ao, np.linspace(0, 1, 11)); b = np.clip(np.searchsorted(q, Ao, side="right") - 1, 0, 9)
    def disp(s):
        r = []
        for j in range(10):
            m = b[s] == j; k = K[s][m]
            r.append(k.var() / k.mean())
        return float(np.mean(r))
    # post-hoc: failures given area, F|A ~ Poisson(mu_f A) under homogeneity -> var/mean of F within deciles
    def dispF(s):
        r = []
        for j in range(10):
            m = b[s] == j; f = F[s][m]
            r.append(f.var() / max(f.mean(), 1e-12))
        return float(np.mean(r))
    dens = [float(F[b == j].sum() / Ao[b == j].sum() * 1e3) for j in range(10)]
    out["thresholds"][L] = dict(
        attempts_per_1000_cells=rate, success_prob=p, identity_check=rate * p,
        mean_failures=float(F.mean()), frac_orbits_with_failure=float((F > 0).mean()),
        F_var_over_geometric=float(vr(np.arange(len(F)))), F_var_over_geometric_CI=boot(vr),
        K_disp_within_area_deciles=disp(np.arange(len(K))), K_disp_CI=boot(disp, 200),
        posthoc_F_disp_within_deciles=dispF(np.arange(len(F))), posthoc_F_disp_CI=boot(dispF, 200),
        posthoc_failure_density_by_area_decile=dens,
        area_decile_edges=[float(v) for v in q])

# (5) geometry, attempts reaching 104
r = runs[:, :CAP - 1]; v104 = valid & (r[:, :, 0] >= 104)
nonhw_fail = int((v104 & (r[:, :, 3] == 1)).sum())
hw_fail = v104 & (r[:, :, 3] == 0)
Lf = r[:, :, 0][hw_fail] / 104.0; kf = r[:, :, 2][hw_fail]
sk = fin[ok & (fin[:, 3] == 0), 2]
out["geometry"] = dict(failed_attempts_ge104=int(v104.sum()), nonhighway_failed=nonhw_fail,
                       highway_type_failed=int(hw_fail.sum()),
                       frac_failed_len_le_kexit_plus1=float(np.mean(Lf <= kf + 1)) if len(Lf) else None,
                       success_nonhighway=int((ok & (fin[:, 3] == 1)).sum()),
                       success_kexit_quantiles=[int(np.quantile(sk, q)) for q in (.1, .5, .9, .99)],
                       failed_kexit_quantiles=[int(np.quantile(kf, q)) for q in (.1, .5, .9, .99)] if len(kf) else None)
bins = [0, 5, 10, 15, 20, 30, 50, 10 ** 6]; tab = []
for a, bb in zip(bins[:-1], bins[1:]):
    ns = int(((sk >= a) & (sk < bb)).sum()); nf = int(((kf >= a) & (kf < bb)).sum())
    if ns + nf: tab.append([a, bb, ns, nf, ns / (ns + nf)])
out["geometry"]["success_rate_by_kexit"] = tab
print(json.dumps(out, indent=1))
json.dump(out, open("attempts_analysis.json", "w"), indent=1)
