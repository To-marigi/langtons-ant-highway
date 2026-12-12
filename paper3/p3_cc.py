"""PREREG_color_confirm.md: confirmation of two F3 findings on a new sample.
  H1  checklist pairs at path lag 1, both external and visited: colour phi, same pass vs different pass (F3§1, p3_checks (d))
  H2  tree closure TP1 (and T1) of P(no mine) given the run's visited pattern (F3§2 B, p3_closure3.py)
Run from the repository root of the checkout holding trans_n5.npy and family_n5.npy:
  python <path>/paper3/p3_cc.py sample        reproduce the sample chain (s21 and earlier) and draw the new sample
  python <path>/paper3/p3_cc.py check [L]     code check on the s5 sample (first 50,000 orbits; F§24 records); no verdict
  python <path>/paper3/p3_cc.py run [L]       judged run
L: stop after L new chunks (kill/resume test). Recorder: explore_closure_rec.batch (unchanged, CAP 40).
Raw chunks of CH orbits are written atomically (tmp + rename) and skipped on restart; bootstrap replicates are appended
to a checkpoint file and resumed.
"""
import sys, os, json, glob, time
import numpy as np
sys.path.insert(0, os.getcwd())
from fate_confirm import tables
from explore_mines import main_words
import explore_closure_rec as rec

SEED = 20261240; M_RUN = 200_000; CH = 20_000; NBOOT = 200; RAW = "paper3/p3cc_raw"
CAPREC = rec.CAP
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)


# ---------------------------------------------------------------- sample
def sample():
    from frontier2_confirm import sample as s21, SEED as SEED21, M_RUN as M21
    T, fam_all, cf21, cand21, badf21 = s21()
    r21 = json.load(open("frontier2_confirm_results.json", encoding="utf-8"))
    assert int(np.unique(fam_all[cf21]).size) == r21["families"], "s21 sample not reproduced (families)"
    assert int(badf21.sum()) == r21["excluded_families"], "s21 exclusion not reproduced"
    assert int(cand21.size) == r21["n_candidates"], "s21 candidates not reproduced"
    badf = badf21.copy(); badf[fam_all[cf21]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    assert not np.isin(fam_all[cf], fam_all[cf21]).any(), "family overlap with the s21 sample"
    assert not badf[fam_all[cf]].any(), "excluded family in the sample"
    return T, fam_all, cf, cand, badf


# ---------------------------------------------------------------- recording
def record(cf, T, tag, limit=None):
    legal, good, bad, known = tables()
    gcodes, gwords = main_words()
    done = 0
    for c0 in range(0, cf.size, CH):
        fn = f"{RAW}_{tag}_{c0}.npz"
        if os.path.exists(fn): continue
        if limit is not None and done >= limit: print("stopped (limit)"); return False
        c = cf[c0:c0 + CH]; M = c.size
        head = np.full((M, CAPREC, 4), -2, np.int64); reads = np.full((M, CAPREC, rec.NS), -2, np.int32)
        nr = np.zeros((M, 1), np.int64)
        t0 = time.time(); rec.batch(c, T[c], legal, gcodes, gwords, 1024, head, reads, nr)
        keep = head[:, :, 0] >= 0
        orb = np.repeat(np.arange(c0, c0 + M), CAPREC).reshape(M, CAPREC)[keep]
        tmp = fn + ".tmp.npz"
        np.savez_compressed(tmp, orb=orb, head=head[keep], reads=reads[keep], overflow=int((nr[:, 0] >= CAPREC).sum()))
        os.replace(tmp, fn); done += 1
        print(f"{tag} chunk {c0}: {M} orbits {time.time() - t0:.0f}s, runs {int(keep.sum())}, "
              f"overflow {int((nr[:, 0] >= CAPREC).sum())}", flush=True)
    return True


def load(files):
    Z = [np.load(f) for f in files]
    return (np.concatenate([z["orb"] for z in Z]), np.concatenate([z["head"] for z in Z]),
            np.concatenate([z["reads"] for z in Z]), sum(int(z["overflow"]) for z in Z))


# ---------------------------------------------------------------- analysis
class Data:
    def __init__(self, orb, head, reads, fam_of_orbit):
        k = head[:, 3] == 1                                  # letter at rel 22 on the main path (F§24)
        self.n_offpath = int((~k).sum())
        self.orb = orb[k]; H = head[k]; RD = reads[k]
        self.j = H[:, 0]; self.succ = H[:, 2] == 114
        self.ext = RD >= 0; self.mis = self.ext & ((RD & 1) == 1); self.vis = self.ext & (((RD >> 1) & 1) == 1)
        self.age = np.where(self.ext, RD >> 2, -1)
        self.nomine = ~self.mis.any(1); self.NJ = int(self.j.max()) + 1; self.NS = RD.shape[1]
        self.fam = fam_of_orbit[self.orb]
        uf, self.fi = np.unique(self.fam, return_inverse=True); self.nf = uf.size
        gcodes, self.gwords = main_words()
        self._prep()

    def _positions(self, e):
        x = DX[0]; y = DY[0]; d = 0; P = []
        for s in range(23, 115):
            P.append((x, y)); q = self.gwords[e, s - 22]
            d = (d + 1) & 3 if q == 1 else (d + 3) & 3
            x += DX[d]; y += DY[d]
        return np.array(P)

    def _prep(self):
        NS = self.NS; self.pre = []; self.pos_conflict = 0
        for e in range(self.NJ):
            r = np.where(self.j == e)[0]; P = self._positions(e)
            cheb = np.max(np.abs(P[:, None, :] - P[None, :, :]), 2)
            E = self.ext[r]; V = self.vis[r].astype(np.int64); M = self.mis[r]; Ag = self.age[r]
            for s in range(NS):                                # validity: a cell read again on the path is internal
                if (cheb[s, :s] == 0).any() or (P[s] == 0).all(): self.pos_conflict += int(E[:, s].sum())
            par = np.full(E.shape, -1)
            for s in range(NS):
                cand = [t for t in range(s) if 0 < cheb[s, t] <= 1]
                cand.sort(key=lambda t: (cheb[s, t], -t))
                for t in reversed(cand):
                    par[:, s] = np.where(E[:, t], t, par[:, s])
            ri, si = np.nonzero(E & (par >= 0)); pt = par[ri, si]
            uc = V[ri, si] * 2 + V[ri, pt]
            pc = np.where(uc == 3, np.where(np.abs(Ag[ri, si] - Ag[ri, pt]) <= 200, 3, 4), uc)
            self.pre.append(dict(r=r, E=E, V=V, M=M, ri=ri, si=si, pt=pt, uc=uc, pc=pc, zs=~M[ri, si], zp=~M[ri, pt]))

    def closures(self, w):
        """per-run predictions of P(no mine): M0, V0, T1, TP1 (tables weighted by run weights w)"""
        NS = self.NS; out = {m: np.ones(len(self.j)) for m in ("M0", "V0", "T1", "TP1")}
        for d in self.pre:
            r = d["r"]; ww = w[r]; E, V, M = d["E"], d["V"], d["M"]
            n0 = (ww[:, None] * E).sum(0); z0 = (ww[:, None] * (E & ~M)).sum(0)
            l0 = np.log(np.maximum(z0 / np.maximum(n0, 1e-12), 1e-300))
            out["M0"][r] = np.exp(np.where(E, l0[None, :], 0.0).sum(1))
            num = np.zeros((NS, 2)); den = np.zeros((NS, 2))
            for u in (0, 1):
                sel = E & (V == u)
                den[:, u] = (ww[:, None] * sel).sum(0); num[:, u] = (ww[:, None] * (sel & ~M)).sum(0)
            lq = np.log(np.maximum(num / np.maximum(den, 1e-12), 1e-300))
            sidx = np.broadcast_to(np.arange(NS)[None, :], E.shape)
            base = np.where(E, lq[sidx, V], 0.0).sum(1)
            out["V0"][r] = np.exp(base)
            for split, nm in ((False, "T1"), (True, "TP1")):
                code = d["pc"] if split else d["uc"]; NC = 5 if split else 4
                idx = (d["si"] * NS + d["pt"]) * NC + code; L = NS * NS * NC
                wr = ww[d["ri"]] * d["zp"]
                den2 = np.bincount(idx, wr, L); num2 = np.bincount(idx, wr * d["zs"], L)
                n_u = np.bincount(idx, d["zp"].astype(float), L)
                lc = np.log(np.maximum(num2 / np.maximum(den2, 1e-12), 1e-300))
                lm = lq[d["si"], d["uc"] // 2]
                term = np.where(n_u[idx] >= 20, lc[idx], lm) - lm
                out[nm][r] = np.exp(base + np.bincount(d["ri"], term, len(r)))
        return out

    def markov_point(self):
        """F3§1 path-order Markov closure, point estimate (unit weights)"""
        NS = self.NS; pred = np.ones(len(self.j))
        nxt = np.full(self.ext.shape, -1)
        for s in range(NS - 2, -1, -1): nxt[:, s] = np.where(self.ext[:, s + 1], s + 1, nxt[:, s + 1])
        first = np.where(self.ext.any(1), self.ext.argmax(1), -1)
        Ef = self.ext.astype(float); Z0 = (self.ext & ~self.mis).astype(float)
        for e in range(self.NJ):
            r = np.where(self.j == e)[0]; Ee, Ze = Ef[r], Z0[r]
            q = Ze.sum(0) / np.maximum(Ee.sum(0), 1e-12)
            c = (Ze.T @ Ze) / np.maximum(Ze.T @ Ee, 1e-12)
            lm = np.zeros(len(r)); f = first[r]; has = f >= 0
            lm[has] = np.log(np.maximum(q[f[has]], 1e-300)); nx = nxt[r]; ex = self.ext[r]
            for s in range(NS):
                m = ex[:, s] & (nx[:, s] >= 0)
                if m.any(): lm[m] += np.log(np.maximum(c[s, nx[m, s]], 1e-300))
            pred[r] = np.exp(lm)
        return self.nomine.mean() / pred.mean()

    def ratios(self, w):
        P = self.closures(w); res = {}
        for e in list(range(self.NJ)) + ["pooled"]:
            m = (self.j == e) if e != "pooled" else np.ones(len(self.j), bool)
            ww = w[m]; o = np.sum(ww * self.nomine[m]) / ww.sum()
            res[e] = {k: o / (np.sum(ww * P[k][m]) / ww.sum()) for k in P}
        return res

    def phi(self, w, d=1):
        """H1: mean over (entrance, step) cells with >= 200 unweighted pairs of the colour phi, both external and visited,
        same pass (|age difference| <= 200) / different pass, path lag d"""
        req = self.gwords[:, 1:]
        out = {}
        for cl in ("same", "diff"):
            tot = 0.0; cnt = 0
            for e in range(self.NJ):
                m = np.where(self.j == e)[0]
                X = self.mis[m]; blk = np.where(req[e][None, :] == 1, X, ~X) & self.ext[m]
                a, b = blk[:, :-d].astype(float), blk[:, d:].astype(float)
                both = self.vis[m][:, :-d] & self.vis[m][:, d:]
                dt = np.abs(self.age[m][:, :-d] - self.age[m][:, d:])
                sel = both & ((dt <= 200) if cl == "same" else (dt > 200))
                nn_u = sel.sum(0); W = w[m][:, None] * sel; nn = W.sum(0)
                ma = (W * a).sum(0) / np.maximum(nn, 1e-12); mb = (W * b).sum(0) / np.maximum(nn, 1e-12)
                cov = (W * a * b).sum(0) / np.maximum(nn, 1e-12) - ma * mb
                sd = np.sqrt(ma * (1 - ma) * mb * (1 - mb)); g = (nn_u >= 200) & (sd > 1e-9)
                tot += (cov[g] / sd[g]).sum(); cnt += int(g.sum())
            out[cl] = tot / max(cnt, 1); out[f"n_{cl}"] = cnt
        out["same_minus_diff"] = out["same"] - out["diff"]
        return out

    def stats(self, w):
        r = self.ratios(w); ph = self.phi(w)
        v = [ph["same"], ph["diff"], ph["same_minus_diff"], r["pooled"]["TP1"], r["pooled"]["T1"], r["pooled"]["V0"], r["pooled"]["M0"]]
        v += [r[e]["TP1"] for e in range(self.NJ)]
        return np.array(v)


NAMES = ["phi_same", "phi_diff", "phi_same_minus_diff", "TP1", "T1", "V0", "M0"]


def bootstrap(D, ckpt, nboot=NBOOT, seed=SEED):
    """family bootstrap; replicate b uses default_rng([seed, b]); replicates appended to ckpt (.npy via tmp) and resumed"""
    done = np.load(ckpt) if os.path.exists(ckpt) else np.zeros((0, len(NAMES) + D.NJ))
    t0 = time.time()
    for b in range(len(done), nboot):
        cnt = np.bincount(np.random.default_rng([seed, b]).integers(0, D.nf, D.nf), minlength=D.nf).astype(float)
        done = np.vstack([done, D.stats(cnt[D.fi])])
        if (b + 1) % 10 == 0 or b + 1 == nboot:
            tmp = ckpt + ".tmp.npy"; np.save(tmp, done); os.replace(tmp, ckpt)
            print(f"  bootstrap {b + 1}/{nboot} ({time.time() - t0:.0f}s)", flush=True)
    return done


def verdicts(est, lo, hi):
    i = {n: k for k, n in enumerate(NAMES)}
    # H1
    if lo[i["phi_same"]] > 0.05 and lo[i["phi_same_minus_diff"]] > 0.05: h1 = "支持"
    elif hi[i["phi_same"]] < 0.05 or hi[i["phi_same_minus_diff"]] < 0.0: h1 = "不支持"
    else: h1 = "決まらない"
    # H2 (primary TP1), secondary T1 with the same rule
    def rule(k):
        if hi[i[k]] < 2.0: return "支持"
        if lo[i[k]] >= 2.0: return "不支持"
        return "決まらない"
    return dict(H1=h1, H2=rule("TP1"), H2_secondary_T1=rule("T1"))


def summarize(D, ckpt, nboot=NBOOT):
    est = D.stats(np.ones(len(D.j)))
    B = bootstrap(D, ckpt, nboot)
    lo, hi = np.quantile(B, .025, axis=0), np.quantile(B, .975, axis=0)
    res = {"n": dict(runs=int(len(D.j)), offpath_excluded=D.n_offpath, families=int(D.nf),
                     phi_cells_same=D.phi(np.ones(len(D.j)))["n_same"], phi_cells_diff=D.phi(np.ones(len(D.j)))["n_diff"])}
    res["validity"] = dict(p_succ_given_nomine=float(D.succ[D.nomine].mean()), p_succ_given_mine=float(D.succ[~D.nomine].mean()),
                           position_conflicts=int(D.pos_conflict))
    res["estimates"] = {n: dict(est=float(est[k]), lo=float(lo[k]), hi=float(hi[k])) for k, n in enumerate(NAMES)}
    res["TP1_by_entrance"] = {str(e): dict(runs=int((D.j == e).sum()), est=float(est[len(NAMES) + e]),
                                           lo=float(lo[len(NAMES) + e]), hi=float(hi[len(NAMES) + e])) for e in range(D.NJ)}
    res["markov_point"] = float(D.markov_point())
    # split-half (point): fit on the families with even index, evaluate on the odd ones, and the reverse
    sh = []
    for half in (0, 1):
        wtr = ((D.fi % 2) == half).astype(float); te = ~wtr.astype(bool); P = D.closures(wtr)
        sh.append({k: float(D.nomine[te].mean() / P[k][te].mean()) for k in ("TP1", "T1")})
    res["split_half"] = sh
    res["verdict"] = verdicts(est, lo, hi)
    return res


def check(limit=None):
    T = np.load("trans_n5.npy").astype(np.int64); fam_all = np.load("family_n5.npy")
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:50000]
    if not record(cf, T, "check", limit): return
    fs = sorted(glob.glob(f"{RAW}_check_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
    o1, h1, r1, ov = load(fs)
    old = sorted(glob.glob("explore_closure_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
    o2, h2, r2, _ = load(old)
    res = {"overflow": ov, "identical_to_F24_records": bool(np.array_equal(o1, o2) and np.array_equal(h1, h2) and np.array_equal(r1, r2))}
    D = Data(o1, h1, r1, fam_all[cf])
    res.update(summarize(D, "paper3/p3cc_boot_check.npy", nboot=50))
    res["discovery_values"] = dict(phi_same=0.130, phi_diff=-0.009, TP1=1.31, T1=1.37, V0=2.92, M0=5.78, markov=2.59, runs=145199)
    json.dump(res, open("paper3/p3cc_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps({k: v for k, v in res.items() if k != "TP1_by_entrance"}, ensure_ascii=False, indent=1))


def run(limit=None):
    T, fam_all, cf, cand, badf = sample()
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}", flush=True)
    if not record(cf, T, "run", limit): return
    fs = sorted(glob.glob(f"{RAW}_run_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
    o, h, r, ov = load(fs)
    D = Data(o, h, r, fam_all[cf])
    res = {"overflow": ov}
    res.update(summarize(D, "paper3/p3cc_boot_run.npy"))
    v = res["validity"]
    res["valid"] = bool(ov == 0 and v["p_succ_given_nomine"] >= 0.999 and v["p_succ_given_mine"] <= 0.001 and v["position_conflicts"] == 0)
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("paper3/p3cc_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    if sys.argv[1] == "run": run(lim)
    elif sys.argv[1] == "sample":
        T, fam_all, cf, cand, badf = sample()
        print(f"samples reproduced; candidates {cand.size}, excluded families {int(badf.sum())}, "
              f"sample families {np.unique(fam_all[cf]).size}")
    else: check(lim)
