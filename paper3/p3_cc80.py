"""PREREG_color_confirm.md, addendum 1 (PREREG_color_confirm_addendum1.md): the judged run again on the same sample with
the recorder's per-orbit run cap raised from 40 to 80 (p3_rec80.py; nothing else changed). Analysis: p3_cc.py unchanged.
Run from the repository root of the checkout holding the data:
  python <path>/paper3/p3_cc80.py check [L]   code check on s5 (first 50,000): records identical to F§24; no verdict
  python <path>/paper3/p3_cc80.py record [L]  record the judged sample (seed 20261240), then the identity check against
                                              the first run (p3cc_raw_run_*): every orbit below the old cap identical,
                                              and for orbits at the old cap the first 40 runs identical. Stops if not.
  python <path>/paper3/p3_cc80.py run         analysis and verdicts (only after record passed)
Validity (addendum): no orbit reaches the new cap of 80 runs, plus the conditions of the preregistration.
"""
import sys, os, json, glob, time
import numpy as np
sys.path.insert(0, os.getcwd())
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_cc as cc
import p3_rec80 as rec
from fate_confirm import tables
from explore_mines import main_words

RAW = "paper3/p3cc80_raw"; CH = 20_000


def record(cf, T, tag, limit=None):
    legal, good, bad, known = tables(); gcodes, gwords = main_words(); done = 0
    for c0 in range(0, cf.size, CH):
        fn = f"{RAW}_{tag}_{c0}.npz"
        if os.path.exists(fn): continue
        if limit is not None and done >= limit: print("stopped (limit)"); return False
        c = cf[c0:c0 + CH]; M = c.size
        head = np.full((M, rec.CAP, 4), -2, np.int64); reads = np.full((M, rec.CAP, rec.NS), -2, np.int32)
        nr = np.zeros((M, 1), np.int64)
        t0 = time.time(); rec.batch(c, T[c], legal, gcodes, gwords, 1024, head, reads, nr)
        keep = head[:, :, 0] >= 0
        orb = np.repeat(np.arange(c0, c0 + M), rec.CAP).reshape(M, rec.CAP)[keep]
        tmp = fn + ".tmp.npz"
        np.savez_compressed(tmp, orb=orb, head=head[keep], reads=reads[keep], overflow=int((nr[:, 0] >= rec.CAP).sum()),
                            nr=nr[:, 0])
        os.replace(tmp, fn); done += 1
        print(f"{tag} chunk {c0}: {M} orbits {time.time() - t0:.0f}s, runs {int(keep.sum())}, max {int(nr.max())}, "
              f"reached cap 80: {int((nr[:, 0] >= rec.CAP).sum())}, reached 40: {int((nr[:, 0] >= 40).sum())}", flush=True)
    return True


def files(tag, raw=RAW):
    return sorted(glob.glob(f"{raw}_{tag}_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))


def check(limit=None):
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:50000]
    if not record(cf, T, "check", limit): return
    o1, h1, r1, ov = cc.load(files("check"))
    old = sorted(glob.glob("explore_closure_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
    o2, h2, r2, _ = cc.load(old)
    res = dict(reached_cap80=ov, identical_to_F24_records=bool(np.array_equal(o1, o2) and np.array_equal(h1, h2) and np.array_equal(r1, r2)))
    json.dump(res, open("paper3/p3cc80_check.json", "w"), indent=1); print(res)


def identity():
    """the new records vs the first run's: per orbit, the first min(n_old, 40) runs must be identical, and orbits below
    the old cap must have the same number of runs"""
    o1, h1, r1, _ = cc.load(files("run", "paper3/p3cc_raw"))
    o2, h2, r2, ov = cc.load(files("run"))
    n1 = np.bincount(o1, minlength=200000); n2 = np.bincount(o2, minlength=200000)
    at_cap = n1 >= 40
    res = dict(orbits_at_old_cap=int(at_cap.sum()), runs_old=int(len(o1)), runs_new=int(len(o2)), reached_cap80=int(ov),
               count_mismatch_below_cap=int((n1[~at_cap] != n2[~at_cap]).sum()),
               extra_runs_in_capped_orbits=[int(n2[i] - n1[i]) for i in np.nonzero(at_cap)[0]])
    # keep the first n1 runs of each orbit in the new records (records are in orbit order, runs in time order)
    st2 = np.concatenate([[0], np.cumsum(n2)[:-1]]); rank = np.arange(len(o2)) - st2[o2]
    sel = rank < n1[o2]
    res["identical_common_runs"] = bool(np.array_equal(o1, o2[sel]) and np.array_equal(h1, h2[sel]) and np.array_equal(r1, r2[sel]))
    res["passed"] = bool(res["identical_common_runs"] and res["count_mismatch_below_cap"] == 0)
    json.dump(res, open("paper3/p3cc80_identity.json", "w"), indent=1); print(res)
    return res["passed"]


def run():
    T, fam_all, cf, cand, badf = cc.sample()
    idn = json.load(open("paper3/p3cc80_identity.json"))
    assert idn["passed"], "identity check did not pass: stop (addendum 1, condition 3)"
    o, h, r, ov = cc.load(files("run"))
    D = cc.Data(o, h, r, fam_all[cf])
    res = {"reached_cap80": ov, "identity_check": idn}
    res.update(cc.summarize(D, "paper3/p3cc80_boot_run.npy"))
    v = res["validity"]
    res["valid"] = bool(ov == 0 and v["p_succ_given_nomine"] >= 0.999 and v["p_succ_given_mine"] <= 0.001 and v["position_conflicts"] == 0)
    res.update(seed=cc.SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("paper3/p3cc80_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    if sys.argv[1] == "check": check(lim)
    elif sys.argv[1] == "record":
        T, fam_all, cf, cand, badf = cc.sample()
        if record(cf, T, "run", lim):
            if not identity(): print("IDENTITY CHECK FAILED: stop"); sys.exit(2)
    elif sys.argv[1] == "run": run()
