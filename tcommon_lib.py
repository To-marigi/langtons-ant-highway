"""Shared rules for the v2 T-commonality check (VERIFY_v2_spec.md)."""
import numpy as np

CONTROLS = [3, 5, 7, 9, 11, 15, 17, 19, 21, 23, 25, 27, 29]


def X(T, m):
    c = np.bincount(T % m, minlength=m).astype(float)
    e = c.sum() / m
    return float(((c - e) ** 2 / e).sum() / (m - 1)), float(c.max() / max(c.min(), 1))


def Y(T, m, a=8):
    tab = np.zeros((a, m))
    np.add.at(tab, (T % a, T % m), 1)
    exp = np.outer(tab.sum(1), tab.sum(0)) / tab.sum()
    ok = exp > 0
    return float(((tab - exp)[ok] ** 2 / exp[ok]).sum() / ((a - 1) * (m - 1)))


def judge(stat, target=13):
    """stat: dict m -> value. Rule (1) target above all controls, (2) residual above all control residuals."""
    xs = np.array(CONTROLS, float); ys = np.array([stat[m] for m in CONTROLS])
    b, a0 = np.polyfit(xs, ys, 1)
    res_c = ys - (a0 + b * xs)
    res_t = stat[target] - (a0 + b * target)
    c1 = stat[target] > ys.max(); c2 = res_t > res_c.max()
    return dict(value=stat[target], ctrl_max=float(ys.max()), resid=float(res_t), ctrl_resid_max=float(res_c.max()),
                slope=float(b), cond1=bool(c1), cond2=bool(c2),
                verdict="偏りあり（要確認）" if (c1 and c2) else "偏りなし")


def residues(T, log):
    T = np.asarray(T, np.int64)
    xs = {m: X(T, m) for m in CONTROLS + [13]}
    for m in CONTROLS + [13]:
        log(f"  X({m:2d}) = {xs[m][0]:9.2f}  max/min = {xs[m][1]:.4f}")
    j13 = judge({m: xs[m][0] for m in xs})
    log(f"  13 judgement: {j13}")
    ys = {m: Y(T, m) for m in CONTROLS + [13]}
    log("  Y(m) = 8 x m interaction chi2/dof: " + ", ".join(f"{m}:{ys[m]:.2f}" for m in CONTROLS + [13]))
    j104 = judge(ys)
    log(f"  104 judgement: {j104}")
    c104 = np.bincount(T % 104, minlength=104)
    log("  T mod 104 (all bins): " + " ".join(str(int(v)) for v in c104))
    for m in (2, 4, 8):
        c = np.bincount(T % m, minlength=m); log(f"  T mod {m} (descriptive): " + str((c / c.sum()).round(4).tolist()))
    return j13, j104


def gaps(T, log, width=0.05):
    T = np.asarray(T, np.int64)
    lt = np.log10(T)
    lo = lt.min(); nb = int(np.floor((lt.max() - lo) / width)) + 1
    idx = np.minimum(((lt - lo) / width).astype(int), nb - 1)
    c = np.bincount(idx, minlength=nb)
    thr = 0.05 / nb
    out = []
    for i in np.where(c == 0)[0]:
        nbr = [c[j] for j in list(range(i - 3, i)) + list(range(i + 1, i + 4)) if 0 <= j < nb]
        lam = float(np.mean(nbr)); p0 = float(np.exp(-lam))
        lo_T = 10 ** (lo + i * width); hi_T = 10 ** (lo + (i + 1) * width)
        v = "本当に空" if p0 < thr else "尾の疎らさと区別がつかない"
        out.append((int(lo_T), int(hi_T), lam, p0, v))
    log(f"  min T = {T.min()}, max T = {T.max()}, bins = {nb}, empty bins = {len(out)}, threshold p0 < {thr:.2e}")
    for o in out:
        log(f"   empty [{o[0]}, {o[1]}): lambda = {o[2]:.2f}, P(0) = {o[3]:.3g} -> {o[4]}")
    return out
