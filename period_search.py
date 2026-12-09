"""Independent re-run of the small-period exclusion (Jillhewar, Theorem 10.1), written from the
statements of Theorem 3.1 and Appendix C only (no code from the paper's repository).

A periodic highway of period N is a turn word w in {R,L}^N, read from heading N=(0,1), that
resets the heading (g = #R-#L = 0 mod 4) and has nonzero drift d = p_N - p_0.

Search rules (each is a consequence of elementary facts or of Theorem 3.1 itself):
  * cyclic normalisation: some rotation has every prefix balance >= 0 (cycle lemma; valid for
    g >= 0), and rotating the phase / the lattice preserves finite-support realisability;
  * g < 0 is impossible (black count would go negative); g = 0 is NOT excluded here
    (the paper uses Theorem 6.1 for that), we search it too and report it separately;
  * same-cell alternation inside one period: two consecutive visits of a cell within the
    first period are consecutive in its chronological sequence, so their turns differ
    (implied by Theorem 3.1(i));
  * leaf: heading reset, d != 0, then the exact criterion of Theorem 3.1.

Criterion: for each translation class I (cells p_i with p_i - p_j in Z d), write p_i = b_I + a_i d.
The visits to cell b_I + n d are phases with a_i <= n, ordered by (n - a_i, i), i.e. by
decreasing a_i then increasing i. So every S_{I,n} is a suffix of the list L_I sorted by
(-a_i, i), and S_{I,max} = L_I. Theorem 3.1 holds iff each L_I alternates strictly and starts with R.
Class index: with g = gcd(dx,dy), d = g(a',b'), r a' + s b' = 1, the pair
(b'x - a'y, (r x + s y) mod g) is a complete coset invariant and a_i = floor((r x + s y)/g).
"""
import sys, time, json
import numpy as np
from numba import njit, prange

DX = np.array([0, 1, 0, -1], np.int64)   # N E S W
DY = np.array([1, 0, -1, 0], np.int64)


@njit(cache=True)
def egcd(a, b):
    # returns (g, r, s) with r*a + s*b = g >= 0
    r0, r1, s0, s1 = 1, 0, 0, 1
    while b != 0:
        qq = a // b
        a, b = b, a - qq * b
        r0, r1 = r1, r0 - qq * r1
        s0, s1 = s1, s0 - qq * s1
    if a < 0:
        a, r0, s0 = -a, -r0, -s0
    return a, r0, s0


@njit(cache=True)
def criterion(w, xs, ys, n, dx, dy, keys):
    """w[i] = +1 (R) / -1 (L); xs, ys = p_0..p_{n-1}; d = (dx,dy) != 0. True iff realisable."""
    g, _, _ = egcd(abs(dx), abs(dy))
    ap = dx // g
    bp = dy // g
    one, r, s = egcd(ap, bp)
    # one == 1 since gcd(a',b') = 1
    for i in range(n):
        k1 = bp * xs[i] - ap * ys[i]
        t = r * xs[i] + s * ys[i]
        m = t % g
        a = (t - m) // g
        cls = (k1 + 100000) * g + m
        keys[i] = (cls << 28) | ((65536 - a) << 8) | i
    # insertion sort
    for i in range(1, n):
        v = keys[i]
        j = i - 1
        while j >= 0 and keys[j] > v:
            keys[j + 1] = keys[j]
            j -= 1
        keys[j + 1] = v
    prev_cls = -1
    prev_w = 0
    for j in range(n):
        cls = keys[j] >> 28
        i = keys[j] & 255
        if cls != prev_cls:
            if w[i] != 1:
                return False
            prev_cls = cls
        else:
            if w[i] == prev_w:
                return False
        prev_w = w[i]
    return True


@njit(cache=True)
def path(w, n, q0):
    xs = np.zeros(n + 1, np.int64); ys = np.zeros(n + 1, np.int64)
    q = q0
    for i in range(n):
        q = (q + w[i]) & 3
        xs[i + 1] = xs[i] + DX[q]; ys[i + 1] = ys[i] + DY[q]
    return xs, ys, q


@njit(cache=True)
def search_from(prefix, k, n, gmin, cnt, hits, nh):
    """DFS of the subtree below a valid prefix of length k. cnt: [nodes, leaves, leaves_g0,
    accepted]. Records accepted words into hits."""
    S = 2 * n + 5
    off = n + 2
    grid = np.zeros((S, S), np.int8)          # last turn seen at the cell in this period
    w = np.zeros(n, np.int64)
    xs = np.zeros(n + 1, np.int64); ys = np.zeros(n + 1, np.int64)
    qs = np.zeros(n + 1, np.int64); H = np.zeros(n + 1, np.int64)
    saved = np.zeros(n, np.int8)
    choice = np.zeros(n + 1, np.int64)
    keys = np.zeros(n, np.int64)
    # replay prefix
    for r in range(k):
        t = prefix[r]
        saved[r] = grid[off + ys[r], off + xs[r]]
        grid[off + ys[r], off + xs[r]] = t
        w[r] = t
        qs[r + 1] = (qs[r] + t) & 3
        xs[r + 1] = xs[r] + DX[qs[r + 1]]; ys[r + 1] = ys[r] + DY[qs[r + 1]]
        H[r + 1] = H[r] + t
    r = k
    choice[r] = 0
    while True:
        if r == n:
            g = H[n]
            leaf_at_k = (r == k)
            if (g & 3) == 0 and g >= gmin and (xs[n] != 0 or ys[n] != 0):
                cnt[1] += 1
                if g == 0:
                    cnt[2] += 1
                if criterion(w, xs, ys, n, xs[n], ys[n], keys):
                    if nh[0] < hits.shape[0]:
                        for i in range(n):
                            hits[nh[0], i] = w[i]
                    nh[0] += 1
                    cnt[3] += 1
            if leaf_at_k:
                break
            r -= 1
            grid[off + ys[r], off + xs[r]] = saved[r]
            continue
        c = choice[r]
        if c >= 2:
            if r == k:
                break
            r -= 1
            grid[off + ys[r], off + xs[r]] = saved[r]
            continue
        choice[r] = c + 1
        t = 1 if c == 0 else -1
        h = H[r] + t
        if h < 0 or h + (n - r - 1) < gmin:
            continue
        last = grid[off + ys[r], off + xs[r]]
        if last == t:
            continue
        saved[r] = last
        grid[off + ys[r], off + xs[r]] = t
        w[r] = t
        H[r + 1] = h
        qs[r + 1] = (qs[r] + t) & 3
        xs[r + 1] = xs[r] + DX[qs[r + 1]]; ys[r + 1] = ys[r] + DY[qs[r + 1]]
        cnt[0] += 1
        r += 1
        choice[r] = 0


@njit(cache=True)
def prefixes(k, n, gmin, out, cnt):
    """Enumerate all valid prefixes of length k (same pruning). Returns number written."""
    S = 2 * n + 5
    off = n + 2
    grid = np.zeros((S, S), np.int8)
    w = np.zeros(n, np.int64)
    xs = np.zeros(n + 1, np.int64); ys = np.zeros(n + 1, np.int64)
    qs = np.zeros(n + 1, np.int64); H = np.zeros(n + 1, np.int64)
    saved = np.zeros(n, np.int8)
    choice = np.zeros(n + 1, np.int64)
    m = 0
    r = 0
    while True:
        if r == k:
            for i in range(k):
                out[m, i] = w[i]
            m += 1
            r -= 1
            grid[off + ys[r], off + xs[r]] = saved[r]
            continue
        c = choice[r]
        if c >= 2:
            if r == 0:
                break
            r -= 1
            grid[off + ys[r], off + xs[r]] = saved[r]
            continue
        choice[r] = c + 1
        t = 1 if c == 0 else -1
        h = H[r] + t
        if h < 0 or h + (n - r - 1) < gmin:
            continue
        last = grid[off + ys[r], off + xs[r]]
        if last == t:
            continue
        saved[r] = last
        grid[off + ys[r], off + xs[r]] = t
        w[r] = t
        H[r + 1] = h
        qs[r + 1] = (qs[r] + t) & 3
        xs[r + 1] = xs[r] + DX[qs[r + 1]]; ys[r + 1] = ys[r] + DY[qs[r + 1]]
        cnt[0] += 1
        r += 1
        choice[r] = 0
    return m


@njit(parallel=True, cache=True)
def run_all(pre, k, n, gmin, per):
    P = pre.shape[0]
    hits = np.zeros((P, 4, n), np.int64)
    nh = np.zeros((P, 1), np.int64)
    for j in prange(P):
        search_from(pre[j], k, n, gmin, per[j], hits[j], nh[j])
    return hits, nh


def run_period(n, gmin=0, k=None):
    if k is None:
        k = max(1, min(n - 1, 18))
    t0 = time.time()
    cnt0 = np.zeros(4, np.int64)
    out = np.zeros((1 << 19, k), np.int64)
    m = prefixes(k, n, gmin, out, cnt0)
    assert m < out.shape[0]
    pre = out[:m].copy()
    rng = np.random.default_rng(n)
    pre = pre[rng.permutation(m)]
    per = np.zeros((m, 4), np.int64)
    hits, nh = run_all(pre, k, n, gmin, per)
    tot = per.sum(0)
    res = dict(period=n, gmin=gmin, prefix_len=k, prefixes=int(m),
               nodes=int(cnt0[0] + tot[0]), leaves=int(tot[1]), leaves_g0=int(tot[2]),
               leaves_gpos=int(tot[1] - tot[2]), accepted=int(tot[3]),
               seconds=round(time.time() - t0, 1))
    acc = [hits[j, i, :n].tolist() for j in range(m) for i in range(min(int(nh[j, 0]), 4))]
    res['accepted_words'] = ["".join('R' if v == 1 else 'L' for v in a) for a in acc[:10]]
    return res


if __name__ == "__main__" and sys.argv[1] != "ckpt":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    gmin = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    for n in range(lo, hi + 1, 2):
        res = run_period(n, gmin)
        print(json.dumps(res), flush=True)
        with open("period_results.jsonl", "a") as f:
            f.write(json.dumps(res) + "\n")


def run_period_ckpt(n, gmin=0, k=22, nchunks=32, ckpt=None, log=print):
    """Same search as run_period, but the (deterministically shuffled) prefix list is processed in
    chunks; after each chunk the running totals are written atomically to `ckpt` (JSON), and a
    restart resumes after the last completed chunk."""
    import os
    t0 = time.time()
    cnt0 = np.zeros(4, np.int64)
    out = np.zeros((1 << 19, k), np.int64)
    m = prefixes(k, n, gmin, out, cnt0)
    assert m < out.shape[0]
    pre = out[:m].copy()
    pre = pre[np.random.default_rng(n).permutation(m)]
    bounds = [m * i // nchunks for i in range(nchunks + 1)]
    st = dict(period=n, gmin=gmin, prefix_len=k, prefixes=int(m), nchunks=nchunks, chunks_done=0,
              tot=[0, 0, 0, 0], accepted_words=[], elapsed=0.0)
    if ckpt and os.path.exists(ckpt):
        old = json.load(open(ckpt))
        assert all(old[f] == st[f] for f in ("period", "gmin", "prefix_len", "prefixes", "nchunks"))
        st = old
        log(f"  resumed period {n}: {st['chunks_done']}/{nchunks} chunks done")
    el0 = st["elapsed"]
    for ci in range(st["chunks_done"], nchunks):
        sub = pre[bounds[ci]:bounds[ci + 1]]
        per = np.zeros((sub.shape[0], 4), np.int64)
        hits, nh = run_all(sub, k, n, gmin, per)
        t = per.sum(0)
        st["tot"] = [int(a + b) for a, b in zip(st["tot"], t)]
        for j in range(sub.shape[0]):
            for i in range(min(int(nh[j, 0]), 4)):
                st["accepted_words"].append("".join('R' if v == 1 else 'L' for v in hits[j, i, :n]))
        st["chunks_done"] = ci + 1
        st["elapsed"] = el0 + time.time() - t0
        if ckpt:
            tmp = ckpt + ".tmp"
            json.dump(st, open(tmp, "w")); os.replace(tmp, ckpt)
        log(f"  period {n}: chunk {ci+1}/{nchunks}, accepted so far {st['tot'][3]}, {st['elapsed']:.0f}s")
    tot = st["tot"]
    return dict(period=n, gmin=gmin, prefix_len=k, prefixes=int(m), nodes=int(cnt0[0] + tot[0]),
                leaves=tot[1], leaves_g0=tot[2], leaves_gpos=tot[1] - tot[2], accepted=tot[3],
                seconds=round(st["elapsed"], 1), accepted_words=st["accepted_words"][:10], nchunks=nchunks)


def main_ckpt():
    import os
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    gmin = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    outf = os.environ.get("PERIOD_OUT", "period_results.jsonl")
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            r = json.loads(l)
            if r["gmin"] == gmin: done.add(r["period"])
    for n in range(lo, hi + 1, 2):
        if n in done:
            print(f"period {n} already done, skipping", flush=True); continue
        ck = f"ckpt_cpu_period_n{n}_g{gmin}.json"
        res = run_period_ckpt(n, gmin, ckpt=ck, log=lambda s: print(s, flush=True))
        print(json.dumps(res), flush=True)
        with open(outf, "a") as f:
            f.write(json.dumps(res) + chr(10))
        os.remove(ck)

if __name__ == "__main__" and sys.argv[1] == "ckpt":
    main_ckpt()
