"""Stage 1 of the all-places census: the ant and k black cells inside one m x m box, the ant on any cell of it.

usage: python place_gpu.py m k            writes gpu_m{m}_k{k}.json, sample_*.npy, chunkmax_*.npy, chunks_*.jsonl, ckpt_*.npz

Which starts. Cells of the box are p = 0..m*m-1, column p % m from the west, row p // m from the north, as in
sparse_gpu.py. The ant stands on cell a and faces north. Starts that differ only by a shift are the same start. For
every start there is exactly one place of the box in which its west column and its north row both hold the ant or a
black cell (push the box to the south-east as far as it goes). So all starts are met once each by taking
    every a, and every set of k black cells that holds a cell of column 0, unless a is in column 0,
                                                 and a cell of row 0, unless a is in row 0.
Numbers. First all starts with a = 0, then a = 1, and so on; within a, colex order as in sparse_gpu.py, with
    WAYS[s][q][i] = how many sets of i cells out of 0..q-1 hold a cell of column 0 (if s & 1) and one of row 0 (if s & 2)
in place of the binomial C(q, i) = WAYS[0][q][i]. Once such a cell is chosen, the bit of s is cleared.

The kernel is that of sparse_gpu.py (loaded from there) with these replacements: the parameters, the black cells, the
first rectangle (the box again), and what is recorded in addition: a second histogram of the starts whose black cells
are all at most (m - 1) / 2 cells from the ant in both directions (for odd m the starts of the census with the ant in
the centre), and the numbers of all starts with a transient of at least SLOW. Steps, certificate, limits and counting
are the same text. The highway lemma asks only for a rectangle that contains the black cells and the start of the ant.

Rules fixed for every run: chunk = at most 2^26 numbers; sample = every max(1, total // 50,000)-th number.
A file named STOP in the working folder ends the program between two launches; the same command continues.
"""
import bisect, functools, json, os, sys, time
import numpy as np
import cupy as cp
from ant_exit_fast import UCAP, replace_synced
from sparse_gpu import CAP, KERNEL as CENTRE, PERIODS, THREADS, partition, replaced

SLOW = 1 << 18

KERNEL = replaced(CENTRE, [
    ("const u64* binom,", "const u64* ways, const u64* first, long long* slow, const int slowFrom,"),
    ("""            u64 left = (u64)cfg; int q = m * m - 1;
            for (int i = K; i >= 1; i--, q--) {                      // binom[q * (K + 1) + i] = C(q, i)
                while (binom[q * (K + 1) + i] > left) q--;
                left -= binom[q * (K + 1) + i];
                int cx = O + q % m - m / 2, cy = O + q / m - m / 2;
                g[tile(cx, cy)] |= 1ull << ((cx & 7) | (cy & 7) << 3);
            }
""", """            int ac = 0;                                              // the ant's cell: first[ac] <= number < first[ac + 1]
            for (int i = 1024; i; i >>= 1) if (ac + i < m * m && first[ac + i] <= (u64)cfg) ac += i;
            u64 left = (u64)cfg - first[ac]; int q = m * m - 1, need = 3 & ~SIDES(ac); mid = 1;
            for (int i = K; i >= 1; i--, q--) {                      // ways[(s * m * m + q) * (K + 1) + i] = WAYS[s][q][i]
                while (ways[(need * m * m + q) * (K + 1) + i] > left) q--;
                left -= ways[(need * m * m + q) * (K + 1) + i]; need &= ~SIDES(q);
                int dx = q % m - ac % m, dy = q / m - ac / m, cx = O + dx, cy = O + dy;
                if (MAX(MAX(dx, -dx), MAX(dy, -dy)) > (m - 1) / 2) mid = 0;
                g[tile(cx, cy)] |= 1ull << ((cx & 7) | (cy & 7) << 3);
            }
"""),
    ("minx = miny = O - m / 2; maxx = maxy = O + m / 2;", "minx = O - ac % m; maxx = minx + m - 1; miny = O - ac / m; maxy = miny + m - 1;"),
    ("    u32 at = 0; u64 T = 0; ", "    int mid = S(17);\n    #define SIDES(p) (((p) % m == 0) | ((p) / m == 0) << 1)          // 1 = column 0, 2 = row 0\n    u32 at = 0; u64 T = 0; "),
    ("S(16) = r3;\n", "S(16) = r3; S(17) = mid;\n"),
    ("                atomicAdd(&agg[4 + 31 - __clz(tr)], 1ull);\n", """                atomicAdd(&agg[4 + 31 - __clz(tr)], 1ull);
                if (mid) atomicAdd(&agg[40 + 31 - __clz(tr)], 1ull);
                if (tr >= slowFrom) { u64 j = atomicAdd(&agg[38], 1ull); if ((long long)j < unresCap) slow[j] = cfg; }
""")])


def sides(p, m):
    return (p % m == 0) | (p // m == 0) << 1


@functools.lru_cache(None)
def tables(m, k):
    """WAYS[s][q][i] for q = 0..m*m, and FIRST[a] = number of starts whose ant's cell is before a, a = 0..m*m."""
    w = [[[int(i == 0 and s == 0) for i in range(k + 1)]] for s in range(4)]
    for q in range(m * m):  # sets of i cells out of 0..q: without the cell q, or with it and i - 1 others
        for s in range(4):
            w[s].append([w[s][q][i] + (w[s & ~sides(q, m)][q][i - 1] if i else 0) for i in range(k + 1)])
    first = [0]
    for a in range(m * m):
        first.append(first[a] + w[3 & ~sides(a, m)][m * m][k])
    return w, first


def start_of(number, m, k):
    """The ant's cell and the black cells, largest first, of a start."""
    w, first = tables(m, k); a = bisect.bisect_right(first, number) - 1
    left = number - first[a]; s = 3 & ~sides(a, m); q = m * m - 1; cells = []
    for i in range(k, 0, -1):
        while w[s][q][i] > left:
            q -= 1
        left -= w[s][q][i]; s &= ~sides(q, m); cells.append(q); q -= 1
    assert left == 0 == s
    return a, cells


def number_of(a, cells, m):
    """The number of a start given in its place of the box."""
    k = len(cells); w, first = tables(m, k); s = 3 & ~sides(a, m); number = first[a]
    for i, q in zip(range(k, 0, -1), sorted(cells, reverse=True)):
        number += w[s][q][i]; s &= ~sides(q, m)
    assert s == 0, "not the place of the box that is counted"
    return number


def number_of_shape(black, m):
    """The number of a start given by its black cells (x east, y north) relative to the ant."""
    west = max([0] + [-x for x, _ in black]); north = max([0] + [y for _, y in black])
    cells = [(north - y) * m + west + x for x, y in black]; assert all(0 <= west + x < m and 0 <= north - y < m for x, y in black)
    return number_of(north * m + west, cells, m)


def run(m, k, name=None, cap=CAP, ranges=None, sample_every=None, slow_from=SLOW, log=print):
    """Run all numbers (or, for tests, the given ranges). With a name, save after every chunk and continue from there."""
    w, first_of = tables(m, k); total = first_of[-1]; ranges = ranges or partition(total)
    every = sample_every or max(1, total // 50_000)
    assert 1 <= m <= 31 and 0 <= k <= m * m and total < 1 << 62 and cap < 1 << 21 and all(0 < b - a <= 1 << 32 for a, b in ranges)
    kern = cp.RawKernel(KERNEL, "ant")
    ways = cp.asarray(np.array([w[s][:m * m] for s in range(4)], np.uint64).ravel()); first_ = cp.asarray(np.array(first_of, np.uint64))
    grid = cp.zeros(THREADS * 4096, cp.uint64); cur = cp.empty(THREADS, cp.int64); st = cp.zeros(THREADS * 18, cp.int32)
    agg = cp.zeros(128, cp.uint64); unres = cp.full(UCAP, -1, cp.int64); slow = cp.full(UCAP, -1, cp.int64); counter = cp.zeros(1, cp.uint64)
    sample = cp.full(2 * ((total - 1) // every + 1), -1, cp.int32)
    chunkmax = np.full((len(ranges), 2), -1, np.int64)  # transient, number
    params = [m, k, cap, every, len(ranges), THREADS, PERIODS, slow_from]; first = 0; before = 0.0; ckpt = f"ckpt_{name}.npz"
    if name and os.path.exists(ckpt):
        with np.load(ckpt) as z:
            assert list(z["params"]) == params, "checkpoint of another run"
            agg = cp.asarray(z["agg"]); sample = cp.asarray(z["sample"]); unres[:len(z["unres"])] = cp.asarray(z["unres"]); slow[:len(z["slow"])] = cp.asarray(z["slow"])
            chunkmax[:len(z["chunkmax"])] = z["chunkmax"]; first = len(z["chunkmax"]); before = float(z["seconds"])
        log(f"continuing {name}: {first}/{len(ranges)} chunks done")
    t0 = last = time.time(); done = sum(b - a for a, b in ranges[:first])
    for i in range(first, len(ranges)):
        lo, hi = ranges[i]; done += hi - lo; counter[...] = lo; cur[...] = -1; agg[36] = 0
        while True:
            kern(((THREADS + 127) // 128,), (128,), (np.int32(m), np.int32(k), ways, first_, slow, np.int32(slow_from), np.int64(lo), np.int64(hi), np.int32(cap), np.int32(PERIODS),
                                                    np.int64(every), counter, grid, cur, st, agg, unres, np.int32(UCAP), sample, np.int32(THREADS)))
            c = int(counter.get()[0])  # waits for the kernel
            if name and os.path.exists("STOP"):
                log("stopped on request"); sys.exit(4)
            if c >= hi and int((cur >= 0).sum()) == 0:
                break
        a = agg.get(); s = before + time.time() - t0
        assert int(a[1] + a[2] + a[3]) == done, "the counts do not add up to the end of the chunk"
        if a[36]:
            chunkmax[i] = int(a[36]) >> 32, lo + (int(a[36]) & 0xffffffff)
        if name:
            replace_synced(ckpt, lambda f: np.savez(f, params=np.array(params), agg=a, unres=unres[:min(int(a[37]), UCAP)].get(), slow=slow[:min(int(a[38]), UCAP)].get(),
                                                    sample=sample.get(), chunkmax=chunkmax[:i + 1], seconds=s))
            with open(f"chunks_{name}.jsonl", "a") as f:
                f.write(json.dumps({"chunk": i, "chunks": len(ranges), "done": done, "total": total, "seconds": round(s, 1), "certified": int(a[1]),
                                    "edge": int(a[2]), "cap": int(a[3]), "max": chunkmax[i].tolist()}) + "\n"); f.flush(); os.fsync(f.fileno())
        if time.time() - last > 30:
            last = time.time(); log(f"{name} {i + 1}/{len(ranges)} chunks, {s:.0f} s")
    a = agg.get(); top = max(map(tuple, chunkmax.tolist())); open_ = int(a[37]); slow_ = int(a[38])  # ties: the highest number
    out = {"m": m, "k": k, "total": total, "chunks": len(ranges), "seconds": before + time.time() - t0, "cap_steps": cap,
           "certified": int(a[1]), "edge": int(a[2]), "cap": int(a[3]), "max_transient": top[0], "argmax_rank": top[1],
           "log2_hist": {str(b): int(a[4 + b]) for b in range(32) if a[4 + b]}, "centre_hist": {str(b): int(a[40 + b]) for b in range(21) if a[40 + b]},
           "sample_every": every, "n_undecided": open_, "undecided": sorted(unres[:min(open_, UCAP)].get().tolist()),
           "slow_from": slow_from, "n_slow": slow_, "slow": sorted(slow[:min(slow_, UCAP)].get().tolist())}
    return out, sample.get().reshape(-1, 2), chunkmax


if __name__ == "__main__":
    m, k = int(sys.argv[1]), int(sys.argv[2]); name = f"m{m}_k{k}"
    out, sample, chunkmax = run(m, k, name, cap=int(os.environ.get("TEST_CAP", CAP)), slow_from=int(os.environ.get("TEST_SLOW", SLOW)), log=lambda s: print(s, flush=True))
    replace_synced(f"sample_{name}.npy", lambda f: np.save(f, sample))
    replace_synced(f"chunkmax_{name}.npy", lambda f: np.save(f, chunkmax))
    replace_synced(f"gpu_{name}.json", lambda f: f.write(json.dumps(out).encode()))
