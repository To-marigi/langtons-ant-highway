"""Stage 2 and CPU cross-check of a finished place_gpu.py run, with ant_cpu.run_cells, the CPU program of the censuses.

usage: python place_cpu.py m k            writes undecided_m{m}_k{k}.jsonl (continued after a stop) and cpu_m{m}_k{k}.json
Stage 2: every number that stage 1 left open is run once with 50,000,000 steps on a 16,384 x 16,384 board. One
that is not certified stays UNRESOLVED; it is counted neither as reaching nor as not reaching the highway.
Cross-check: ALL sampled numbers, the slowest number of EVERY chunk and ALL numbers that stage 1 listed as slow are
recomputed. Sampled numbers that stage 1 left open are only counted.
The first rectangle is here the square of 2m - 1 cells around the ant. It contains the box, so the certificate is
valid, and the last mismatch s does not depend on it.
Places: a start can stand in the box in several places. For every cell of the box: the longest transient of the listed
slow starts that fit into the box with the ant on this cell, and how many of them attain it ([-1, 0] = none listed).
"""
import json, os, sys
import numpy as np
from numba import njit, prange, set_num_threads
from ant_cpu import run_cells
from ant_exit_fast import UCAP, replace_synced
from place_gpu import number_of, start_of

STEPS, BOARD = 50_000_000, 16_384


@njit(parallel=True)
def recompute(xs, ys, h, cap, board):
    out = np.empty((len(xs), 2), np.int64)
    for i in prange(len(xs)):
        r = run_cells(xs[i], ys[i], h, cap, board, 9)
        out[i, 0] = r[0]; out[i, 1] = r[5] - 103 if r[0] == 1 else r[1]
    return out


def cells_of(number, m, k):
    """Black cells of a start relative to the ant, y to the south; the number is computed back from them."""
    a, cells = start_of(int(number), m, k); assert len(set(cells)) == k and number_of(a, cells, m) == number
    return [(q % m - a % m, q // m - a // m) for q in cells]


def cpu(numbers, m, k, cap, board=1024):
    """Status and transient of the given numbers."""
    c = np.array([cells_of(r, m, k) for r in numbers], np.int64).reshape(len(numbers), k, 2)
    return recompute(c[:, :, 0].copy(), c[:, :, 1].copy(), m - 1, cap, board)


def places(slow, m, k):
    """slow: number -> transient."""
    best = [[-1, 0] for _ in range(m * m)]
    for r, t in slow.items():
        c = cells_of(r, m, k) + [(0, 0)]; xs, ys = [x for x, _ in c], [y for _, y in c]
        for y in range(-min(ys), m - max(ys)):
            for x in range(-min(xs), m - max(xs)):
                b = best[y * m + x]
                if t >= b[0]:
                    b[:] = [t, b[1] + 1 if t == b[0] else 1]
    return best


def check(m, k):
    name = f"m{m}_k{k}"; g = json.load(open(f"gpu_{name}.json")); path = f"undecided_{name}.jsonl"; late = {}
    if max(g["n_undecided"], g["n_slow"]) > UCAP:
        sys.exit("more undecided or slow starts than the list holds: stage 2 is not run")
    assert len(set(g["undecided"])) == g["n_undecided"] == g["edge"] + g["cap"] and len(set(g["slow"])) == g["n_slow"]
    if os.path.exists(path):
        for line in open(path):
            try:
                r = json.loads(line); late[r["number"]] = r["transient"]
            except ValueError:
                pass  # empty line, or a line cut off by a stop
    with open(path, "a") as f:
        f.write("\n" if late else "")
        for r in g["undecided"]:
            if r not in late:
                status, t = cpu([r], m, k, STEPS, BOARD)[0].tolist(); late[r] = t if status == 1 else None
                f.write(json.dumps({"number": r, "transient": late[r]}) + "\n"); f.flush(); os.fsync(f.fileno())
    s = np.load(f"sample_{name}.npy").astype(np.int64); c = cpu(np.arange(len(s)) * g["sample_every"], m, k, g["cap_steps"])
    x = np.load(f"chunkmax_{name}.npy"); x = x[x[:, 1] >= 0]; y = cpu(x[:, 1], m, k, g["cap_steps"]); fast = s[:, 0] == 1
    z = cpu(g["slow"], m, k, g["cap_steps"]); slow = dict(zip(g["slow"], z[:, 1].tolist()))
    bins = [t.bit_length() - 1 for t in z[:, 1].tolist()]
    centre = {int(b): n for b, n in g["centre_hist"].items()}; done = {r: t for r, t in late.items() if t is not None}
    for r, t in done.items():
        if all(max(abs(u), abs(v)) <= (m - 1) // 2 for u, v in cells_of(r, m, k)):
            centre[t.bit_length() - 1] = centre.get(t.bit_length() - 1, 0) + 1
    slow |= {r: t for r, t in done.items() if t >= g["slow_from"]}
    top = max([(g["max_transient"], g["argmax_rank"])] + [(t, r) for r, t in done.items()])
    return {"m": m, "k": k, "stage2_input": len(late), "unresolved": [r for r, t in late.items() if t is None],
            "sample": len(s), "sample_not_computed": int((s[:, 0] < 1).sum()), "sample_compared": int(fast.sum()),
            "sample_mismatches": int((fast & (s != c).any(1)).sum()), "chunk_maxima": len(x),
            "chunk_maxima_mismatches": int(((y[:, 0] != 1) | (y[:, 1] != x[:, 0])).sum()),
            "slow_compared": len(z), "slow_mismatches": int(((z[:, 0] != 1) | (z[:, 1] < g["slow_from"])).sum()),
            "slow_hist": {str(b): bins.count(b) for b in sorted(set(bins))},
            "centre_hist": {str(b): centre[b] for b in sorted(centre)}, "max_transient": top[0], "argmax_rank": top[1],
            "slowest": sorted(([t, r] for r, t in slow.items()), reverse=True), "places": places(slow, m, k)}


if __name__ == "__main__":
    set_num_threads(max(1, (os.cpu_count() or 2) - 2)); m, k = int(sys.argv[1]), int(sys.argv[2]); r = check(m, k)
    replace_synced(f"cpu_m{m}_k{k}.json", lambda f: f.write(json.dumps(r).encode()))
    print(json.dumps({q: v for q, v in r.items() if q not in ("slowest", "places")}), flush=True)
