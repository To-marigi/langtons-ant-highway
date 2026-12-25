"""Stage 2 and CPU cross-check of a finished sparse_gpu.py run, with ant_cpu.run_cells, the CPU program of the census.

usage: python sparse_cpu.py m k            writes undecided_m{m}_k{k}.jsonl (continued after a stop) and cpu_m{m}_k{k}.json
Stage 2: every number that stage 1 left open is run once with 50,000,000 steps on a 16,384 x 16,384 board. One
that is not certified stays UNRESOLVED; it is counted neither as reaching nor as not reaching the highway.
Cross-check: ALL sampled numbers and the slowest number of EVERY chunk are recomputed. Sampled numbers that
stage 1 left open are only counted.
"""
import json, math, os, sys
import numpy as np
from numba import njit, prange, set_num_threads
from ant_cpu import run_cells
from ant_exit_fast import UCAP
from sparse_gpu import replace_synced, unrank

STEPS, BOARD = 50_000_000, 16_384


@njit(parallel=True)
def recompute(cells, m, cap, board):
    out = np.empty((len(cells), 2), np.int64)
    for i in prange(len(cells)):
        r = run_cells(cells[i] % m - m // 2, cells[i] // m - m // 2, m // 2, cap, board, 9)
        out[i, 0] = r[0]; out[i, 1] = r[5] - 103 if r[0] == 1 else r[1]
    return out


def cpu(numbers, m, k, cap, board=1024):
    """Status and transient of the given numbers."""
    cells = [unrank(int(r), k, m) for r in numbers]
    for r, c in zip(numbers, cells):  # the cells are k different ones and give the number back
        assert len(set(c)) == k and sorted(c, reverse=True) == c and sum(math.comb(p, k - i) for i, p in enumerate(c)) == r
    return recompute(np.array(cells, np.int64).reshape(len(cells), k), m, cap, board)


def check(m, k):
    name = f"m{m}_k{k}"; g = json.load(open(f"gpu_{name}.json")); path = f"undecided_{name}.jsonl"; late = {}
    if g["n_undecided"] > UCAP:
        sys.exit("more undecided starts than the list holds: stage 2 is not run")
    assert len(set(g["undecided"])) == g["n_undecided"] == g["edge"] + g["cap"]
    if os.path.exists(path):
        for line in open(path):
            try:
                r = json.loads(line); late[r["rank"]] = r["transient"]
            except ValueError:
                pass  # empty line, or a line cut off by a stop
    with open(path, "a") as f:
        f.write("\n" if late else "")
        for r in g["undecided"]:
            if r not in late:
                status, t = cpu([r], m, k, STEPS, BOARD)[0].tolist(); late[r] = t if status == 1 else None
                f.write(json.dumps({"rank": r, "transient": late[r]}) + "\n"); f.flush(); os.fsync(f.fileno())
    s = np.load(f"sample_{name}.npy").astype(np.int64); c = cpu(np.arange(len(s)) * g["sample_every"], m, k, g["cap_steps"])
    x = np.load(f"chunkmax_{name}.npy"); x = x[x[:, 1] >= 0]; y = cpu(x[:, 1], m, k, g["cap_steps"]); fast = s[:, 0] == 1
    top = max([(g["max_transient"], g["argmax_rank"])] + [(t, r) for r, t in late.items() if t is not None])
    return {"m": m, "k": k, "stage2_input": len(late), "unresolved": [r for r, t in late.items() if t is None],
            "sample": len(s), "sample_not_computed": int((s[:, 0] < 1).sum()), "sample_compared": int(fast.sum()),
            "sample_mismatches": int((fast & (s != c).any(1)).sum()), "chunk_maxima": len(x),
            "chunk_maxima_mismatches": int(((y[:, 0] != 1) | (y[:, 1] != x[:, 0])).sum()), "max_transient": top[0], "argmax_rank": top[1]}


if __name__ == "__main__":
    set_num_threads(max(1, (os.cpu_count() or 2) - 2)); m, k = int(sys.argv[1]), int(sys.argv[2]); r = check(m, k)
    replace_synced(f"cpu_m{m}_k{k}.json", lambda f: f.write(json.dumps(r).encode())); print(json.dumps(r), flush=True)
