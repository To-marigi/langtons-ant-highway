"""CPU cross-check of a finished ant_exit.py run (PREREG_box6_exit0.md, section 6, conditions 3 and 4).

usage: python validate_exit.py n col
Condition 3: the sample holds every colouring whose number is a multiple of the sample interval
(1,000,003 in the main run: 68,720 starts). In the order of the numbers, every third one, beginning
with number 0, is recomputed on the CPU: ceil(68,720 / 3) = 22,907 starts. Status and transient must agree.
Sampled starts that stage 1 left at the edge or the cap are only counted, as section 6 says.
Condition 4: the slowest start of every chunk (1,024 in the main run) is recomputed on the CPU.
Writes validate_n{n}_c{col}.json. The CPU program is ant_exit_cpu.run_exit.
"""
import json, os, sys
import numpy as np
from numba import njit, prange, set_num_threads
from ant_exit_cpu import run_exit

CAP = 2_000_000


@njit(parallel=True)
def recompute(cfgs, n, col):
    out = np.empty((cfgs.size, 2), np.int64)
    for i in prange(cfgs.size):
        r = run_exit(cfgs[i], n, col, CAP, 1024)
        if r[0] == 2:
            r = run_exit(cfgs[i], n, col, CAP, 8192)
        out[i, 0] = r[0]; out[i, 1] = r[5] - 103 if r[0] == 1 else r[1]
    return out


if __name__ == "__main__":
    set_num_threads(max(1, (os.cpu_count() or 2) - 2))
    n, col = int(sys.argv[1]), int(sys.argv[2])
    one = json.load(open(f"exit_n{n}_c{col}.json"))
    smp = np.load(f"sample_n{n}_c{col}.npy").astype(np.int64); every = one["sample_every"]
    assert len(smp) == (one["total"] - 1) // every + 1, "sample has the wrong length"
    rows = np.arange(0, len(smp), 3); g = smp[rows]
    assert (g[:, 0] > 0).all(), "a sampled start was not computed"
    c = recompute(rows * every, n, col)
    certified = g[:, 0] == 1
    differ = certified & (g != c).any(1)
    cm = np.load(f"chunkmax_n{n}_c{col}.npy"); have = cm[:, 1] >= 0
    bounds = np.array([one["total"] * i // one["nchunks"] for i in range(one["nchunks"] + 1)])
    inside = (cm[:, 1] >= bounds[:-1]) & (cm[:, 1] < bounds[1:])
    m = recompute(cm[have, 1], n, col)
    wrong = int(((m[:, 0] != 1) | (m[:, 1] != cm[have, 0])).sum() + (have & ~inside).sum())
    best = max(map(tuple, cm.tolist()))
    out = {"n": n, "col": col, "sample_every": every, "sample_size": len(smp), "sample_checked": len(rows),
           "sample_compared": int(certified.sum()), "sample_edge": int((g[:, 0] == 2).sum()), "sample_cap": int((g[:, 0] == 3).sum()),
           "sample_mismatches": int(differ.sum()), "sample_mismatch_cfgs": (rows[differ] * every)[:20].tolist(),
           "chunks": len(cm), "chunk_maxima_checked": int(have.sum()), "chunk_maxima_mismatches": wrong,
           "maximum_is_largest_chunk_maximum": best == (one["max_transient"], one["argmax_cfg"])}
    with open(f"validate_n{n}_c{col}.json.tmp", "w") as f:
        json.dump(out, f); f.flush(); os.fsync(f.fileno())
    os.replace(f"validate_n{n}_c{col}.json.tmp", f"validate_n{n}_c{col}.json")
    print(json.dumps(out), flush=True)
