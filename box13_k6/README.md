# 13 × 13 box, at most 6 black cells: result files

Ant in the centre, facing north. All 30,697,042,546 starts reach the period-104 highway; none was left unresolved. Longest delay: `T` = 422,491. The run met every validity condition of its registration.

This is a computer-assisted result, not a Lean proof, and it has not been refereed. The CPU cross-check covers samples and the slowest start of every chunk, not every start.

- Registration and code: [`PREREG_box13_k6.md`](../PREREG_box13_k6.md) (in Japanese), published with the programs in commit `c3c69db` before the run. The programs are in the top folder: `run_sparse.py`, `sparse_gpu.py`, `sparse_cpu.py`, `phaseB_sparse.py`, `ant_exit_fast.py`, `ant_cpu.py`.
- To repeat it: `python -P run_sparse.py WORKDIR 13 0 6` (about half an hour on an RTX 3090).

| File | Contents |
|---|---|
| `final.json` | summary of all k, with the validity conditions and the SHA-256 values of the programs (text with LF line endings) |
| `gpu_m13_k*.json` | GPU run: counts, histogram, slowest start |
| `cpu_m13_k*.json` | CPU cross-check of all sampled starts and of the slowest start of every chunk |
| `chunks_m13_k*.jsonl` | one line per chunk |
| `sample_m13_k*.npy` | status and transient of every sampled start (every max(1, total // 50,000)-th number) |
| `chunkmax_m13_k*.npy` | transient and number of the slowest start of every chunk |
| `driver.log` | log of the main run |
| `phaseB_results.jsonl` | checks on known populations, made with the same programs just before the run |

`transient` in these files is `T` + 1: it numbers the step at which the period begins, while `T` counts the moves already made. A start's number is its colex rank; cell p has x = p mod 13 − 6 (east) and y = 6 − ⌊p / 13⌋ (north).

The run was stopped once on request, after k = 4, to move the output folder, and continued from its checkpoint. The lists of undecided starts were empty and are left out, as are two logs that contain only program messages with local paths.
