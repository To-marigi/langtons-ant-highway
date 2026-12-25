# 9 × 9 box, exactly 9 black cells: result files

Ant in the centre, facing north. All 260,887,834,350 starts reach the period-104 highway; none was left unresolved. Longest delay: `T` = 455,518. The run met every validity condition of its registration.

Together with the results for at most 7 and exactly 8 black cells, all 296,881,218,694 starts with at most 9 black cells in the 9 × 9 box reach the highway.

This is a computer-assisted result, not a Lean proof, and it has not been refereed. The CPU cross-check covers samples and the slowest start of every chunk, not every start. Black cells outside the box and other ant positions are not covered.

Qunxing ([`Mutsu-Saki-841/Langton-Highway`](https://github.com/Mutsu-Saki-841/Langton-Highway), at most 3 black cells at any distance) and Oliver Boersma ([`oliverboersma/langtons-ant-4x4`](https://github.com/oliverboersma/langtons-ant-4x4/tree/main/near), at most 4 within 10 cells of the ant) covered the starts with few black cells before, over wider ranges.

- Registration: [`PREREG_box9_k9.md`](../PREREG_box9_k9.md) (in Japanese), published in commit `4025ae4` before the run. The programs are in the top folder, unchanged since commit `c3c69db`: `run_sparse.py`, `sparse_gpu.py`, `sparse_cpu.py`, `phaseB_sparse.py`, `ant_exit_fast.py`, `ant_cpu.py`.
- To repeat it: `python -P run_sparse.py WORKDIR 9 9 9` (about three hours and forty minutes on an RTX 3090).

| File | Contents |
|---|---|
| `final.json` | summary, with the validity conditions and the SHA-256 values of the programs (text with LF line endings) |
| `gpu_m9_k9.json` | GPU run: counts, histogram, slowest start |
| `cpu_m9_k9.json` | CPU cross-check of all sampled starts and of the slowest start of every chunk |
| `chunks_m9_k9.jsonl` | one line per chunk |
| `sample_m9_k9.npy` | status and transient of every sampled start (every max(1, total // 50,000)-th number) |
| `chunkmax_m9_k9.npy` | transient and number of the slowest start of every chunk |
| `driver.log`, `stage1.log`, `cpu.log` | logs of the main run |
| `phaseB_results.jsonl` | checks on known populations, made with the same programs just before the run |

`transient` in these files is `T` + 1: it numbers the step at which the period begins, while `T` counts the moves already made. A start's number is its colex rank; cell p has x = p mod 9 − 4 (east) and y = 4 − ⌊p / 9⌋ (north).

The list of undecided starts was empty and is left out.
