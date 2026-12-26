# 11 × 11 box, exactly 8 black cells: result files

Ant in the centre, facing north. All 899,749,479,915 starts reach the period-104 highway; none was left unresolved. Longest delay: `T` = 497,007. The run met every validity condition of its registration.

Together with the results for at most 7 black cells ([`box11_k7/`](../box11_k7)), all 966,940,701,145 starts with at most 8 black cells in the 11 × 11 box reach the highway.

This is a computer-assisted result, not a Lean proof, and it has not been refereed. The CPU cross-check covers samples and the slowest start of every chunk, not every start. Black cells outside the box and other ant positions are not covered.

Qunxing ([`Mutsu-Saki-841/Langton-Highway`](https://github.com/Mutsu-Saki-841/Langton-Highway), at most 3 black cells at any distance) and Oliver Boersma ([`oliverboersma/langtons-ant-4x4`](https://github.com/oliverboersma/langtons-ant-4x4/tree/main/near), at most 4 within 10 cells of the ant) covered the starts with few black cells before, over wider ranges.

- Registration: [`PREREG_box11_k8.md`](../PREREG_box11_k8.md) (in Japanese), published in commit `e47a2ea` before the run. The programs are in the top folder, unchanged since commit `c3c69db`: `run_sparse.py`, `sparse_gpu.py`, `sparse_cpu.py`, `phaseB_sparse.py`, `ant_exit_fast.py`, `ant_cpu.py`.
- To repeat it: `python -P run_sparse.py WORKDIR 11 8 8` (about fourteen hours on an RTX 3090).
- The run was paused on request after 855 of 13,408 chunks and continued from there about 3.4 hours later, with the same programs. During the pause, an exploratory sample on the same GPU had already looked at 386,559,240 starts of this population (drawn at random, repeats possible); all of them reached the highway. The result here does not use that sample.

| File | Contents |
|---|---|
| `final.json` | summary, with the validity conditions and the SHA-256 values of the programs (text with LF line endings) |
| `gpu_m11_k8.json` | GPU run: counts, histogram, slowest start |
| `cpu_m11_k8.json` | CPU cross-check of all sampled starts and of the slowest start of every chunk |
| `chunks_m11_k8.jsonl` | one line per chunk |
| `sample_m11_k8.npy` | status and transient of every sampled start (every max(1, total // 50,000)-th number) |
| `chunkmax_m11_k8.npy` | transient and number of the slowest start of every chunk |
| `driver.log`, `stage1.log`, `cpu.log` | logs of the main run |
| `phaseB_results.jsonl` | checks on known populations, made with the same programs just before the run |

`transient` in these files is `T` + 1: it numbers the step at which the period begins, while `T` counts the moves already made. A start's number is its colex rank; cell p has x = p mod 11 − 5 (east) and y = 5 − ⌊p / 11⌋ (north).

The list of undecided starts was empty and is left out.
