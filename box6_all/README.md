# 6 × 6 square, all starts: result files

If the ant and all black cells fit in one 6 × 6 square, the ant reaches the period-104 highway, whatever its place and heading. With the square fixed, these are 9,895,604,649,984 combinations of place, heading and colouring. The slowest start is on the highway after exactly `T` = 500,148 moves. None was left unresolved, and the run met every validity condition of its registration.

This is a computer-assisted result, not a Lean proof, and it has not been refereed. The CPU cross-check covers samples (137,442 exit states) and the slowest state of each of the 6,144 chunks, not every state. Larger squares, and starts with black cells outside the square, are not covered.

**Method.** The run covers the moment when the ant first leaves the square: six exit columns with 2^36 colourings each, 412,316,860,416 states. Every start inside the square leads to one of them. This reduction is Oliver Boersma's, who used it for the 5 × 5 square ([`oliverboersma/langtons-ant-4x4`](https://github.com/oliverboersma/langtons-ant-4x4)). Two places of the ant had been run in full before: (2, 2) by whosedreams (pull request 613 of `elder-plinius/V3R1T4S`) and (3, 2) by Mira's Ant ([`prestonericson7-lang/miras-ant`](https://github.com/prestonericson7-lang/miras-ant)). Their longest delays, 375,545 and 385,888, are the same here.

## Longest delay for each place of the ant

The ant faces north; (0, 0) is the lower left cell, x to the right, y up. In each place exactly one colouring reaches the maximum; `table_n6.json` lists them.

| y \ x | 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 445,958 | 375,542 | 398,562 | 381,907 | 445,963 | 432,431 |
| 4 | 389,419 | 445,960 | 375,544 | 385,887 | 375,547 | 398,565 |
| 3 | 411,599 | 377,445 | 385,883 | 368,704 | 385,889 | 500,147 |
| 2 | 377,447 | 398,563 | 375,545 | 385,888 | 381,908 | 445,962 |
| 1 | 445,965 | 381,909 | 445,961 | 377,446 | 445,964 | 381,910 |
| 0 | 398,138 | 395,473 | 500,148 | 411,600 | 432,432 | 445,966 |

The slowest start, with the ant at (2, 0) moved to the origin:

```json
{"ant": [0, 0], "heading": 0,
 "black": [[-2, 0], [-2, 2], [-1, 1], [0, 2], [0, 5], [1, 4], [2, 3], [2, 4], [2, 5], [3, 0], [3, 1], [3, 3], [3, 4], [3, 5]],
 "T": 500148, "shift": [-2, 2]}
```

## Files

Registration: [`PREREG_box6_all.md`](../PREREG_box6_all.md) (in Japanese), published with the new programs in commit `a6e79f7` before the run. The programs are in the top folder. To repeat the run: `python -P run_box6_all.py WORKDIR` (about six hours on an RTX 3090). It compares column 0 with its first run and expects that run in a folder `box6_main` beside the programs: the files of [`evidence/column0`](https://github.com/To-marigi/langton-exit-checker/tree/main/evidence/column0) in `langton-exit-checker`, and an empty file `stage2_n6_c0.jsonl` (the first run left no state open).

| File | Contents |
|---|---|
| `final.json` | summary, with the validity conditions and the SHA-256 values of the programs (text with LF line endings) |
| `table_n6.json`, `table.log` | longest delay for each of the 36 places, the colouring that reaches it, number of starts with `T` ≥ 2^18, checks |
| `exit_n6_c*.json` | GPU run of each exit column with a limit of 230,000 steps: counts, histogram, states left open |
| `stage2_n6_c*.json`, `.jsonl` | CPU run of every state left open, with a limit of 50,000,000 steps |
| `validate_n6_c*.json` | CPU cross-check of every third sampled state and of the slowest state of every chunk |
| `chunks_n6_c*.jsonl` | one line per chunk |
| `sample_n6_c*.npy` | status and transient of every state whose number is a multiple of 1,000,003 |
| `chunkmax_n6_c*.npy` | transient and number of the slowest state of every chunk |
| `driver.log`, `stage1.log`, `stage2.log`, `validate.log` | logs of the main run |
| `phaseB_results.jsonl` | checks on known populations, made with the same programs before the run |

`T` counts the moves made before the period begins. In the table it is counted from the start inside the square. `transient` in the other files is counted from the exit and is one more than `T` counted from there. Bit i of a colouring's number is the cell (i mod 6, ⌊i / 6⌋).

The run was cut once, by a shutdown of the computer during column 3, and continued from its checkpoint.
