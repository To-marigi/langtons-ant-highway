# 13 × 13 square, at most 6 black cells, ant on any cell: result files

If the ant and all black cells fit in one 13 × 13 square and at most 6 cells are black, the ant reaches the period-104 highway, whatever its place and heading. These are 965,044,147,810 starts when starts that differ only by a shift or a rotation are counted once, and 20,751,200,761,096 when place and heading are told apart. None was left unresolved. The slowest start has `T` = 500,300. The run met every validity condition of its registration.

This is a computer-assisted result, not a Lean proof, and it has not been refereed. The cross-checks cover samples, the slowest start of every chunk, all starts with `T` ≥ 262,143, and the starts with the ant in the centre (compared with [`box13_k6/`](../box13_k6)); they are not an independent recomputation of every start. Starts that do not fit in a 13 × 13 square, and starts with 7 or more black cells, are not covered.

| Black cells | Starts | Longest `T` |
|---:|---:|---:|
| 0 | 1 | 9,977 |
| 1 | 625 | 106,258 |
| 2 | 109,668 | 156,537 |
| 3 | 10,095,332 | 237,885 |
| 4 | 609,655,358 | 348,634 |
| 5 | 27,006,681,702 | 398,971 |
| 6 | 937,417,605,124 | 500,300 |

## What others covered before

- At most 3 black cells at any distance: Qunxing ([`Mutsu-Saki-841/Langton-Highway`](https://github.com/Mutsu-Saki-841/Langton-Highway)) and Oliver Boersma ([`three-far`](https://github.com/oliverboersma/langtons-ant-4x4/tree/main/three-far)).
- At most 4 within 10 cells of the ant: Oliver Boersma ([`near`](https://github.com/oliverboersma/langtons-ant-4x4/tree/main/near)), also proved in Lean.
- At most 4 within 20 cells and at most 5 within 10 cells: Bartosz Naskręcki ([`busy-count`](https://github.com/nasqret/langton/tree/main/tools/busy-count)).
- At most 4 at any distance: Bartosz Naskręcki ([`few-squares`](https://github.com/nasqret/langton/tree/main/few-squares), a computer proof, which its author describes as not yet reviewed by a person).

**Correction to the registration.** The last two items appeared after the registration was published, so its section 2 describes the new part too widely. As of 2026-12-27 14:42 UTC, what we find covered only here is: 5 black cells with one at least 11 rows or columns from the ant, and 6 black cells with one at least 7 rows or columns from the ant. The registration itself is unchanged.

## Longest delay for each place of the ant

The ant faces north. Columns are counted from the west, rows from the north. In each place exactly one start reaches the maximum.

| row \ column | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 434,170 | 407,704 | 408,817 | 407,704 | 407,704 | 407,704 | 407,704 | 383,402 | 500,300 | 500,300 | 500,300 | 397,495 | 397,495 |
| 1 | 434,170 | 407,704 | 407,704 | 407,704 | 407,704 | 407,704 | 407,704 | 393,230 | 500,300 | 500,300 | 500,300 | 374,656 | 451,955 |
| 2 | 407,704 | 407,704 | 407,704 | 407,704 | 407,704 | 407,704 | 407,704 | 422,489 | 500,300 | 500,300 | 500,300 | 447,380 | 451,955 |
| 3 | 386,176 | 386,176 | 386,176 | 392,211 | 386,889 | 362,012 | 422,491 | 422,491 | 422,489 | 370,086 | 409,949 | 447,380 | 447,380 |
| 4 | 416,022 | 416,022 | 416,022 | 392,211 | 386,889 | 375,820 | 422,491 | 422,491 | 422,489 | 370,086 | 409,949 | 447,380 | 447,380 |
| 5 | 416,022 | 416,022 | 416,022 | 401,699 | 386,889 | 375,000 | 422,491 | 422,491 | 422,489 | 392,129 | 438,602 | 447,380 | 447,380 |
| 6 | 391,981 | 386,176 | 401,699 | 401,699 | 392,720 | 460,979 | 422,491 | 422,491 | 422,489 | 363,201 | 438,602 | 447,380 | 447,380 |
| 7 | 418,385 | 386,176 | 401,699 | 401,699 | 386,889 | 460,979 | 422,491 | 422,708 | 422,489 | 359,915 | 438,602 | 438,602 | 466,702 |
| 8 | 432,800 | 432,800 | 432,800 | 432,800 | 445,956 | 460,979 | 422,491 | 422,491 | 422,489 | 387,594 | 387,594 | 462,515 | 466,702 |
| 9 | 398,971 | 381,466 | 381,466 | 381,466 | 386,889 | 395,353 | 422,491 | 422,491 | 422,489 | 387,594 | 387,594 | 462,515 | 462,515 |
| 10 | 402,829 | 372,265 | 499,982 | 372,265 | 364,335 | 369,521 | 422,491 | 422,491 | 384,220 | 394,559 | 394,559 | 462,515 | 462,515 |
| 11 | 398,971 | 390,125 | 499,982 | 388,496 | 393,719 | 400,223 | 400,223 | 400,223 | 400,223 | 400,223 | 398,970 | 462,515 | 462,515 |
| 12 | 379,466 | 390,125 | 499,982 | 388,496 | 393,719 | 386,250 | 369,521 | 364,331 | 396,799 | 434,862 | 434,862 | 462,515 | 462,515 |

The slowest start, with the ant at the origin, x to the east and y to the north:

```json
{"ant": [0, 0], "heading": 0,
 "black": [[-8, -5], [-7, -1], [-4, -10], [-4, -9], [-2, -2], [2, 0]],
 "T": 500300, "shift": [2, 2]}
```

It has 6 black cells within 10 rows and columns of the ant, so it also gives a lower bound of 500,300 for the entry (6, 10) of the [busy ant table](https://nasqret.github.io/langton/#busy).

## Files

Registration: [`PREREG_box13_k6_places.md`](../PREREG_box13_k6_places.md) (in Japanese), published with the programs in commit `0c0660f` before the run. The programs are in the top folder: `run_place.py`, `place_gpu.py`, `place_cpu.py`, `phaseB_place.py`, `sparse_gpu.py`, `ant_exit_fast.py`, `ant_cpu.py`. To repeat the run: `python -P run_place.py WORKDIR 13 0 6` (about eighteen hours on an RTX 3090). It ran without interruption.

| File | Contents |
|---|---|
| `final.json` | summary, with the validity conditions, the 169 places and the SHA-256 values of the programs (text with LF line endings) |
| `places.csv` | the table above |
| `slow_starts.jsonl` | all 10,728 starts with `T` ≥ 262,143: number, `T`, ant and black cells as [column, row] in the square, black cells relative to the ant (x east, y north), shift of the highway |
| `gpu_m13_k*.json` | GPU run: counts, histograms, slowest start, numbers of the slow starts |
| `cpu_m13_k*.json` | CPU cross-check of all sampled starts, of the slowest start of every chunk and of all slow starts |
| `chunks_m13_k*.jsonl` | one line per chunk |
| `sample_m13_k*.npy` | status and transient of every sampled start (every max(1, total // 50,000)-th number) |
| `chunkmax_m13_k*.npy` | transient and number of the slowest start of every chunk |
| `driver.log`, `stage1.log`, `cpu.log` | logs of the main run |
| `phaseB_results.jsonl` | checks on known populations, made with the same programs just before the run |
| `verify_places.py` | an extra check, not in the registration: recomputes the conditions from the files of the run, all slow starts with a plain simulator that does not use the certificate (no difference), and the table |

`transient` in these files is `T` + 1: it numbers the step at which the period begins, while `T` counts the moves already made. The numbering of the starts is described in section 4.1 of the registration.

The lists of undecided starts were empty and are left out.
