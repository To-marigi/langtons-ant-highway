# Langton's ant: exhaustive census to six black cells, periodic-highway exclusion to period 52, and independent verification of recent finite computations

Code, results and notes accompanying the note [`docs/NOTE.md`](docs/NOTE.md).

None of this proves the highway conjecture. Each claim below is labelled with what it depends on.

## Claims

| | claim | status |
|---|---|---|
| C1 | From every colouring of the 3×3 and 5×5 boxes, and every colouring with at most 6 black cells in the 11×11 box (4,050,906,850 configurations), the ant (centre, facing north) provably enters the period-104 highway and stays on it forever. 0 unresolved. | **Unconditional**: per-configuration certificate, proved sound in [`docs/ja/LEMMA.md`](docs/ja/LEMMA.md) / NOTE §2.1 |
| C2 | No finite-support periodic highway with nonzero drift has period ≤ 52. | **Conditional on Jillhewar, Thm 3.1** (unrefereed). Independent of his Thm 6.1. |
| C3 | Ke's finite computations (word graph, Theorems B/E constants, two-loop quotient, Lemmas 1 and 2) reproduce. | Reproduction. Lemma 2 extended to all L by our own argument; Lemma 1 for n or m > 80 relies on Ke's proof. |
| — | Transient statistics of the 5×5 census | Measurement only |

The full dependency table is in NOTE §7.

## Scope and counting conventions

* The ant always starts at the centre of the box, facing north. The box is square and the ant is centred, so rotating a start covers the other three headings. No other ant position was run. (For 5 × 5, all 25 ant positions were covered by Oliver Boersma, not by this census.)
* Populations: 3 × 3 (512 colourings), 5 × 5 (33,554,432 colourings), and 11 × 11 with at most 6 black squares (4,050,906,850 starts). Every start reaches the period-104 highway; none was left unresolved (limits: 2,000,000 steps, 512 × 512 board).
* Step counts in the note and in the result files number the step at which the period begins (1-based). The community's `T` (moves already made) is one less: the slowest 11 × 11 start is 312,897 here, and `T = 312,896` in that convention.
* Cross-checks: a separate CPU program recomputed all of 3 × 3, 20,000 random 5 × 5 starts, and about 2,000 starts for each k from 2 to 6 in 11 × 11, with no mismatch. These are samples, not an independent recomputation of the full populations. This is a computer-assisted result, not a Lean proof, and the note has not been refereed.

## Layout

| path | contents |
|---|---|
| `docs/NOTE.md` | the note (English) |
| `docs/ja/` | working notes in Japanese: `RESULTS.md` (census), `LEMMA.md` (certificate lemma and proof), `PERIOD48.md` (period search), `KE_CHECK.md` (Ke verification), `FINDINGS_2.md` (transient statistics, width-10 scale estimate) |
| `*.py` | all code; run from this folder |
| `*.json`, `*.jsonl`, `*.npy` | result files written by the code |
| `logs/` | raw run logs |
| `large/` | `status_n5.npy`, `trans_n5.npy` (5×5 census, 167 MB). **Zenodo archive only**, not in the git repository. Copy them to the top folder, or regenerate with `python ant_gpu.py 5` (about 2 min). |

## Requirements

- Python 3.14, NumPy 2.4, Numba 0.65 (CPU code)
- CuPy 14 and an NVIDIA GPU (GPU code: `ant_gpu.py`, `ant_sparse.py`, `gpu_period*.py`)
- Results were produced on one workstation with an RTX 3090 (driver 610.88), Windows 11.

```
pip install -r requirements.txt
```

## Reproducing

Times are on the machine above. Scripts import each other, so run them from this folder (on Windows with `python -P`, set `PYTHONPATH=.`).

### C1: census

| command | output | time |
|---|---|---|
| `python ant_gpu.py 3` / `python ant_gpu.py 5` | `summary_n*.json`, `status_n*.npy`, `trans_n*.npy` | <1 s / ~2 min |
| `python validate.py 3` / `python validate.py 5 20000` | CPU cross-check (all 512 / 20,000 random) and 10⁵-step persistence check | minutes |
| `python ant_sparse.py 11 k` for k = 0…6 | `sparse_m11_k{k}.json`, `sample_m11_k{k}.npy` | k=5: ~20 min; k=6: 6.3 h (set `NCHUNKS=64` for checkpointing) |
| `python validate_sparse.py 11 k 2000` | CPU cross-check of ~2,000 sampled ranks and of the maximum | minutes |

### C2: periodic highways

| command | output | time |
|---|---|---|
| `python period_validate.py 18` | criterion tests, brute force vs DFS for length ≤ 18 | minutes |
| `python period_posctrl.py` | positive control (standard word recovered at N = 104) | seconds |
| `python period_search.py 20 48` | `period_results.jsonl` rows 20–48 | ~20 min |
| `python period_search.py ckpt 50 52` | rows 50, 52 (checkpointed) | 2,183 s + 6,762 s |
| `python gpu_period_check.py` | GPU port equals CPU for periods 20–36 | minutes |

### C3: Ke

| command | checks | time |
|---|---|---|
| `python ke_cert.py` | §4.1 table (word graph, SCCs, constants, potential, witness) | ~5 s |
| `python ke_lemmas.py 80` | quotient homomorphism, Lemma 1 (n, m ≤ 80), Lemma 2 (all phases + all-length argument) | ~10 s |

### Measurements (NOTE §5)

`ke_lockin.py [samples]` (needs `trans_n5.npy`), `nucleation_area.py`, `nucleation_closure.py`; frailty test: `frailty_test.py` (needs SciPy); attempt-rate × success-probability decomposition: `attempts.py` (~30 s) then `attempts_analysis.py`, definitions fixed beforehand in `PREREG_attempts.md`; orbit families: `orbit_family.py TMIN`, `orbit_family_all.py` (~80 s, writes `orbit_family_all.json`); width-10 scale estimate: `width_block.py W c…`, `w10_sanity.py c`.

## References to the preprints we build on

- A. Jillhewar, *Finite-Support Periodic Highways of Langton's Ant: Necessary Conditions, Transverse Exclusions, and Exact Search* (2026-08-17), https://atharva12456.github.io/langtons-ant-highway/paper.pdf
- H. Ke, *Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant*, v0.1.1 (2026), https://www.kehao.me/papers/langtons-ant-factors/paper-v0.1.1.pdf

Both were reimplemented from their text alone; none of their code or data is included here.

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Text, data and figures: CC BY 4.0 ([`LICENSE-TEXT`](LICENSE-TEXT)).

## Citation

See [`CITATION.cff`](CITATION.cff). DOI: [10.5281/zenodo.25009120](https://doi.org/10.5281/zenodo.25009120)
