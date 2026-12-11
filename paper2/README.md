# paper2: Transients of Langton's ant as renewal of chaotic exploration

Code, preregistrations, result files and figures for the measurement paper
*Transients of Langton's ant as renewal of chaotic exploration* (K. Osaki, ORCID 0009-0003-9256-7089).
DOI: [10.5281/zenodo.25093213](https://doi.org/10.5281/zenodo.25093213) (version 1.0.0, 2026-12-11; PDF and supplementary archive). All versions: [10.5281/zenodo.25093210](https://doi.org/10.5281/zenodo.25093210).

This paper is separate from the note in `docs/NOTE.md` (doi:10.5281/zenodo.25009120). It cites that
note and restates two of its package's results (§3 and §4.1). None of this proves the highway conjecture.

## Layout

| path | contents |
|---|---|
| `paper2/paper.md` | the paper (source of the PDF) |
| `paper2/figures.py`, `paper2/figures/` | the six figures, drawn only from saved result files; each block asserts that the plotted data reproduce the numbers stated in the paper |
| `paper2/figdata.py`, `paper2/figdata/` | mean curves and tables behind Figs. 3–6, recomputed on the judged seeds |
| `paper2/build_pdf.py` | PDF build (pandoc → Typst → PDF) |
| `PREREG_*.md` (top folder) | the 16 preregistrations, each committed before its measurement |
| `*_confirm.py`, `*.py` (top folder) | measurement and analysis code; run from the top folder |
| `*_results.json`, `*_results.jsonl`, `*_check.json`, `*.log` | result files and code checks cited in the paper |
| `VERIFY_v2_spec.md`, `VERIFY_v2_RESULTS.md`, `confirm_tcommon_m11.log` | rules and results of the residue test and the rotor-walk check (§9); one line of the spec (a local path) is redacted |

The code sits in the top folder, next to the NOTE package, because the scripts import its modules
(`ant_cpu.py`, `ke_cert.py`, …) and read and write files in the current folder.

## Which file gives which section

| section | preregistration | code | results |
|---|---|---|---|
| §3 | `PREREG_attempts.md` | `attempts.py`, `attempts_analysis.py` | `attempts_analysis.json` |
| §4.1 | — (exploratory) | `frailty_test.py` | `frailty_test.json` |
| §4.2 | `PREREG_heterogeneity.md` | `heterogeneity.py` | `heterogeneity_results.json` |
| §4.3 | `PREREG_fate.md` | `fate_confirm.py` | `fate_confirm_results*.json` |
| §4.4 | `PREREG_drift.md` | `drift_confirm.py` | `drift_confirm_results.json` |
| §4.5 | `PREREG_counterfactual.md`, `PREREG_geometry.md`, `PREREG_echo.md` | `cf_confirm.py`, `geom_confirm.py`, `geom_confirm_overflow.py`, `echo_confirm.py`, `echo_overflow.py` | `cf_confirm_results.json`, `geom_confirm_results.json`, `echo_confirm_results*.json` |
| §4.6 | `PREREG_alignment.md` | `entrance_tree.py`, `entrance_alignment*.py`, `align_sim.py`, `align_confirm.py` | `align_confirm_results.json` |
| §4.7 | — (exploratory) | `explore_gfail_*.py`, `explore_mines*.py`, `explore_closure_*.py` | logs of the same names |
| §4.8 | `PREREG_direction.md` | `direction_confirm.py` | `direction_confirm_results.json` |
| §4.9 | `PREREG_frontier.md`, `PREREG_frontier2.md` | `frontier_confirm.py`, `frontier2_confirm.py`, `explore_frontier.py` | `frontier*_confirm_results.json` |
| §4.10 | `PREREG_sparse.md` | `sparse_confirm.py`, `explore_bigbox2.py` | `sparse_confirm_results.json` |
| §5–§8 | `PREREG_bridge.md`, `PREREG_density.md`, `PREREG_carryover.md`, `PREREG_renewal.md` | `bridge_mishra.py`, `density_sweep.py`, `carryover.py`, `renewal.py` | `bridge_mishra.json`, `density_results.jsonl`, `carryover_results.jsonl`, `renewal_results.jsonl` |
| §9 | `VERIFY_v2_spec.md` | `confirm_tcommon_m11.py`, `explore_reversal.py`, `explore_live*.py`, `explore_odometer.py` | `VERIFY_v2_RESULTS.md`, `confirm_tcommon_m11.log` |

## Inputs that are not in this repository

- `trans_n5.npy`, `status_n5.npy` (5×5 census, 167 MB): in the Zenodo archive of the note
  (`large/`), or regenerate with `python ant_gpu.py 5`.
- `family_n5.npy` (orbit families of the 5×5 census, 268 MB): regenerate with `python orbit_family_all.py`.
- Raw per-run records (`*_raw_*.npz`) are not published. They are rewritten by the `*_confirm.py`
  scripts from the seeds listed in paper §10; the result files above are what the paper quotes.

## Requirements

As for the NOTE package (`requirements.txt`), plus `matplotlib` for the figures, and pandoc ≥ 3.1 and
Typst ≥ 0.14 for the PDF. The measurements were run with Python 3.14, NumPy 2.4 and Numba 0.65 on one
Windows 11 workstation.

## Licence

Code: MIT (`LICENSE`). Text, figures and data: CC BY 4.0 (`LICENSE-TEXT`).

## History

The working history of the measurement line, with the original commit times, is published
separately: <https://github.com/To-marigi/langtons-ant-highway-history>. Preregistrations there are
committed before the results they govern; the commit times are recorded by git on the author's
machine and are not certified by a third party (paper §10).
