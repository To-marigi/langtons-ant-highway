# paper3: Capture is not arrival: the exit stage and debris statistics of Langton's ant

Code, preregistrations, result files and figures for the paper
*Capture is not arrival: the exit stage and debris statistics of Langton's ant* (K. Osaki, ORCID 0009-0003-9256-7089).
DOI: [10.5281/zenodo.25131742](https://doi.org/10.5281/zenodo.25131742) (version 1.0.0, 2026-12-13; PDF and supplementary archive with the working notes). All versions: [10.5281/zenodo.25131741](https://doi.org/10.5281/zenodo.25131741).

This paper continues paper2 (`paper2/`, doi:10.5281/zenodo.25093213) and cites the note in `docs/NOTE.md`
(doi:10.5281/zenodo.25009120). None of this proves the highway conjecture.

## Layout

| path | contents |
|---|---|
| `paper3/draft/paper3_draft.md` | the paper (source of the PDF) |
| `paper3/draft/figures.py`, `paper3/draft/figures/` | the three figures, drawn only from saved result files; each block asserts that the plotted data reproduce the numbers stated in the paper |
| `paper3/draft/numbers_to_sources.md` | every number of the paper with its source file (in Japanese) |
| `paper3/PREREG_*.md` | the preregistrations of Section 4 (E5) and Section 6.6 (colour confirmation, with addendum 1) |
| `paper3/*.py` | recorders and analyses; `paper3/` is a package, run every script from the top folder (`python paper3/<script>.py`) |
| `paper3/*.json`, `paper3/*.log`, `paper3/e5/` | result files cited in the paper |

The scripts import modules of the top folder (`explore_mines.py`, `fate_confirm.py`, `ke_cert.py`, …), which are
the files of the NOTE and paper2 packages, unchanged.

The working notes cited as [F3§n] and [L§…] (`FINDINGS_3.md`, `LONGEST_note.md`, in Japanese) are in the Zenodo
archive of this paper, not here.

## Which file gives which section

| section | preregistration | code | results |
|---|---|---|---|
| §2, §3.2 (E1–E3) | — (exploratory counts) | `exit_rec.py`, `exit_run.py`, `exit_analysis.py` | `exit_analysis.json`, `exit_analysis.log` |
| §2, §3.1 (sparse boxes) | — (preliminary) | `explore_break.py`, `explore_break_survival.py` | `explore_break_4242.json`, `explore_break_survival.log` |
| §3.3 (entrance 4) | — (after the fact) | `exit_e4.py`, `exit_e4_trace.py`, `exit_e4_d4.py` | `exit_e4.log`, `exit_e4_trace.log`, `exit_e4_d4.log` |
| §4 (E5) | `PREREG_exit.md` | `exit_e5.py`, `exit_e5_sens.py`, `exit_e5_nzcap.py` | `e5/e5_results.json`, `e5/e5_sens.json`, `exit_e5_nzcap.log` |
| §5.1 (longest transient) | — (case study) | `dissect.py`, `dissect_analysis.py` | `dissect_analysis.json`, `dissect_extra.log` |
| §5.2–5.3 (long orbits) | — (exploratory) | `census_long.py`, `exit_e6.py`, `exit_e6_extra.py` | `census_long_verify.log`, `exit_e6_n5.json`, `exit_e6_k6.json`, `exit_e6_extra.log` |
| §6.1–6.5 (colour) | — (exploratory) | `p3_color_rec.py`, `p3_color_m1.py`, `p3_color_m2.py`, `p3_checks.py`, `p3_closure2.py`, `p3_closure3.py`, `p3_blackdecomp.py` | logs of the same names |
| §6.6 (confirmation) | `PREREG_color_confirm.md`, `PREREG_color_confirm_addendum1.md` | `p3_cc.py`, `p3_cc80.py`, `p3_rec80.py` | `p3cc80_results.json` (`p3cc_results_run1_invalid.json`: the invalid first run, kept for reference) |

## One change against the working copy

`exit_run.py`, `dissect.py` and `explore_break_survival.py` named the absolute path of the working folder
(`MAIN`, where untracked inputs live). In this repository it is `MAIN = "."`, the top folder. Nothing else differs.

## Inputs that are not in this repository

- `trans_n5.npy`, `family_n5.npy` (5×5 census and its orbit families): see `paper2/README.md`.
- `explore_frontier_raw_200000_*.npz` (paper2's records of the 5×5 sample): rewrite with `python explore_frontier.py sim`.
- `paper3/census_long/census_long_m11_k6_L131072_ranks.npz` (ranks of the long k = 6 orbits): rewrite with `paper3/census_long.py` (5.8 hours on one GPU).
- Raw per-run records (`paper3/exit/*.npz`, the colour records) are not published. They are rewritten by the recorders from the seeds listed in paper §8; the result files above are what the paper quotes.

## Requirements

As for paper2 (`paper2/README.md`): Python 3.14, NumPy 2.4, Numba 0.65 (CuPy for the GPU recorders), `matplotlib` for
the figures, pandoc ≥ 3.1 and Typst ≥ 0.14 for the PDF.

## Licence

Code: MIT (`LICENSE`). Text, figures and data: CC BY 4.0 (`LICENSE-TEXT`).
