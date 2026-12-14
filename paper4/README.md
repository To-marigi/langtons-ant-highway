# paper4: Gaps before the highway

Code, preregistrations, result reports and result files for the paper
*Gaps before the highway: a bound for one black cell and the limits of episode-based targets in Langton's ant* (K. Osaki, ORCID 0009-0003-9256-7089).
DOI: [10.5281/zenodo.25191878](https://doi.org/10.5281/zenodo.25191878) (version 1.0.0, 2026-12-14; PDF and supplementary archive with the working notes). All versions: [10.5281/zenodo.25191877](https://doi.org/10.5281/zenodo.25191877).

This paper continues paper3 (`paper3/`, doi:10.5281/zenodo.25131742) and paper2 (`paper2/`, doi:10.5281/zenodo.25093213), and corrects two statements of the note in `docs/NOTE.md` (doi:10.5281/zenodo.25009120; see Section 3 of the paper). None of this proves the highway conjecture.

## Layout

| path | contents |
|---|---|
| `paper4/paper4.md` | the paper (source of the PDF) |
| `paper4/PREREG_*.md` | the ten preregistrations named in Appendix A (in Japanese) |
| `paper4/RESULT_*.md` | the result report of each run (in Japanese) |
| `paper4/*.py`, `paper4/*.ps1` | proofs' finite checks, searches and tallies; run every script from the top folder (`python paper4/<script>.py`) |
| `paper4/out_*/` | summary result files (json, log); raw arrays are not included |

The scripts import `fate_confirm.py` of the top folder (the table ℒ₁₀; unchanged from the NOTE package).
`avoid_bigA.py` and `budget_run.py` are copied unchanged from the working copy of paper3, where they were written; they are not part of the published `paper3/` folder.
The hour-scale runs use the PowerShell launchers, which checkpoint and resume.

The working notes cited by bracketed keys ([B1], [F1], [IS], [D], [EP], [TX], [IF]; in Japanese) are in the Zenodo archive of this paper, not here.

## Which file gives which part

| part | preregistration | code | results |
|---|---|---|---|
| §4, Theorems 4.1–4.3 | — (finite checks inside proofs) | `f1_proof.py`, `fragsearch.py`, `ratio_trace.py`, `witness_trace.py` | `out_fragsearch/f1_proof*.json`, `ratio_trace.json`, `witness_trace.json` |
| §4, family searches (T1) | `PREREG_fragsearch.md`, `PREREG_T1search.md`, `PREREG_T1c5.md` | `fragsearch.py`, `t1search.py`, `run_anneal.ps1`, `run_t1anneal.ps1` | `out_fragsearch/`, `out_t1search/`, `out_t1c5/` |
| §5, stress tests | `PREREG_T2search.md` (run not used), `PREREG_T2search2.md`, `PREREG_T2reflect.md`, `PREREG_rerun_stop.md` | `t2search.py`, `t2reflect.py`, `rerun_stop.py`, `run_t2reflect.ps1`, `run_rerun.ps1` | `out_t2search/`, `out_t2search2/`, `out_t2reflect/`, `out_rerun_stop/` |
| §6, Theorem 6.1 | `PREREG_T2B1.md` | `b1check.py` | `out_b1/` |
| §7, Lemma 7.1, episodes | `PREREG_island.md` | `island_lemma.py`, `island_track.py` | `out_island/` |
| §8–9, one-black episodes | — (tallies) | `b1episodes.py`, `b1debris.py` | `out_b1/episodes*.json`, `out_b1/debris.json` |
| §9, (b2) search | `PREREG_T2spread.md` | `t2spread.py`, `t2spread_tally.py`, `run_t2spread.ps1` | `out_t2spread/` |
| §8, imfinn's family | — (after the fact) | `imfinn_wave_gap.py`, `imfinn_wave_ep.py`, `imfinn_wave_check2.py` | printed by the scripts |

## Licence

Code: MIT. Text and data: CC BY 4.0 (see `LICENSE` and `LICENSE-TEXT` at the top of the repository).
