# paper6: Gaps that do not grow with the number of black cells

Code and result files for the paper
*Gaps that do not grow with the number of black cells: a skeleton procedure for Langton's ant with separated black cells* (K. Osaki, ORCID 0009-0003-9256-7089).
DOI: [10.5281/zenodo.25454565](https://doi.org/10.5281/zenodo.25454565) (version 1.0.0, 2026-12-21; PDF and supplementary archive with the working notes). All versions: [10.5281/zenodo.25454564](https://doi.org/10.5281/zenodo.25454564).

This paper continues paper4 (`paper4/`, doi:10.5281/zenodo.25191878), whose lemmas (highway persistence, escape certificate, locality, clean triggers) it uses.

## How to run

Run every script from the top folder of the repository. Python 3 with NumPy and Numba.

```
python paper6/lineB_window_check.py "P3h1:20,P3h15:20" "P3h4:10" "P3h5:10" "P3h0:25"
```

On a fresh clone this reproduces the window checks of Sections 6 and 7 (all four chains pass for m = 1, ..., M* + p), from the table in `paper6/out_lineB/`. `python paper6/lineB_table.py` rebuilds the table itself (`table.json`, `table_cells.npz`).

The scripts import from elsewhere in this repository:

- `paper4/b1check.py` and `paper4/island_lemma.py` (the blank orbit, the certificate);
- `fate_confirm.py` at the top folder (the 84 legal windows).

## Layout

| path | contents |
|---|---|
| `paper6/paper6.md` | the paper (source of the PDF) |
| `paper6/lineB_table.py` | the table of Section 3 (22 events Λ(h)) |
| `paper6/lineB_chain.py` | the skeleton procedure `skeleton()` (Section 4); random and periodic chains, comparison with the real orbit (Section 8) |
| `paper6/lineB_window_check.py` | the finite checks (F1)–(F6) and M* of the window lemma (Sections 6–7) |
| `paper6/lineB_window.py` | the earlier window measurement ([LB] §11.3) |
| `paper6/lineB_bystander.py` | stray blacks (Section 8) |
| `paper6/lineB_window_refute.py` | the test of the window lemma on 196 patterns (Section 8) |
| `paper6/out_lineB/` | result files; `episodes.npz` is a copy of the output of `paper4/b1episodes.py`, read by `lineB_table.py` |

The scripts were written in `paper4/` of the working copy, and their docstrings still say `python paper4/...`; run them as `python paper6/...`. For publication four lines were changed, nothing else:
- `lineB_chain.py`: the result folder `paper4/out_lineB` became `paper6/out_lineB`;
- `lineB_table.py`: the same, and `episodes.npz` is read from `paper6/out_lineB/` instead of `paper4/out_b1/`;
- `lineB_window_refute.py`: `paper6` instead of `paper4` on the import path.

The working notes [LB] and [LA] (in Japanese) are in the Zenodo archive of this paper, not here.
