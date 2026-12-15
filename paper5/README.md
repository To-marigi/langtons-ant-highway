# paper5: Capture by a vertical line

Code and result files for the paper
*Capture of Langton's ant by a vertical line of black cells, for every column and every length* (K. Osaki, ORCID 0009-0003-9256-7089).
DOI: [10.5281/zenodo.25234111](https://doi.org/10.5281/zenodo.25234111) (version 1.0.0, 2026-12-15; PDF and supplementary archive with the working notes). All versions: [10.5281/zenodo.25234110](https://doi.org/10.5281/zenodo.25234110).

This paper continues paper4 (`paper4/`, doi:10.5281/zenodo.25191878), whose translation and insertion lemmas it uses.

## How to run

Run every script from the top folder of the repository, with the output folder set to this paper's results and `paper4/` on the import path:

```
FRAGSEARCH_OUT=paper5/out_fragsearch PYTHONPATH=paper4 python paper5/line_farleft_cover.py
```

(PowerShell: `$env:FRAGSEARCH_OUT = "paper5/out_fragsearch"; $env:PYTHONPATH = "paper4"` first.) Python 3 with NumPy and Numba.
`PYTHONPATH=paper4` is needed by `line_farleft_cover.py`, which stood beside `fragsearch.py` in `paper4/` of the working copy; the other checkers put `paper4/` on the path themselves (tested: `never_read`, `far_right` and `line_farleft_finite.py summary` run without it).
On a fresh clone, this reproduces Proposition 7.3 (888,349 pairs, 0 holes), Lemma 6.1 (`never_read`) and Lemma 3.2 (`far_right`).

The scripts are the ones that produced the results, unchanged. They import two files from elsewhere in this repository:

- `paper4/fragsearch.py`: the output folder `OUT`, which `FRAGSEARCH_OUT` redirects here;
- `fate_confirm.py` at the top folder: the 84 legal windows.

They import nothing else. In particular, `line_capture_proof.py` contains a mode for a dashed line (`dash`), which this paper does not use, and the dashed-line code is not part of this folder.

## Layout

| path | contents |
|---|---|
| `paper5/paper5.md` | the paper (source of the PDF) |
| `paper5/line_capture_proof.py` | the near-side checker (Section 3, Lemma 3.2); also used for the finite columns (Proposition 7.1) |
| `paper5/line_farleft_q.py` | the far side: Lemmas 4.1–4.3, 5.1 (bases), 6.1, Proposition 7.2 |
| `paper5/line_farleft_finite.py` | Proposition 7.1 (86 finite classes; detached workers, resumable) |
| `paper5/line_farleft_cover.py` | Proposition 7.3 (coverage) and the sample cross-check |
| `paper5/out_fragsearch/` | result files; empty `.err` files and intermediate results of earlier checker versions are not included |
| `paper5/out_fragsearch/farleft_desk/` | desk scans and the naive simulation of the notes [LF] §4, §7, §10 |

In the four desk scripts (`dline_scan.py`, `strip_check.py`, `strip_reduce.py`, `verify_farleft.py`) one line was changed for publication: the repository root, a local path in the working copy, is now computed relative to the script, and `paper5/` is put on the import path. Nothing else differs.

The working notes [LC] and [LF] (in Japanese) are in the Zenodo archive of this paper, not here. They cite a note on a dashed line, which is not published with this paper; the tools taken from it (Lemma 2.3 and Corollary 2.4) are proved in Section 2 of the paper.

## Which file gives which part

| part | command | results |
|---|---|---|
| Theorem 3.1 (136 classes) | `line_capture_proof.py all <classes>` | `line_capture_proof_vline*.jsonl` |
| Lemma 3.2 | `line_capture_proof.py far_right` | printed |
| Lemma 4.1 premises | `line_farleft_q.py setup E\|O X` | printed |
| Proposition 5.2 | `line_farleft_q.py base2 …`, `search2 …` | `base2_*.json`, `line_farleft_q_*_search2_*.jsonl` |
| Lemma 6.1 | `line_farleft_q.py never_read` | printed |
| Proposition 7.1 | `line_farleft_finite.py <worker> <n_workers>`, `summary` | `line_farleft_finite*_w*.jsonl` |
| Proposition 7.2 | `line_farleft_q.py edges …` | `line_farleft_q_*_edges_*.jsonl` |
| Proposition 7.3 | `line_farleft_cover.py` | printed (888,349 pairs, 0 holes) |
| Section 8, sample | `line_farleft_cover.py sample …` | `line_farleft_sample_*` |

## Licence

Code: MIT. Text and data: CC BY 4.0 (see `LICENSE` and `LICENSE-TEXT` at the top of the repository).
