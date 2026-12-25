# Note on the SHA-256 values

Added after the results, on 2026-12-25. Nothing in the preregistration, the code or the results has been changed.

`PREREG_box9_k7.md` (section 4.1) lists SHA-256 values for three files. For two of them the copy in this repository gives a different value. The only difference is the line endings: the registered values were computed on files with CRLF line endings, and this repository stores the same text with LF.

| File | Registered value | Value in this repository (LF) | After converting to CRLF |
|---|---|---|---|
| `ant_sparse.py` | `963670319140837ce01bb263f9917361da9bc1d549b7bf7917f40e85d40d0163` | `4eeae48b7c6ef5b5e3ac8e6a947677c0b5a88d192a6985015a2dadf33574a071` | equals the registered value |
| `ant_cpu.py` | `cb7bd273050d43cfbe857e2dada8d1b7056c6b373fe9de902f0cc0bf8f308601` | `ba89948116afce794f89ea79145a18d18eea90276a01160fcf6446e34d593468` | equals the registered value |
| `validate_sparse.py` | `7fe110de081db74d1efef81943a789a47fd00674717045067e4a941ee58023e9` | the same | not needed (registered with LF) |

To check this from the repository root (Python 3):

```
python -c "import hashlib; [print(f, hashlib.sha256(open(f,'rb').read().replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')).hexdigest()) for f in ('ant_sparse.py','ant_cpu.py')]"
```

**Effect on the driver.** `run_box9_k7.py` compares these hashes when it starts, so on a plain checkout it stops with `STOP: hash differs`. To run it, convert `ant_sparse.py` and `ant_cpu.py` to CRLF and keep `validate_sparse.py` with LF.

**Effect on the results.** None. In the main run the driver made the same comparison on the files it used, and they matched the registered values.
