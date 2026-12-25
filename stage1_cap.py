"""Stage 1 of PREREG_box6_all.md: ant_exit_fast.run, unchanged, with the step cap given on the command line.

usage: python stage1_cap.py n col nchunks cap
Output files, checkpoint, resume and STOP are those of ant_exit_fast.py, whose own command line always
uses a cap of 2,000,000. SAMPLE_EVERY in the environment is for tests.
"""
import json, os, sys
import numpy as np
from ant_exit_fast import replace_synced, run

if __name__ == "__main__":
    n, col, nchunks, cap = map(int, sys.argv[1:5]); name = f"n{n}_c{col}"
    out, sample, chunkmax = run(n, col, cap=cap, sample_every=int(os.environ.get("SAMPLE_EVERY", 1_000_003)), nchunks=nchunks,
                                log=lambda s: print(s, flush=True), ckpt=f"ckpt_exit_{name}.npz", chunklog=f"chunks_{name}.jsonl")
    replace_synced(f"sample_{name}.npy", lambda f: np.save(f, sample))
    replace_synced(f"chunkmax_{name}.npy", lambda f: np.save(f, chunkmax))
    replace_synced(f"exit_{name}.json", lambda f: f.write(json.dumps(out).encode()))
    print(json.dumps({q: v for q, v in out.items() if q != "unresolved_cfgs"}), flush=True)
