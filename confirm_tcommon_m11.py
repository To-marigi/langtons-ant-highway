"""v2 Part 2 confirmation on the 11x11 systematic samples (VERIFY_v2_spec.md). Run once."""
import hashlib, json
import numpy as np
from tcommon_lib import residues, gaps

LOG = open("confirm_tcommon_m11.log", "w", encoding="utf-8")
def log(s=""):
    print(s); LOG.write(s + "\n"); LOG.flush()

for f in ("VERIFY_v2_spec.md", "confirm_tcommon_m11.py", "tcommon_lib.py"):
    log(f"sha256 {f} {hashlib.sha256(open(f, 'rb').read()).hexdigest()}")

S = {}; ok = True
for k in range(7):
    a = np.load(f"release/sample_m11_k{k}.npy"); s = json.load(open(f"release/sparse_m11_k{k}.json"))
    T = a[a[:, 0] == 1, 1].astype(np.int64); S[k] = T
    log(f"k={k}: n={len(T)} (census {s['total']}, every {s['sample_every']}), max={T.max()} (census {s['max_transient']}), mean={T.mean():.1f}, median={np.median(T):.0f}")
    if k == 0: ok &= T[0] == 9978
    elif k <= 2: ok &= T.max() == s["max_transient"] and len(T) == s["total"]
    else: ok &= T.max() <= s["max_transient"]
log(f"C1 checks: {'pass' if ok else 'FAIL'}")
if not ok: raise SystemExit("C1 failed")

log("\n== C2 primary: pooled k=1..6 ==")
pooled = np.concatenate([S[k] for k in range(1, 7)]); log(f" n = {len(pooled)}")
residues(pooled, log)
for k in range(1, 7):
    log(f"\n== C2 {'secondary' if k >= 3 else 'descriptive'}: k={k} ==")
    residues(S[k], log)
for k in range(1, 7):
    log(f"\n== C3 gaps: k={k} ==")
    gaps(S[k], log)
