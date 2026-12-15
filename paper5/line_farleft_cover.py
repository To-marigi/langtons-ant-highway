"""paper5 material: coverage of the far-left line L(d, m), d <= -28, by the proofs of line_farleft_q.py and
line_farleft_finite.py (notes: line-farleft-notes.md, sections 9-11).

For d <= -28: a = -d - 26, b = m - 1 - h(d) = m + d + 26 (h(d) = -d - 27), m = a + b >= 1.
Sources (read from the result files in out_fragsearch/):
  N   lemma N (never_read): b <= -1, every d <= -22
  FIN line_capture_proof.prove_class for (vline:d, m mod 2): every m of that residue (line_farleft_finite*.jsonl)
  B2  two-band base (a0, b0) of a class (parity of d, parity of b): a >= a0 (same parity), b >= b0 (same parity)
  E1  edge family (line_farleft_q_*_edges_*.jsonl): b fixed, a >= a0(b); single pairs a_lo <= a < a0(b) by lemma T
Every source is infinite in a (and B2 also in b); this script checks that for each class every b >= 0 is covered for
every a beyond the finite d, using the structure: a pair (a, b) with a >= A and b >= B for finite A, B is covered by
B2; b < b0 by the edge families; a below the families' start by FIN. The check runs over d = -28 .. -1000 and
b = -5 .. 400 (B2 and the edge families do not depend on the size beyond their bases).
Usage (repository root): python paper4/line_farleft_cover.py
"""
import os, sys, json, glob
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from fragsearch import OUT  # noqa: E402

# two-band bases (section 9): read from the base2 results; each must pass, with its prediction test and its
# cross-check against the true line
BASE_FILES = {("E", 0): "base2_E17_40_32.json", ("E", 1): "base2_E17_40_33.json",
              ("O", 1): "base2_O17_49_31.json", ("O", 0): "base2_O17_45_44.json"}
B2 = {}
for key, fn in BASE_FILES.items():
    r = json.load(open(os.path.join(OUT, fn), encoding="utf-8"))
    assert r["ok"] and all(x["match"] and x["ok_T"] for x in r["prediction"]) and all(x["match"] for x in r["true_L"]), fn
    assert r["parity"] == key[0] and r["b0"] % 2 == key[1]
    B2[key] = (r["a0"], r["b0"])


def load():
    fin = {}
    for fn in glob.glob(os.path.join(OUT, "line_farleft_finite*_w*.jsonl")):
        for l in open(fn, encoding="utf-8"):
            r = json.loads(l)
            d = int(r["family"].split(":")[1])
            fin[(d, r["residue"])] = fin.get((d, r["residue"]), False) or bool(r["proved"] and r.get("prediction_ok"))
    edges = {}
    for fn in glob.glob(os.path.join(OUT, "line_farleft_q_*_edges_*.jsonl")):
        for l in open(fn, encoding="utf-8"):
            r = json.loads(l)
            key = (r["parity"], r["b"])
            fam = {"X": r["X"], "a0b": r["a0b"] if r.get("prediction_ok") else None,
                   "singles_ok": {x["a"] for x in r["singles"] if x["ok"]}}
            edges.setdefault(key, []).append(fam)
    return fin, edges


def covered(d, m, fin, edges):
    if m < 1:
        return "empty"
    a = -d - 26; b = m + d + 26
    if b <= -1:
        return "N"
    if fin.get((d, m % 2)):
        return "FIN"
    par = "E" if d % 2 == 0 else "O"
    a0, b0 = B2[(par, b % 2)]
    if a >= a0 and b >= b0:
        return "B2"
    for fam in edges.get((par, b), []):
        if fam["a0b"] is not None and a >= fam["a0b"]:
            return "E1"
        if a in fam["singles_ok"]:
            return "T"
    return None


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "sample":
        return sample(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    fin, edges = load()
    # the finite window below is enough only if every finite threshold lies inside it
    a0b_max = max(f["a0b"] for fams in edges.values() for f in fams if f["a0b"] is not None)
    single_max = max((a for fams in edges.values() for f in fams for a in f["singles_ok"]), default=0)
    b0_max = max(b0 for _, b0 in B2.values()); a0_max = max(a0 for a0, _ in B2.values())
    fin_dmin = min(d for d, _ in fin)
    assert max(a0b_max, single_max, a0_max) + 26 < 1000 and b0_max < 400 and fin_dmin > -1000
    holes = []; count = {}
    for d in range(-28, -1001, -1):
        for m in range(1, -d + 400):
            src = covered(d, m, fin, edges)
            count[src] = count.get(src, 0) + 1
            if src is None:
                holes.append((d, m, -d - 26, m + d + 26))
    print(json.dumps({"bases": {str(k): v for k, v in B2.items()}, "a0b_max": a0b_max, "single_max": single_max,
                      "b0_max": b0_max, "finite_d_min": fin_dmin,
                      "counts": count, "holes": len(holes), "first_holes": holes[:40],
                      "finite_classes": len(fin), "finite_proved": sum(fin.values()),
                      "edge_b": sorted(edges.keys())}, default=str))


def sample(worker, n_workers, tag):
    """Cross-check (not part of the proof): the true line L(d, m) with line_capture_proof.certificate on a stratified
    sample over the sources: every edge base a0(b) and a0(b) + 2, + 10; the two-band bases and (a0 + 2i, b0 + 2j);
    random pairs with d = -28 .. -300 and b = -3 .. 120. Resumable JSONL, one line per pair."""
    import random
    sys.path.insert(0, os.path.join(ROOT, "paper4"))
    import line_capture_proof as L
    from fate_confirm import tables
    legal = tables()[0]
    fin, edges = load()
    pairs = set()
    for (par, b), fams in edges.items():
        for f in fams:
            if f["a0b"] is not None:
                for i in (0, 1, 5):
                    pairs.add((-26 - (f["a0b"] + 2 * i), b))
    for (par, bp), (a0, b0) in B2.items():
        for i, j in ((0, 0), (2, 3), (7, 1), (20, 15)):
            pairs.add((-26 - (a0 + 2 * i), b0 + 2 * j))
    rnd = random.Random(20261214)
    while len(pairs) < 400:
        pairs.add((rnd.randint(-300, -28), rnd.randint(-3, 120)))
    pairs = sorted(pairs)[worker::n_workers]
    outf = os.path.join(OUT, f"line_farleft_sample_{tag}_w{worker}.jsonl")
    done = set()
    if os.path.exists(outf):
        raw = open(outf, "rb").read(); keep = raw[:raw.rfind(b"\n") + 1]
        if len(keep) != len(raw):
            open(outf, "wb").write(keep)
        done = {(json.loads(l)["d"], json.loads(l)["b"]) for l in keep.decode().splitlines()}
    with open(outf, "a", encoding="utf-8") as f:
        for d, b in pairs:
            if (d, b) in done:
                continue
            m = b - d - 26
            if m < 1:
                continue
            src = covered(d, m, fin, edges)
            c, _, _ = L.certificate({(d, y) for y in range(-1, m - 1)}, legal)
            r = {"d": d, "b": b, "m": m, "source": src, "captured": bool(c and c["ok"]),
                 "t0": c["t0"] if c else None, "drift": list(c["p"]) if c else None,
                 "retries": c.get("proxy_retries") if c else None}
            f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
            print(d, b, src, r["captured"], flush=True)


if __name__ == "__main__":
    main()
