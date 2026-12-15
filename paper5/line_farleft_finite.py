"""paper5 material: the finite d of the far-left line (d <= -28 with a = -d - 26 below the two-band bases of
line_farleft_q.py), proved class by class with the unchanged checker line_capture_proof.prove_class (the checker's
own `all` mode only covers d = -60..60).

Jobs (family vline:d, residue of m mod 2):
  even d = -28 .. -64, both residues (two-band bases at a0 = 40, i.e. d <= -66)
  odd d, m even (b odd):  d = -29 .. -73   (base a0 = 49, d <= -75)
  odd d, m odd  (b even): d = -29 .. -77   (base a0 = 45, d <= -71; but the edge families for b = 2, 4, 6, 8, 12,
                                            14, 20 need X = 55, usable only for a >= 51 (d <= -77), and (a, b) = (51, 2)
                                            has a north-east certificate, so d = -71 .. -77 are done here as well)
  extra jobs can be given as family:residue,... (e.g. vline:-75:1).
Each worker writes one JSON line per finished class (flushed and fsynced) to out_fragsearch/line_farleft_finite_w<i>.jsonl;
a torn last line from a kill is cut off on restart and the finished classes are skipped.
Usage (repository root): python paper4/line_farleft_finite.py <worker> <n_workers> [jobs]
                         python paper4/line_farleft_finite.py summary
"""
import sys, os, json, glob, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper4"))
import line_capture_proof as L  # noqa: E402
from fragsearch import OUT  # noqa: E402
from fate_confirm import tables  # noqa: E402


def default_jobs():
    jobs = [(f"vline:{d}", r) for d in range(-28, -65, -2) for r in (0, 1)]
    jobs += [(f"vline:{d}", 0) for d in range(-29, -74, -2)]
    jobs += [(f"vline:{d}", 1) for d in range(-29, -78, -2)]
    return jobs


def load_done(outf):
    done = set()
    if os.path.exists(outf):
        with open(outf, "rb") as f:
            raw = f.read()
        keep = raw[:raw.rfind(b"\n") + 1]
        if len(keep) != len(raw):
            with open(outf, "wb") as f:
                f.write(keep); f.flush(); os.fsync(f.fileno())
        for line in keep.decode("utf-8").splitlines():
            r = json.loads(line); done.add((r["family"], r["residue"]))
    return done


def main():
    if sys.argv[1] == "summary":
        rows = []
        for fn in sorted(glob.glob(os.path.join(OUT, "line_farleft_finite*_w*.jsonl"))):
            rows += [json.loads(l) for l in open(fn, encoding="utf-8")]
        jobs = default_jobs(); have = {(r["family"], r["residue"]): r for r in rows}
        print("done %d of %d default jobs; proved %d" % (sum(1 for j in jobs if j in have),
                                                         len(jobs), sum(1 for r in rows if r["proved"])))
        for r in sorted(rows, key=lambda r: (int(r["family"].split(":")[1]), r["residue"])):
            b = r.get("base") or {}
            print(r["family"], r["residue"], r["proved"], b.get("m0"), b.get("mode"), b.get("P_cross"),
                  r.get("prediction_ok"), r.get("bases_tried"), r.get("seconds"))
        return
    w, n = int(sys.argv[1]), int(sys.argv[2])
    if len(sys.argv) > 3:
        jobs = [(":".join(j.split(":")[:2]), int(j.split(":")[2])) for j in sys.argv[3].split(",")]
    else:
        jobs = default_jobs()
    assert 0 <= w < n
    jobs = jobs[w::n]
    legal = tables()[0]
    tag = os.environ.get("LFF_TAG", "")
    outf = os.path.join(OUT, f"line_farleft_finite{tag}_w{w}.jsonl")
    done = load_done(outf)
    with open(outf, "a", encoding="utf-8") as f:
        for name, r in jobs:
            if (name, r) in done:
                continue
            t = time.time()
            res = L.prove_class(name, r, legal)
            res["seconds"] = round(time.time() - t, 1)
            f.write(json.dumps(res, default=str) + "\n"); f.flush(); os.fsync(f.fileno())
            print(name, r, res["proved"], (res.get("base") or {}).get("m0"), res.get("prediction_ok"), res["seconds"],
                  flush=True)


if __name__ == "__main__":
    main()
