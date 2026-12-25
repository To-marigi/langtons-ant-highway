"""Unattended driver of the sparse censuses: ant in the centre of an m x m box, k black cells, k = K1, ..., K2 in turn.

usage: python -P run_sparse.py WORKDIR m K1 K2
For every k: stage 1 (sparse_gpu.py) -> stage 2 and CPU cross-check (sparse_cpu.py) -> validity. The run halts at
the first k that is not valid or has an unresolved start; nothing after it is started.
Finished steps are skipped and stage 1 resumes from its checkpoint, so starting the driver again after any
interruption continues the run. Stage 1 is restarted when it fails or when its log has been silent for STALL seconds;
5 failures in a row without a new chunk stop the driver. Only one driver can run in a folder. Windows is kept from
sleeping while the driver runs. A file named STOP in WORKDIR ends the run cleanly; the next start removes it.
"""
import ctypes, hashlib, json, math, msvcrt, os, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = {"ant_exit_fast.py": "8b52237a4bb691ae470bbe11c5a9f1ef92d0c8c650d47925ac4ef3305808d606",
       "ant_cpu.py": "ba89948116afce794f89ea79145a18d18eea90276a01160fcf6446e34d593468",
       "sparse_gpu.py": "b260b0f4806424837476d06cd4baa5ecfe73f19f3b999ca6afb7fc5d12cb0806",
       "sparse_cpu.py": "a8ff4ed5e5aa10e247d4590c3949433c010aa14f94a3ef626017c12b7dc41104"}
CAP, STALL = 2_000_000, 300
m, K1, K2 = map(int, sys.argv[2:5]); assert m % 2 and 0 <= K1 <= K2 <= m * m
# Longest transients known before this program was written (all as s - 103 = T + 1).
# The author's census (doi 10.5281/zenodo.25009120) and PREREG_box9_k7.md: box, exact k.
OWN = {(11, 0): 9978, (11, 1): 46182, (11, 2): 87486, (11, 3): 161286, (11, 4): 215130, (11, 5): 300651, (11, 6): 312897, (9, 7): 374659}
# Published by others: box, at most k. k = 3: Qunxing (Mutsu-Saki-841/Langton-Highway); k = 4: Oliver Boersma (langtons-ant-4x4, near/).
UPTO = {(9, 3): 117522, (11, 3): 161286, (13, 3): 173539, (9, 4): 149267, (11, 4): 215130, (13, 4): 234882}
if "TEST_CAP" in os.environ:
    sys.exit("a test setting is present in the environment")
work = os.path.abspath(sys.argv[1]); os.makedirs(work, exist_ok=True); os.chdir(work)
lock = open("driver.lock", "a+"); lock.seek(0)
try:
    msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
except OSError:
    sys.exit("another driver is running in this folder")
log = open("driver.log", "a", encoding="utf-8")
if os.path.exists("STOP"):
    os.remove("STOP")


def say(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), *a, file=log, flush=True)


def load(path):
    try:
        return json.load(open(path))
    except (OSError, ValueError):
        return None


def kill_children_with_me():
    """Put this process in a job that dies with it, so no orphan can write to the checkpoint."""
    from ctypes import wintypes as w
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.CreateJobObjectW.restype = w.HANDLE; k32.GetCurrentProcess.restype = w.HANDLE
    k32.CreateJobObjectW.argtypes = [w.LPVOID, w.LPCWSTR]
    k32.SetInformationJobObject.argtypes = [w.HANDLE, ctypes.c_int, w.LPVOID, w.DWORD]
    k32.AssignProcessToJobObject.argtypes = [w.HANDLE, w.HANDLE]
    info = (ctypes.c_byte * 144)()  # JOBOBJECT_EXTENDED_LIMIT_INFORMATION on 64-bit Windows
    ctypes.c_uint32.from_buffer(info, 16).value = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
    job = k32.CreateJobObjectW(None, None)
    if not (k32.SetInformationJobObject(job, 9, info, 144) and k32.AssignProcessToJobObject(job, k32.GetCurrentProcess())):
        raise ctypes.WinError(ctypes.get_last_error())
    return job  # the handle must stay open


def step(script, *args, out, watch=False):
    """Run one program; with watch, end it when its log has been silent for STALL seconds."""
    e = dict(os.environ, PYTHONPATH=".", PYTHONIOENCODING="utf-8", PYTHONWARNINGS="ignore")
    with open(out, "a", encoding="utf-8") as f:
        p = subprocess.Popen([sys.executable, "-P", script, *map(str, args)], env=e, stdin=subprocess.DEVNULL,
                             stdout=f, stderr=subprocess.STDOUT, creationflags=0x08000000)
        t0 = time.time()
        while True:
            try:
                return p.wait(5)
            except subprocess.TimeoutExpired:
                if os.path.exists("STOP") and not watch:  # stage 1 ends by itself, the CPU steps are ended here
                    p.kill(); p.wait(); return "stopped"
                if watch and time.time() - max(t0, os.path.getmtime(out)) > STALL:
                    say("no output for", STALL, "s: ending", script); p.kill(); p.wait(); return "stalled"


def chunks_done(k):
    """Largest number of finished chunks recorded so far (one line per chunk)."""
    best = 0
    try:
        for line in open(f"chunks_m{m}_k{k}.jsonl"):
            try:
                best = max(best, json.loads(line)["chunk"] + 1)
            except ValueError:
                pass
    except OSError:
        pass
    return best


def quit_if_asked():
    if os.path.exists("STOP"):
        say("stopped on request"); sys.exit(0)


JOB = kill_children_with_me()
ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)  # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
for f in SHA:
    if not os.path.exists(f):  # the code of the first start is kept for the whole run
        shutil.copyfile(os.path.join(HERE, f), f)
# hashes of the text with LF line ends, so that a checkout with CRLF gives the same values
for f, h in SHA.items():
    if hashlib.sha256(open(f, "rb").read().replace(b"\r\n", b"\n")).hexdigest() != h:
        say("STOP: hash differs", f); sys.exit(2)
say("driver start pid", os.getpid(), "box", m, "k", K1, "to", K2)


def census(k, longest):
    """All steps for one k; longest = longest transient of the smaller k in this run."""
    name = f"m{m}_k{k}"; total = math.comb(m * m, k); chunks = -(-total >> 26); every = max(1, total // 50_000); fails = 0
    while not (a := load(f"gpu_{name}.json")):
        before = chunks_done(k)
        rc = step("sparse_gpu.py", m, k, out="stage1.log", watch=True)
        say("k", k, "stage 1 exit", rc, "chunks done", chunks_done(k), "of", chunks)
        quit_if_asked()
        if load(f"gpu_{name}.json"):
            continue
        fails = 1 if chunks_done(k) > before else fails + 1
        if fails >= 5:
            say("STOP: 5 failures without a new chunk"); sys.exit(3)
        time.sleep(30)
    if not (v := load(f"cpu_{name}.json")):
        say("k", k, "stage 2 and check exit", step("sparse_cpu.py", m, k, out="cpu.log"))
        quit_if_asked()
        v = load(f"cpu_{name}.json") or {}
    top = v.get("max_transient", -1); longest = max(longest, top)
    cond = {"1 total": a["certified"] + a["edge"] + a["cap"] == a["total"] == total and a["chunks"] == chunks and a["cap_steps"] == CAP,
            "2 histogram": sum(a["log2_hist"].values()) == a["certified"],
            "3 stage 2 complete": v.get("stage2_input") == a["edge"] + a["cap"] == a["n_undecided"],
            "4 cpu sample": v.get("sample_mismatches") == 0 and v["sample"] == (total - 1) // every + 1
            and v["sample_compared"] + v["sample_not_computed"] == v["sample"] and v["sample_not_computed"] <= a["n_undecided"],
            "5 chunk maxima": v.get("chunk_maxima_mismatches") == 0 and v["chunk_maxima"] == chunks,
            "6 known values": top >= max([t for (b, j), t in OWN.items() if b <= m and j == k], default=0)
            and top == OWN.get((m, k), top) and (K1 > 0 or longest == UPTO.get((m, k), longest))}
    r = {"k": k, "total": total, "valid": all(cond.values()), "unresolved": len(v.get("unresolved", [None])), "conditions": cond, "stage1": a, "cpu": v}
    say("k", k, "valid", r["valid"], "certified", a["certified"], "edge", a["edge"], "cap", a["cap"], "unresolved", r["unresolved"],
        "max transient", top, "seconds", round(a["seconds"]))
    return r, longest


runs = []; longest = -1; halted = None
for k in range(K1, K2 + 1):
    r, longest = census(k, longest); runs.append(r)
    if not r["valid"] or r["unresolved"]:
        halted = k; break
res = {"m": m, "K1": K1, "K2": K2, "valid": all(r["valid"] for r in runs), "halted_at_k": halted, "total": sum(r["total"] for r in runs),
       "unresolved": sum(r["unresolved"] for r in runs), "max_transient": longest, "runs": runs, "code": SHA}
with open("final.tmp", "w") as f:
    json.dump(res, f, indent=1); f.flush(); os.fsync(f.fileno())
os.replace("final.tmp", "final.json")
say("ALL DONE" if halted is None else "HALTED", "valid", res["valid"], "unresolved", res["unresolved"], "total", res["total"], "max transient", longest)
sys.exit(0 if halted is None else 5)
