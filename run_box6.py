"""Unattended driver for the main run of PREREG_box6_exit0.md (sections 4 and 6).

usage: python -P run_box6.py WORKDIR [n col nchunks]      (default 6 0 1024; other values are for tests)
Order: stage 1 (ant_exit_fast.py, see CHANGE_box6_fast.md) -> stage 2 (stage2_exit.py) -> CPU cross-check (validate_exit.py) -> validity.
Finished steps are skipped and stage 1 resumes from its checkpoint, so starting the driver again after
any interruption continues the run. Stage 1 is restarted when it fails or when its log has been silent
for STALL seconds (it writes a line every minute); 5 failures in a row without a new chunk stop the
driver. Only one driver can run in a folder. Windows is kept from sleeping while the driver runs.
A file named STOP in WORKDIR (box6_ctl.ps1 stop) ends the run cleanly; the next start removes it.
"""
import ctypes, hashlib, json, math, msvcrt, os, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = {"ant_exit_fast.py": "8b52237a4bb691ae470bbe11c5a9f1ef92d0c8c650d47925ac4ef3305808d606",
       "ant_exit_cpu.py": "4ab0bec01c04df1cb358728e720697263e4ed620ea7560d2965962e47c6d650e"}
MAIN = len(sys.argv) == 2
n, col, nchunks = (6, 0, 1024) if MAIN else map(int, sys.argv[2:5])
STALL = int(os.environ.get("STALL", 300))
if MAIN and any(q in os.environ for q in ("SAMPLE_EVERY", "STAGE2_STEPS", "STAGE2_BOARD", "OUT_TAG", "CRASH_AFTER_CHUNKS")):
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


def chunks_done():
    """Largest number of finished chunks recorded so far (one line per chunk)."""
    best = 0
    try:
        for line in open(f"chunks_{name}.jsonl"):
            try:
                best = max(best, json.loads(line)["chunk"] + 1)
            except ValueError:
                pass
    except OSError:
        pass
    return best


def quit_if_asked():
    if os.path.exists("STOP"):
        say("stopped on request, chunks done", chunks_done()); sys.exit(0)


JOB = kill_children_with_me()
ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)  # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
name = f"n{n}_c{col}"
FILES = [*SHA, "stage2_exit.py", "validate_exit.py"]
for f in FILES:
    if not os.path.exists(f):  # the code of the first start is kept for the whole run
        shutil.copyfile(os.path.join(HERE, f), f)
# hashes of the text with LF line ends, so that a checkout with CRLF gives the same values
hashes = {f: hashlib.sha256(open(f, "rb").read().replace(b"\r\n", b"\n")).hexdigest() for f in FILES}
for f, h in SHA.items():
    if hashes[f] != h:
        say("STOP: hash differs", f); sys.exit(2)
say("driver start pid", os.getpid(), "n", n, "col", col, "chunks done", chunks_done(), "of", nchunks, "code", json.dumps(hashes))
fails = 0
while not (a := load(f"exit_{name}.json")):
    before = chunks_done()
    rc = step("ant_exit_fast.py", n, col, nchunks, out="stage1.log", watch=True)
    say("stage 1 exit", rc, "chunks done", chunks_done())
    quit_if_asked()
    if load(f"exit_{name}.json"):
        continue
    fails = 1 if chunks_done() > before else fails + 1
    if fails >= 5:
        say("STOP: 5 failures without a new chunk"); sys.exit(3)
    time.sleep(min(30, STALL))
say("stage 1 done: certified", a["certified"], "edge", a["edge"], "cap", a["cap"], "seconds", round(a["seconds"]))
rc2 = 0
if not (b := load(f"stage2_{name}.json")):
    rc2 = step("stage2_exit.py", n, col, out="stage2.log"); say("stage 2 exit", rc2)
    quit_if_asked()
    b = load(f"stage2_{name}.json")
if not (v := load(f"validate_{name}.json")):
    say("validate exit", step("validate_exit.py", n, col, out="validate.log"))
    quit_if_asked()
    v = load(f"validate_{name}.json")
v = v or {}
cond = {"1 total": a["certified"] + a["edge"] + a["cap"] == a["total"] == 1 << n * n and a["chunks_done"] == a["nchunks"] == nchunks,
        "2 histogram": sum(a["log2_hist"].values()) == a["certified"],
        "3 cpu sample": v.get("sample_mismatches") == 0 and v["sample_checked"] == math.ceil(v["sample_size"] / 3)
        and (not MAIN or (v["sample_size"], v["sample_checked"]) == (68720, 22907)),
        "4 chunk maxima": v.get("chunk_maxima_mismatches") == 0 and v["chunk_maxima_checked"] == nchunks
        and v["maximum_is_largest_chunk_maximum"]}
top = [(a["max_transient"], a["argmax_cfg"])] + ([(b["max"]["transient"], b["max"]["cfg"])] if b and b["max"] else [])
res = {"valid": all(cond.values()), "conditions": cond, "total": a["total"], "max_transient": max(top)[0], "argmax_cfg": max(top)[1],
       "stage1": {q: a[q] for q in ("certified", "edge", "cap", "seconds", "max_transient", "argmax_cfg", "argmax_cells", "log2_hist")},
       "stage2": b, "stage2_exit": rc2, "unresolved_final": b["unresolved"] if b else a["edge"] + a["cap"], "validation": v, "code": hashes}
with open("final.tmp", "w") as f:
    json.dump(res, f, indent=1); f.flush(); os.fsync(f.fileno())
os.replace("final.tmp", "final.json")
say("ALL DONE valid", res["valid"], "unresolved_final", res["unresolved_final"])
