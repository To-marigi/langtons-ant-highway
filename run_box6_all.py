"""Unattended driver for the main run of PREREG_box6_all.md (sections 4 and 6): all n exit columns, one after the other.

usage: python -P run_box6_all.py WORKDIR [n cap nchunks tail [first]]      (default 6 230000 1024 262144 box6_main; other values are for tests)
first: folder with the first run of column 0 (PREREG_box6_exit0.md), which the new run of that column must reproduce.
For every column: stage 1 (stage1_cap.py) -> stage 2 (stage2_exit.py) -> CPU cross-check (validate_exit.py) -> validity.
Then the table of longest delays (table_box6.py). A column that is not valid stops the run.
Finished steps are skipped and stage 1 resumes from its checkpoint, so starting the driver again after
any interruption continues the run. Stage 1 is restarted when it fails or when its log has been silent
for STALL seconds (it writes a line every minute); 5 failures in a row without a new chunk stop the
driver. Only one driver can run in a folder. Windows is kept from sleeping while the driver runs.
A file named STOP in WORKDIR (box6_all_ctl.ps1 stop) ends the run cleanly; the next start removes it.
"""
import ctypes, hashlib, json, math, msvcrt, os, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = {"ant_exit_fast.py": "8b52237a4bb691ae470bbe11c5a9f1ef92d0c8c650d47925ac4ef3305808d606",
       "ant_exit_cpu.py": "4ab0bec01c04df1cb358728e720697263e4ed620ea7560d2965962e47c6d650e",
       "ant_cpu.py": "ba89948116afce794f89ea79145a18d18eea90276a01160fcf6446e34d593468",
       "stage1_cap.py": "8453943002abf0ea93c8b80837b1889bc0db1bbd3a9b1f6754be44d83f92ed79",
       "stage2_exit.py": "9d7268c0ef24fba39c62baf6257add61d6a3d18366bf9ef7131de53cb09bb24a",
       "validate_exit.py": "2c98e36ea6892bbb40927c988765a044844c498b28cad75d05ce6625ca8e2565",
       "table_box6.py": "6ae67c8fa47795223e022fab0ef082234e5e4b808a85182c25dd7cb3b5dc7a93"}
MAIN = len(sys.argv) == 2
n, cap, nchunks, tail = (6, 230_000, 1024, 1 << 18) if MAIN else map(int, sys.argv[2:6])
first = [os.path.join(HERE, "box6_main")] if MAIN else [os.path.abspath(f) for f in sys.argv[6:7]]
if any(not os.path.exists(os.path.join(f, "final.json")) for f in first):
    sys.exit("the first run of column 0 is not there")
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


def chunks_done(name):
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
        say("stopped on request, chunks done", [chunks_done(f"n{n}_c{c}") for c in range(n)]); sys.exit(0)


JOB = kill_children_with_me()
ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)  # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
for f in SHA:
    if not os.path.exists(f):  # the code of the first start is kept for the whole run
        shutil.copyfile(os.path.join(HERE, f), f)
# hashes of the text with LF line ends, so that a checkout with CRLF gives the same values
for f, h in SHA.items():
    if hashlib.sha256(open(f, "rb").read().replace(b"\r\n", b"\n")).hexdigest() != h:
        say("STOP: hash differs", f); sys.exit(2)
say("driver start pid", os.getpid(), "n", n, "cap", cap, "chunks done", [chunks_done(f"n{n}_c{c}") for c in range(n)], "of", nchunks, "each")


def column(col):
    """All steps of one exit column; returns its summary with the validity conditions."""
    name = f"n{n}_c{col}"; fails = 0
    while not (a := load(f"exit_{name}.json")):
        before = chunks_done(name)
        rc = step("stage1_cap.py", n, col, nchunks, cap, out="stage1.log", watch=True)
        say("column", col, "stage 1 exit", rc, "chunks done", chunks_done(name))
        quit_if_asked()
        if load(f"exit_{name}.json"):
            continue
        fails = 1 if chunks_done(name) > before else fails + 1
        if fails >= 5:
            say("STOP: 5 failures without a new chunk"); sys.exit(3)
        time.sleep(min(30, STALL))
    if not (b := load(f"stage2_{name}.json")):
        say("column", col, "stage 2 exit", step("stage2_exit.py", n, col, out="stage2.log"))
        quit_if_asked()
        b = load(f"stage2_{name}.json") or {}
    if not (v := load(f"validate_{name}.json")):
        say("column", col, "validate exit", step("validate_exit.py", n, col, out="validate.log"))
        quit_if_asked()
        v = load(f"validate_{name}.json") or {}
    cond = {"1 total": a["certified"] + a["edge"] + a["cap"] == a["total"] == 1 << n * n and a["chunks_done"] == a["nchunks"] == nchunks and a["cap_steps"] == cap,
            "2 histogram": sum(a["log2_hist"].values()) == a["certified"],
            "3 cpu sample": v.get("sample_mismatches") == 0 and v["sample_checked"] == math.ceil(v["sample_size"] / 3)
            and (not MAIN or (v["sample_size"], v["sample_checked"]) == (68720, 22907)),
            "4 chunk maxima": v.get("chunk_maxima_mismatches") == 0 and v["chunk_maxima_checked"] == nchunks
            and v["maximum_is_largest_chunk_maximum"],
            "5 stage 2 complete": b.get("input") == a["edge"] + a["cap"] == a["n_unresolved"]}
    say("column", col, "valid", all(cond.values()), "certified", a["certified"], "edge", a["edge"], "cap", a["cap"],
        "after stage 2 unresolved", b.get("unresolved"), "seconds", round(a["seconds"]))
    return {"col": col, "valid": all(cond.values()), "conditions": cond, "unresolved": b.get("unresolved"),
            "stage1": {q: a[q] for q in ("certified", "edge", "cap", "seconds", "max_transient", "argmax_cfg", "log2_hist")},
            "stage2": b, "validation": v}


columns = []
for col in range(n):
    columns.append(column(col))
    if not columns[-1]["valid"]:
        say("STOP: column", col, "is not valid", json.dumps(columns[-1]["conditions"])); sys.exit(5)
if not (t := load(f"table_n{n}.json")):
    say("table exit", step("table_box6.py", n, cap, tail, *first, out="table.log"))
    quit_if_asked()
    if not (t := load(f"table_n{n}.json")):
        say("STOP: no table, see table.log"); sys.exit(6)
unresolved = sum(c["unresolved"] for c in columns)
res = {"valid_1": t["valid_1"], "valid_2": t["valid_2"], "unresolved_final": unresolved, "columns": columns, "table": t, "code": SHA}
with open("final.tmp", "w") as f:
    json.dump(res, f, indent=1); f.flush(); os.fsync(f.fileno())
os.replace("final.tmp", "final.json")
say("ALL DONE valid for question 1", res["valid_1"], "for question 2", res["valid_2"], "unresolved_final", unresolved)
