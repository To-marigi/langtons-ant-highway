"""Unattended driver for the main run of PREREG_box9_k7.md (sections 4 and 6).

usage: python run_box9_k7.py WORKDIR [m k]      (default 9 7; other values are for tests)
Order: stage 1 (ant_sparse.py, 64 chunks, unchanged code) -> stage 2 -> CPU cross-check -> validity.
Each step is skipped when its output exists, and stage 1 resumes from its checkpoint, so starting
the driver again after any interruption continues the run. A failed stage 1 is restarted up to 20
times. Windows is kept from sleeping while the driver runs.
"""
import ctypes, hashlib, json, math, msvcrt, os, re, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = {"ant_sparse.py": "963670319140837ce01bb263f9917361da9bc1d549b7bf7917f40e85d40d0163",
       "ant_cpu.py": "cb7bd273050d43cfbe857e2dada8d1b7056c6b373fe9de902f0cc0bf8f308601",
       "validate_sparse.py": "7fe110de081db74d1efef81943a789a47fd00674717045067e4a941ee58023e9"}
work = os.path.abspath(sys.argv[1]); m, k = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (9, 7)
os.makedirs(work, exist_ok=True); os.chdir(work)
lock = open("driver.lock", "a+"); lock.seek(0)
try:
    msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
except OSError:
    sys.exit("another driver is running in this folder")
log = open("driver.log", "a", encoding="utf-8")


def say(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), *a, file=log, flush=True)


def step(script, *args, out, **env):
    e = dict(os.environ, PYTHONPATH=".", PYTHONIOENCODING="utf-8", PYTHONWARNINGS="ignore", **env)
    with open(out, "a", encoding="utf-8") as f:
        return subprocess.run([sys.executable, "-P", script, *map(str, args)], env=e, stdin=subprocess.DEVNULL,
                              stdout=f, stderr=subprocess.STDOUT, creationflags=0x08000000).returncode


def complete(path):
    """True if the JSON file exists and is whole (ant_sparse.py does not write it atomically)."""
    try:
        json.load(open(path)); return True
    except (OSError, ValueError):
        return False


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


JOB = kill_children_with_me()
ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)  # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
for f in [*SHA, "stage2_unresolved.py"]:
    shutil.copyfile(os.path.join(HERE, f), f)
for f, h in SHA.items():
    if hashlib.sha256(open(f, "rb").read()).hexdigest() != h:
        say("STOP: hash differs", f); sys.exit(2)
one, two = f"sparse_m{m}_k{k}.json", f"stage2_m{m}_k{k}.json"
say("driver start", "pid", os.getpid(), "m", m, "k", k, "resuming" if os.path.exists(f"ckpt_sparse_m{m}_k{k}.npz") else "from chunk 0")
for attempt in range(21):
    if complete(one):
        break
    if attempt:
        say("restart", attempt); time.sleep(30)
    rc = step("ant_sparse.py", m, k, out="stage1.log", NCHUNKS="64")
    say("stage 1 exit", rc)
if not complete(one):
    say("STOP: stage 1 did not finish"); sys.exit(3)
a = json.load(open(one)); say("stage 1 done: edge", a["edge"], "cap", a["cap"], "seconds", round(a["seconds"]))
rc2 = 0
if not complete(two):
    rc2 = step("stage2_unresolved.py", m, k, out="stage2.log"); say("stage 2 exit", rc2)
if os.path.exists("validate.log"):
    os.replace("validate.log", "validate_previous.log")
rcv = step("validate_sparse.py", m, k, 2000, out="validate.log"); say("validate exit", rcv)
v = open("validate.log", encoding="utf-8").read()
g = re.search(r"checked (\d+) sampled configs, mismatches (\d+); argmax cpu=\((\d+),(-?\d+)\) gpu=(\d+)", v)
b = json.load(open(two)) if complete(two) else None
cond = {"1 total": a["certified"] + a["edge"] + a["cap"] == a["total"] == math.comb(m * m, k),
        "2 histogram": sum(a["log2_hist"].values()) == a["certified"],
        "3 cpu sample": bool(g) and rcv == 0 and int(g[1]) > 0 and int(g[2]) == 0,
        "4 cpu maximum": bool(g) and g[3] == "1" and g[4] == g[5]}
res = {"valid": all(cond.values()), "conditions": cond, "total": a["total"],
       "stage1": {q: a[q] for q in ("certified", "edge", "cap", "seconds", "max_transient", "argmax_rank", "argmax_cells", "log2_hist")},
       "stage2": b, "stage2_exit": rc2, "unresolved_final": b["unresolved"] if b else a["edge"] + a["cap"],
       "sample_checked": int(g[1]) if g else 0, "sample_mismatches": int(g[2]) if g else None}
json.dump(res, open("final.tmp", "w"), indent=1); os.replace("final.tmp", "final.json")
say("ALL DONE valid", res["valid"], "unresolved_final", res["unresolved_final"])
