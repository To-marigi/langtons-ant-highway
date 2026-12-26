"""Unattended driver of the all-places census: ant on any cell of an m x m box, k black cells, k = K1, ..., K2 in turn.

usage: python -P run_place.py WORKDIR m K1 K2            (m = 13, or m = 11 for the tests of phase B)
For every k: stage 1 (place_gpu.py) -> stage 2 and CPU cross-check (place_cpu.py) -> validity. The run halts at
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
       "place_gpu.py": "ea8f47ec28f1aa1b67d2024b5eba12d999b3b5a48b68141e91735cc5a91eb319",
       "place_cpu.py": "82f42fd93e1b7b53691b01d302d0114e3c17f7c070ef539f21959521295464ea"}
# The finished censuses with the ant in the centre, published in this repository: folder, hash of gpu_m{m}_k{k}.json for k = 0, 1, ...
CENTRE = {13: ("box13_k6", [
    "872df7a4ce9b5de4a0f672cce09259da732c8481ebb9be614733ae02c535c697",
    "881cf18b43f6103a4055bb011ca5ca1c92a4752f7f6e283e7c6f1a88649617fe",
    "e2884b7754988f2d9ef073e5d508a2155b0c3613bfae903d51698371c3c7927b",
    "bd28e3e798e70c0548823d2619daf56350ae19781ca6cc36f948d69d2dd63d31",
    "2ddfeca71a4f7b478aaf16a1ad8279f1523957d8aa3cbd27605168ef3e399992",
    "37b32424327f152f24e9dce9fe2c22efc3231c5f8f129db7e5051ea22119bae2",
    "dd83c7b3da7fbd499b993af8a27609760cfde2a0d9f6d0f8bf02025dc43d1797",
    ]), 11: ("box11_k7", [
    "7e117e58c3fd0deb15a600fbb4ef22efd67b27ce2ef969f470cd08dbc585e742",
    "c3a18dc5ba2e1c55507137e810fb98d1013897bb8ac85fda459940c5ec028109",
    "dd0163fd8a5064162a0de1487902fd7ca7d647508facc9a85580a1ebee80702c",
    "5b756d019eb8e3d7928c53317ae7a39e33660850c1a1d8279c64df0428df1c1a",
    "f010aac8d0a9dd9d51dff35711d1a737c34dbbaf88d7beaff03cd85c40c24738",
    "26ddb5e7f1907217ad826859b3b131dcf100ba8f92da566cb64c2eea8c97b9cc",
    ])}
# Published by others (as s - 103 = T + 1): the slowest known start that stands in the box, and the longest of all starts whose black
# cells are at most m - 1 cells from the ant. k = 3: Qunxing (Mutsu-Saki-841/Langton-Highway, volume-ii/triples/peaks/entry.txt);
# k = 4: Oliver Boersma (langtons-ant-4x4, near/), who computed up to 10 cells, so there is no upper value for the box of 13.
OTHERS = {(11, 3): (237886, 237886), (11, 4): (285907, 353830), (13, 3): (237886, 271004), (13, 4): (285907, 1 << 62)}
CAP, SLOW, STALL = 2_000_000, 1 << 18, 300
m, K1, K2 = map(int, sys.argv[2:5]); assert m in CENTRE and 0 <= K1 <= K2 < len(CENTRE[m][1])
if "TEST_CAP" in os.environ or "TEST_SLOW" in os.environ:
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
for k in range(K1, K2 + 1):
    f = f"centre_m{m}_k{k}.json"; SHA[f] = CENTRE[m][1][k]
    if not os.path.exists(f):
        shutil.copyfile(os.path.join(HERE, CENTRE[m][0], f"gpu_m{m}_k{k}.json"), f)
# hashes of the text with LF line ends, so that a checkout with CRLF gives the same values
for f, h in SHA.items():
    if hashlib.sha256(open(f, "rb").read().replace(b"\r\n", b"\n")).hexdigest() != h:
        say("STOP: hash differs", f); sys.exit(2)
say("driver start pid", os.getpid(), "box", m, "k", K1, "to", K2)


def placed(w, h, k):
    """Ant and k black cells in a w x h box, every place of the ant."""
    return w * h * math.comb(w * h, k)


def census(k):
    """All steps for one k."""
    name = f"m{m}_k{k}"; fails = 0
    total = placed(m, m, k) - 2 * placed(m - 1, m, k) + placed(m - 1, m - 1, k)  # touches the west side and the north side
    chunks = -(-total >> 26); every = max(1, total // 50_000)
    while not (a := load(f"gpu_{name}.json")):
        before = chunks_done(k)
        rc = step("place_gpu.py", m, k, out="stage1.log", watch=True)
        say("k", k, "stage 1 exit", rc, "chunks done", chunks_done(k), "of", chunks)
        quit_if_asked()
        if load(f"gpu_{name}.json"):
            continue
        fails = 1 if chunks_done(k) > before else fails + 1
        if fails >= 5:
            say("STOP: 5 failures without a new chunk"); sys.exit(3)
        time.sleep(30)
    if not (v := load(f"cpu_{name}.json")):
        say("k", k, "stage 2 and check exit", step("place_cpu.py", m, k, out="cpu.log"))
        quit_if_asked()
        v = load(f"cpu_{name}.json") or {}
    top = v.get("max_transient", -1); c = load(f"centre_{name}.json"); late = {b: n for b, n in a["log2_hist"].items() if 1 << int(b) >= SLOW}
    cond = {"1 total": a["certified"] + a["edge"] + a["cap"] == a["total"] == total and a["chunks"] == chunks and a["cap_steps"] == CAP,
            "2 histogram": sum(a["log2_hist"].values()) == a["certified"],
            "3 stage 2 complete": v.get("stage2_input") == a["edge"] + a["cap"] == a["n_undecided"],
            "4 cpu sample": v.get("sample_mismatches") == 0 and v["sample"] == (total - 1) // every + 1
            and v["sample_compared"] + v["sample_not_computed"] == v["sample"] and v["sample_not_computed"] <= a["n_undecided"],
            "5 chunk maxima": v.get("chunk_maxima_mismatches") == 0 and v["chunk_maxima"] == chunks,
            "6 slow starts": a["slow_from"] == SLOW and a["n_slow"] == len(a["slow"]) == v.get("slow_compared") and v["slow_mismatches"] == 0
            and v["slow_hist"] == late,
            "7 centre": c["certified"] == c["total"] == math.comb(m * m, k) and v.get("centre_hist") == c["log2_hist"] and top >= c["max_transient"]
            and v["places"][m * m // 2][0] == (c["max_transient"] if c["max_transient"] >= SLOW else -1),
            "8 published by others": OTHERS.get((m, k), (0, 1 << 62))[0] <= top <= OTHERS.get((m, k), (0, 1 << 62))[1]}
    r = {"k": k, "total": total, "valid": all(cond.values()), "unresolved": len(v.get("unresolved", [None])), "conditions": cond, "stage1": a, "cpu": v}
    say("k", k, "valid", r["valid"], "certified", a["certified"], "edge", a["edge"], "cap", a["cap"], "unresolved", r["unresolved"],
        "max transient", top, "seconds", round(a["seconds"]))
    return r


runs = []; halted = None
for k in range(K1, K2 + 1):
    r = census(k); runs.append(r)
    if not r["valid"] or r["unresolved"]:
        halted = k; break
longest = max(r["cpu"].get("max_transient", -1) for r in runs); places = []  # for every cell of the box: longest listed transient, how many attain it
for p in range(m * m):
    q = [r["cpu"]["places"][p] for r in runs if "places" in r["cpu"]]; t = max((t for t, _ in q), default=-1); places.append([t, sum(n for s, n in q if s == t)])
res = {"m": m, "K1": K1, "K2": K2, "valid": all(r["valid"] for r in runs), "halted_at_k": halted, "total": sum(r["total"] for r in runs),
       "unresolved": sum(r["unresolved"] for r in runs), "max_transient": longest, "places": places, "runs": runs, "code": SHA}
with open("final.tmp", "w") as f:
    json.dump(res, f, indent=1); f.flush(); os.fsync(f.fileno())
os.replace("final.tmp", "final.json")
say("ALL DONE" if halted is None else "HALTED", "valid", res["valid"], "unresolved", res["unresolved"], "total", res["total"], "max transient", longest)
sys.exit(0 if halted is None else 5)
