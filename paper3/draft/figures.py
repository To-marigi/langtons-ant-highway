"""Figures for paper3, drawn only from saved result files (no simulation). Same style as paper2/figures.py.

  fig1_reach     §2    paper3/exit_analysis.json (E2, s5 and k6s), paper3/explore_break_4242.json (sparse boxes)
  fig2_exit      §3.1  paper3/explore_break_survival.log (sparse boxes, life table of highways that reached 114)
  fig3_colour    §6    paper3/p3_color_m2_analysis.log (board-wide), paper3/p3_checks.log (path, exploratory),
                       paper3/p3cc80_results.json (path, preregistered confirmation)

Each block asserts that the plotted data reproduce numbers stated in the paper.
Usage (from anywhere): python paper3/draft/figures.py   -> paper3/draft/figures/fig*.pdf and fig*.png
"""
import json
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P3 = os.path.dirname(HERE)
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)

C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix",
    "font.size": 8.5, "axes.labelsize": 8.5, "axes.titlesize": 8.5, "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.4, "lines.markersize": 4,
    "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42,
})
W = 6.3  # inches, text width


def load(name):
    with open(os.path.join(P3, name), encoding="utf-8") as f:
        return json.load(f)


def text(name):
    with open(os.path.join(P3, name), encoding="utf-8") as f:
        return f.read()


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def close(a, b, tol):
    assert abs(a - b) <= tol, (a, b)


# ---------------------------------------------------------------- fig 1: reaching 114 is not capture
def fig1():
    e = load("exit_analysis.json"); sp = load("explore_break_4242.json")
    MIN_N = 50  # bins with fewer highways that reached 114 are not drawn
    X0, XMAX = 300.0, 1.0e5  # drawing limits: the first bins start at 0, the last sparse bin is open-ended
    fig, ax = plt.subplots(figsize=(W * 0.62, 2.7))

    def bins(d):
        for k, v in d.items():
            lo, hi = (float(x) for x in k.split("-"))
            yield max(lo, X0), min(hi, XMAX), v

    series = []
    for pop, col, lab in (("s5", C1, "5×5 (s5), own old debris"), ("k6s", C2, "11×11, six black (k6s), all causes")):
        E2 = e[pop]["E2"]
        pts = [(lo, hi, v["not_captured"] / v["reached114"]) for lo, hi, v in bins(E2["by_A_birth"]) if v["reached114"] >= MIN_N]
        series.append((pts, col, "-", lab))
    pts_all = [(lo, hi, v["not_captured"] / v["reached114"]) for lo, hi, v in bins(sp["by_A_birth"])]
    pts_deb = [(lo, hi, v["visited"] / v["reached114"]) for lo, hi, v in bins(sp["by_A_birth"])]
    series.append((pts_all, C3, "-", "sparse 401×401, all causes"))
    series.append((pts_deb, C3, "--", "sparse 401×401, own old debris"))
    for pts, col, ls, lab in series:
        for i, (lo, hi, y) in enumerate(pts):
            ax.plot([lo, hi], [y, y], color=col, ls=ls, lw=1.8, label=lab if i == 0 else None, solid_capstyle="butt")
            ax.plot([np.sqrt(lo * hi)], [y], "o", color=col, ms=3)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(X0, XMAX); ax.set_ylim(3e-4, 1.5)
    ax.set_xlabel("explored area at the birth of the run, $A_\\mathrm{birth}$ (cells)")
    ax.set_ylabel("share of runs that reached 114\nbut were not captured")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=2)
    save(fig, "fig1_reach")
    # checks against the paper (Section 2)
    s5 = e["s5"]["E2"]; k6 = e["k6s"]["E2"]
    assert (s5["not_captured"], s5["reached114"]) == (440, 199800) and s5["break_class"]["visited"] == 440
    assert (k6["not_captured"], k6["reached114"]) == (138, 49943) and k6["break_class"]["visited"] == 133
    n = sp["n"]; bc = sp["break_class"]
    assert (n["reached114"], n["captures_among"], n["not_captured"]) == (41965, 1888, 40077)
    assert (bc["untouched_initial_black"], bc["visited_before"]) == (35194, 4883)
    shares = [round(100 * v["not_captured"] / v["reached114"], 2) for v in s5["by_A_birth"].values()][:4]
    assert shares == [0.06, 0.68, 1.85, 2.53], shares


# ---------------------------------------------------------------- fig 2: the exit stage on sparse boxes
def life_tables():
    T = {}; name = None
    for line in text("explore_break_survival.log").splitlines():
        s = line.strip()
        if s == "all" or s.startswith("A_birth ["):
            name = s; T[name] = []; continue
        m = re.match(r"\[\s*(\d+),\s*(\d+)\)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", s)
        if m and name:
            T[name].append(tuple(float(x) for x in m.groups()))
    return T


def per_period(h, lo, hi):
    """Hazard per 104 steps, assuming a constant hazard inside the length bin [lo, hi)."""
    return 1.0 - (1.0 - h) ** (104.0 / (hi - lo))


def fig2():
    T = life_tables()
    allr = T["all"]; assert len(allr) == 8 and allr[0][2] == 41965
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.5))
    # (a) survival
    xs = [114] + [r[1] for r in allr]; ys = [1.0] + [r[5] for r in allr]
    a.plot(xs, ys, "o-", color=INK, ms=3)
    a.set_xlabel("length of the run"); a.set_ylabel("share still on the highway")
    a.set_ylim(0, 1.02); a.set_xlim(0, 2050)
    a.set_title("(a) survival after length 114, all sparse boxes", loc="left")
    # (b) hazards by cause, per highway period
    def steps(ax, rows, idx, col, ls, lab):
        for i, r in enumerate(rows):
            y = per_period(r[idx], r[0], r[1])
            ax.plot([r[0], r[1]], [y, y], color=col, ls=ls, lw=1.8, label=lab if i == 0 else None, solid_capstyle="butt")
    for key, ls, g in (("A_birth [0,8000)", ":", "$A_\\mathrm{birth}<8{,}000$"), ("all", "-", "all"),
                       ("A_birth [32000,1000000000)", "--", "$A_\\mathrm{birth}\\geq 32{,}000$")):
        steps(b, T[key], 3, C1, ls, f"initial black, {g}")
        steps(b, T[key], 4, C2, ls, f"own old debris, {g}")
    b.set_xlabel("length of the run"); b.set_ylabel("breaks per 104 steps")
    b.set_xlim(0, 2050); b.set_ylim(0, 0.23)
    b.set_title("(b) hazard by cause", loc="left")
    b.legend(loc="upper center", bbox_to_anchor=(-0.1, -0.22), ncol=3, fontsize=7)
    for ax in (a, b):
        ax.axvline(114 + 104, color=INK2, lw=0.6, ls=(0, (2, 2)))
    save(fig, "fig2_exit")
    # checks against the paper (Section 3.1)
    hb = [r[3] for r in allr[:4]]; assert min(hb) == 0.186 and max(hb) == 0.192
    assert [r[4] for r in allr[:3]] == [0.068, 0.023, 0.018]
    assert T["A_birth [0,8000)"][0][4] == 0.058 and T["A_birth [32000,1000000000)"][0][4] == 0.074
    lo8 = [per_period(r[3], r[0], r[1]) for r in T["A_birth [0,8000)"][4:]]
    assert 0.19 <= min(lo8) and max(lo8) <= 0.21, lo8                      # A_birth < 8,000: 0.19-0.21 in the longer bins
    hi32 = [round(per_period(r[3], r[0], r[1]), 2) for r in T["A_birth [32000,1000000000)"][4:]]
    assert hi32 == [0.15, 0.13, 0.09, 0.04], hi32                           # A_birth >= 32,000 falls from length 530 on
    deb = [per_period(r[4], r[0], r[1]) for r in allr[4:]]; assert max(deb) < 0.011, deb


# ---------------------------------------------------------------- fig 3: board-wide against along the path
def fig3():
    t = text("p3_color_m2_analysis.log")
    blocks = {}
    for name in ("run boards", "capture boards"):
        i = t.index(f"== {name}"); seg = t[i:].split("\n\n")[0]
        rows = re.findall(r"\(\s*(-?\d),\s*(-?\d)\)\s+([+-][\d.]+) \[([+-][\d.]+),([+-][\d.]+)\]\s+([+-][\d.]+) \[([+-][\d.]+),([+-][\d.]+)\]", seg)
        blocks[name] = [((int(r[0]), int(r[1])), [float(x) for x in r[2:]]) for r in rows]
        assert len(blocks[name]) == 8
    ck = text("p3_checks.log")
    m = re.search(r"lag 1: same ([+-][\d.]+) .*?diff ([+-][\d.]+)", ck)
    ex_same, ex_diff = float(m.group(1)), float(m.group(2))
    cc = load("p3cc80_results.json")["estimates"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.5), gridspec_kw={"width_ratios": [2.2, 1]}, sharey=True)
    offs = [o for o, _ in blocks["run boards"]]; x = np.arange(len(offs))
    for k, (name, mk) in enumerate((("run boards", "o"), ("capture boards", "s"))):
        v = np.array([r for _, r in blocks[name]])
        dx = -0.12 + 0.24 * k
        a.errorbar(x + dx - 0.04, v[:, 0], yerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], fmt=mk, color=C1, ms=3.2, lw=0.8,
                   mfc=C1 if k == 0 else "white", label=f"same pass, {name}")
        a.errorbar(x + dx + 0.04, v[:, 3], yerr=[v[:, 3] - v[:, 4], v[:, 5] - v[:, 3]], fmt=mk, color=C2, ms=3.2, lw=0.8,
                   mfc=C2 if k == 0 else "white", label=f"different passes, {name}")
    a.set_xticks(x); a.set_xticklabels([f"({p},{q})" for p, q in offs])
    a.set_xlabel("board offset Δ between the two cells")
    a.set_ylabel("colour correlation")
    a.axhline(0, color=INK2, lw=0.6)
    a.set_title("(a) all pairs on the board (residual correlation)", loc="left")
    a.legend(loc="upper right", fontsize=6.5, ncol=2)
    # (b) along the path, lag 1
    ps, pd = cc["phi_same"], cc["phi_diff"]
    b.errorbar([0.1], [ps["est"]], yerr=[[ps["est"] - ps["lo"]], [ps["hi"] - ps["est"]]], fmt="o", color=C1, ms=4, lw=0.8)
    b.errorbar([1.1], [pd["est"]], yerr=[[pd["est"] - pd["lo"]], [pd["hi"] - pd["est"]]], fmt="o", color=C2, ms=4, lw=0.8)
    b.plot([-0.1], [ex_same], "D", color=C1, mfc="white", ms=3.5)
    b.plot([0.9], [ex_diff], "D", color=C2, mfc="white", ms=3.5)
    b.plot([], [], "o", color=INK2, ms=4, label="confirmation (preregistered)")
    b.plot([], [], "D", color=INK2, mfc="white", ms=3.5, label="exploratory sample")
    b.set_xticks([0, 1]); b.set_xticklabels(["same pass", "different\npasses"])
    b.set_xlim(-0.6, 1.6); b.axhline(0, color=INK2, lw=0.6)
    b.set_title("(b) adjacent cells on the path, φ", loc="left")
    b.legend(loc="center", fontsize=6.5)
    a.set_ylim(-0.035, 0.155)
    save(fig, "fig3_colour")
    # checks against the paper (Section 6)
    rb = dict(blocks["run boards"]); cb = dict(blocks["capture boards"])
    assert rb[(1, 0)][0] == 0.0465 and cb[(1, 0)][0] == 0.0503
    assert max(abs(r[i]) for r in rb.values() for i in (0, 3)) <= 0.047
    assert (ex_same, ex_diff) == (0.130, -0.009)
    close(ps["est"], 0.128, 5e-4); close(pd["est"], -0.015, 5e-4)


if __name__ == "__main__":
    fig1(); fig2(); fig3()
