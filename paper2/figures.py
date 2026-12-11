"""Figures for paper2, drawn only from saved result files (no simulation).

  fig1_kexit      §3   attempts_analysis.json  (geometry/success_rate_by_kexit)
  fig2_frailty    §4.1 frailty_test.json       (interval hazards and fits, a0 = 1000 and 1600)
  fig3_direction  §4.8 paper2/figdata/direction.json
  fig4_bridge     §5   paper2/figdata/bridge.json
  fig5_density    §6   paper2/figdata/density.json, density_results.jsonl (CIs)
  fig6_renewal    §8   paper2/figdata/renewal.json, renewal_results.jsonl (check)

Each block asserts that the plotted data reproduce numbers stated in the paper.
Usage: python paper2/figures.py   -> paper2/figures/fig*.pdf and fig*.png
"""
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "paper2", "figures")
os.makedirs(OUT, exist_ok=True)

# Reference categorical palette, first three slots (validated all-pairs, light mode).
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


def load(p):
    with open(os.path.join(ROOT, p), encoding="utf-8") as f:
        return json.load(f)


def jsonl(p):
    with open(os.path.join(ROOT, p), encoding="utf-8") as f:
        return [json.loads(l) for l in f if l.strip()]


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".png"), bbox_inches="tight", dpi=200)
    plt.close(fig)
    print("wrote", name)


def wilson(s, n, z=1.96):
    p = s / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def fig1():
    g = load("attempts_analysis.json")["geometry"]
    rows = g["success_rate_by_kexit"]  # [lo, hi, successes, failures, rate]
    assert g["highway_type_failed"] == 459
    want = [0.999, 0.936, 0.593, 0.33]
    labels, p, lo, hi = [], [], [], []
    for (a, b, s, f, r), w in zip(rows, want):
        assert round(r, 3 if w != 0.33 else 2) == w, (r, w)
        n = s + f
        l, h = wilson(s, n)
        labels.append(f"{a}–{b}\n(n = {n:,})")
        p.append(r); lo.append(r - l); hi.append(h - r)
    fig, ax = plt.subplots(figsize=(W * 0.55, 2.3))
    x = np.arange(len(rows))
    ax.errorbar(x, p, yerr=[lo, hi], fmt="o", color=C1, ecolor=C1, elinewidth=1, capsize=3, ms=5)
    ax.set_xticks(x, labels)
    ax.set_xlabel("exit distance $k_{\\rm exit}$ (highway periods)")
    ax.set_ylabel("success probability")
    ax.set_ylim(0, 1.05)
    ax.grid(axis="x", visible=False)
    save(fig, "fig1_kexit")


def fig2():
    d = load("frailty_test.json")
    fig, axes = plt.subplots(1, 2, figsize=(W, 2.4), sharey=True)
    for ax, a0 in zip(axes, ("1000", "1600")):
        bins = d[a0]["bins"]
        mid = [0.5 * (b["bin"][0] + b["bin"][1]) for b in bins]
        obs = [b["obs"] for b in bins]
        se = [b["se"] for b in bins]
        ax.errorbar(mid, obs, yerr=[1.96 * s for s in se], fmt="o", color=INK, ecolor=INK2, elinewidth=1,
                    capsize=2, label="observed (95 % CI)", zorder=3)
        ax.plot(mid, [b["exp"] for b in bins], color=INK2, ls=":", label="exponential")
        ax.plot(mid, [b["gamma"] for b in bins], color=C1, label="gamma frailty")
        ax.plot(mid, [b["weibull"] for b in bins], color=C2, ls="--", label="Weibull")
        ax.set_title(f"$a_0$ = {int(a0):,}  (n = {d[a0]['n']:,})")
        ax.set_xlabel("explored cells $A$")
    if True:  # the paper quotes these at a0 = 1000
        b = d["1000"]["bins"]
        assert [x["obs"] for x in b] == [1.516, 1.482, 1.43, 1.404, 1.322, 1.324, 1.203]
        assert b[0]["gamma"] == 1.509 and b[-1]["gamma"] == 1.184 and abs(b[-1]["weibull"] - 1.36) < 1e-9
        assert d["1000"]["n"] == 35140 and d["1600"]["n"] == 14293
    axes[0].set_ylabel("hazard per $10^3$ new cells")
    axes[0].legend(loc="lower left")
    save(fig, "fig2_frailty")


def fig3():
    d = load("paper2/figdata/direction.json")
    b = d["by_A"]
    A = np.array(b["A_median"])
    fig, axes = plt.subplots(1, 3, figsize=(W, 2.3), gridspec_kw={"width_ratios": [1, 1, 1.15]})
    ax = axes[0]
    q, ql, qh = map(np.array, (b["q"], b["q_lo"], b["q_hi"]))
    ax.fill_between(A, ql, qh, color=C1, alpha=0.2, lw=0)
    ax.plot(A, q, "o-", color=C1, ms=3)
    ax.axvspan(1000, 6000, color=GRID, alpha=0.35, lw=0)
    ax.set_xscale("log"); ax.set_xlabel("$A_{\\rm birth}$ (median of bin)"); ax.set_ylabel("inward share")
    ax.set_title("(a) share of inward runs")
    ax = axes[1]
    for key, col, lab in (("s_out", C1, "outward"), ("s_in", C2, "inward")):
        y, yl, yh = map(np.array, (b[key], b[key + "_lo"], b[key + "_hi"]))
        ax.fill_between(A, yl, yh, color=col, alpha=0.2, lw=0)
        ax.plot(A, y, "o-", color=col, ms=3, label=lab)
    ax.axvspan(1000, 6000, color=GRID, alpha=0.35, lw=0)
    ax.set_xscale("log"); ax.set_xlabel("$A_{\\rm birth}$ (median of bin)"); ax.set_ylabel("success to length 114")
    ax.set_ylim(0, 0.42); ax.legend(loc="center right"); ax.set_title("(b) success by direction")
    ax = axes[2]
    f = d["by_forward_decile"]
    e = f["edges"]
    x = np.arange(len(f["rows"]))
    so = [r["s_out"] for r in f["rows"]]
    si = [r["s_in"] for r in f["rows"]]
    ax.plot(x - 0.08, so, "o", color=C1, label="outward")
    ax.plot(x + 0.08, si, "s", color=C2, label="inward")
    cells = [round(v * 225) for v in e]  # forward box has 225 cells; edges are unique deciles
    assert cells == [1, 2, 4, 18, 106, 225], cells
    lab = [f"{cells[i]}" if cells[i + 1] - 1 == cells[i] else f"{cells[i]}–{cells[i + 1] - (0 if i == len(x) - 1 else 1)}"
           for i in range(len(x))]
    ax.set_xticks(x, lab)
    ax.set_xlabel("visited cells (of 225) in the box ahead")
    ax.set_ylabel("success to length 114"); ax.set_ylim(0, 0.7); ax.legend(loc="upper right")
    ax.set_title("(c) by debris ahead, 1,000 ≤ $A$ < 6,000")
    ax.grid(axis="x", visible=False)
    # checks against §4.8: inward share 0.086 at 1000-1500, matched / raw gap
    i = b["edges"].index(1000)
    assert round(b["q"][i], 3) == 0.086
    assert round(d["raw_difference"], 3) == 0.315 and round(d["matched_difference"], 3) == 0.028
    fig.tight_layout(w_pad=1.0)
    save(fig, "fig3_direction")


def local_slope(t, a, half=0.5):
    """Slope of ln A on ln t over a sliding window of one decade (t/10^half .. t*10^half)."""
    t, a = np.asarray(t, float), np.asarray(a, float)
    xs, ys = [], []
    for c in t:
        m = (t >= c / 10 ** half) & (t <= c * 10 ** half)
        if c / 10 ** half >= t[0] and c * 10 ** half <= t[-1] * 1.0001 and m.sum() >= 4:
            xs.append(c); ys.append(np.polyfit(np.log(t[m]), np.log(a[m]), 1)[0])
    return np.array(xs), np.array(ys)


def fit(t, a, lo=1e3, hi=1e5):
    t, a = np.asarray(t, float), np.asarray(a, float)
    m = (t >= lo) & (t <= hi)
    return np.polyfit(np.log(t[m]), np.log(a[m]), 1)[0]


def fig4():
    d = load("paper2/figdata/bridge.json")
    t = np.array(d["t"], float)
    fig, axes = plt.subplots(1, 2, figsize=(W, 2.4))
    series = (("r=1/8", C1, "$q$ = 1/9"), ("r=1/3", C2, "$q$ = 1/4"), ("r=1", C3, "$q$ = 1/2"))
    table = {"r=1/8": [0.762, 0.837, 0.859, 0.867], "r=1/3": [0.796, 0.878, 0.901, 0.914], "r=1": [0.821, 0.893, 0.915, 0.929]}
    for key, col, lab in series:
        s = d[key]
        g = fit(t, s["A_mean"])
        assert abs(g - s["gamma_1e3_1e5"]) < 5e-4, (key, g)
        dec = [round(fit(t, s["A_mean"], 10 ** k, 10 ** (k + 1)), 3) for k in range(1, 5)]
        assert dec == table[key], (key, dec)
        axes[0].plot(t, s["A_mean"], color=col, label=f"{lab} ($\\hat\\gamma$ = {s['gamma_1e3_1e5']:.3f})")
        x, y = local_slope(t, s["A_mean"])
        axes[1].plot(x, y, color=col, label=lab)
    c = d["r=0 (control)"]["A_mean"]
    axes[0].plot(t, c, color=INK2, ls=":", label="all white (control)")
    dec = [round(fit(t, c, 10 ** k, 10 ** (k + 1)), 3) for k in range(1, 4)]
    assert dec == [0.712, 0.739, 0.76], dec
    m0 = t < 9e3
    x, y = local_slope(t[m0], np.asarray(c)[m0])
    axes[1].plot(x, y, color=INK2, ls=":", label="all white, before highway")
    axes[1].axhline(7 / 8, color=INK, lw=0.8, ls="--")
    axes[1].text(38, 7 / 8 + 0.007, "7/8", color=INK, fontsize=7.5)
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_xlabel("steps $t$"); axes[0].set_ylabel("mean visited cells $\\langle A(t)\\rangle$")
    axes[0].legend(loc="upper left"); axes[0].set_title("(a) growth of the visited set")
    axes[1].set_xscale("log"); axes[1].set_xlabel("steps $t$")
    axes[1].set_ylabel("local slope d ln⟨A⟩ / d ln t")
    axes[1].legend(loc="lower right", ncol=2); axes[1].set_ylim(0.5, 1.0); axes[1].set_title("(b) local slope over a one-decade window")
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig4_bridge")


def fig5():
    d = load("paper2/figdata/density.json")
    R = {r["q"]: r for r in jsonl("density_results.jsonl") if r["q"] != "control"}
    qs = [0.003, 0.01, 0.03, 0.1, 0.25, 0.5]
    gc = [R[q]["gamma_c"] for q in qs]
    gr = [R[q]["gamma_realtime"] for q in qs]
    assert [round(x, 3) for x in gc] == [0.847, 0.816, 0.801, 0.856, 0.908, 0.922], gc
    assert [round(x, 3) for x in gr] == [0.886, 0.828, 0.802, 0.856, 0.908, 0.922], gr
    for q in qs:
        assert abs(d[str(q)]["gamma_c"] - R[q]["gamma_c"]) < 1e-9
    ecl = [[g - R[q]["gamma_c_CI95"][0] for g, q in zip(gc, qs)], [R[q]["gamma_c_CI95"][1] - g for g, q in zip(gc, qs)]]
    fig, ax = plt.subplots(figsize=(W * 0.6, 2.5))
    ax.plot(qs, gr, "s--", color=C2, mfc="white", label="real time $t$", lw=1)
    ax.errorbar(qs, gc, yerr=ecl, fmt="o-", color=C1, capsize=2, label="chaos clock $\\tau$ (95 % CI)")
    gw = d["control"]["gamma_white"]
    ax.axhline(gw, color=INK2, ls=":", lw=1)
    ax.text(0.0032, gw + 0.004, f"all white, before the highway: {gw:.3f}", color=INK2, fontsize=7.5)
    ax.axhline(7 / 8, color=INK, ls="--", lw=0.8)
    ax.text(0.035, 7 / 8 + 0.004, "7/8", color=INK, fontsize=7.5)
    ax.set_xscale("log"); ax.set_xlabel("background density $q$")
    ax.set_ylabel("growth exponent on $[10^3, 10^5]$"); ax.set_ylim(0.72, 0.96)
    ax.legend(loc="upper center")
    save(fig, "fig5_density")


def fig6():
    d = load("paper2/figdata/renewal.json")
    R = {r["q"]: r for r in jsonl("renewal_results.jsonl")}
    tau = np.array(d["grid"], float)
    win = (tau >= 1e3) & (tau <= 1e5)
    qs = [0.001, 0.002, 0.003]
    fig, axes = plt.subplots(1, 3, figsize=(W, 2.3), sharey=True)
    for ax, q in zip(axes, qs):
        s = d[str(q)]
        A = np.array(s["Ac_mean"], float)
        for key, col, ls, lab in (("Mcont", INK2, ":", "$M_{\\rm cont}$"), ("M0", C2, "--", "$M_0$"), ("M1", C1, "-", "$M_1$ (judged)")):
            dev = np.log(np.array(s[key], float)) - np.log(A)
            mx = float(np.abs(dev[win]).max())
            assert abs(mx - R[q]["maxabsdev_" + key]) < 6e-4, (q, key, mx, R[q]["maxabsdev_" + key])
            ax.plot(tau[win], dev[win], color=col, ls=ls, label=lab)
        ax.axhspan(-0.05, 0.05, color=C3, alpha=0.15, lw=0)
        ax.axhline(0, color=INK, lw=0.6)
        ax.set_xscale("log"); ax.set_xlim(1e3, 1e5); ax.set_ylim(-0.25, 0.25)
        ax.set_title(f"$q$ = {q}  (max |dev| of $M_1$: {R[q]['maxabsdev_M1']:.3f})")
        ax.set_xlabel("chaos steps $\\tau$")
    axes[0].set_ylabel("ln(model / measured ⟨$A_c$⟩)")
    axes[0].legend(loc="lower left")
    fig.tight_layout(w_pad=0.8)
    save(fig, "fig6_renewal")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, fig5, fig6):
        f()
