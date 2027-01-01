"""Figures 1–4 (Chapter 9, "The Mathematics of the Chain").

Run:  python3 figures.py          -> ../figures/fig1-psim.png ... fig4-uncertainty.png

Figures 1–3 are computed directly from model.py and uncertainty.py.
Figure 4: the right panel reads the saved results in uncertainty-results.json
(produced by `python3 uncertainty.py`; the sensitivity sweeps are not re-run
here). The left panel redraws the two 1,000,000-sample histograms with
uncertainty.sample() and the same seed as uncertainty.run() (seed=2026).

Figures are sized for print at 80–100% of text width; smallest text 10 pt.
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from model import p_simulated, max_depth, reach_prob
from uncertainty import p_lower_chain, sample

OUT = os.path.join(HERE, "..", "figures")
RESULTS = os.path.join(HERE, "uncertainty-results.json")


def num(v, _=None):
    return f"{v:g}".replace("-", "−")


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=200)
    plt.close(fig)


def style(base=10.5, title=11):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": base,
                         "axes.titlesize": title, "legend.fontsize": 10,
                         "xtick.labelsize": 10, "ytick.labelsize": 10})


def fig1():
    """Sublayer fraction heat map: m and f, alpha=1, kappa=1, R0/Rmin=1e20."""
    style()
    ms = np.logspace(-2, 2, 200); fs = np.linspace(0.01, 0.99, 200)
    Z = np.array([[p_simulated(m, f, 1.0, max_depth(f, 1e20)) for m in ms] for f in fs])
    fig, ax = plt.subplots(figsize=(6.3, 4.4))
    c = ax.pcolormesh(ms, fs, Z, shading="auto", cmap="viridis", vmin=0, vmax=1)
    cs = ax.contour(ms, fs, Z, levels=[0.1, 0.5, 0.9], colors="white", linewidths=1)
    ax.clabel(cs, fmt=lambda v: num(round(v, 1)), fontsize=10)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: num(v)))
    ax.yaxis.set_major_formatter(FuncFormatter(num))
    ax.set_xlabel("m = N · p  (mean offspring number per universe)")
    ax.set_ylabel("f  (child's resource fraction)")
    ax.set_title("Fraction of random observers located in a sublayer\n(α = 1, κ = 1)")
    cb = fig.colorbar(c, ax=ax, label="fraction in a sublayer")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(num))
    save(fig, "fig1-psim.png")


def fig2():
    """Probability that a chain reaches layer d."""
    style()
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    ds = np.arange(1, 31)
    for m in [0.5, 0.9, 1.0, 1.1, 1.5, 3]:
        ax.plot(ds, [reach_prob(m, d) for d in ds], label=f"m = {num(m)}")
    ax.set_yscale("log"); ax.set_ylim(1e-6, 1.1)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: {1: "1", 0.1: "0.1", 0.01: "0.01"}.get(round(v, 8), f"10$^{{{int(round(np.log10(v)))}}}$")))
    ax.set_xlabel("layer depth d"); ax.set_ylabel("probability of reaching d from one root")
    ax.set_title("How deep does the chain go?")
    ax.legend(ncol=2, loc="lower left", frameon=False)
    save(fig, "fig2-depth.png")


def fig3():
    """Two measures: single pool (expected value) vs. per-chain mean.
    f=0.5, α=1, κ=1, D=20. Per-chain value by the Laplace method (validated
    against direct tree simulation, see uncertainty.validate())."""
    style()
    mvals = np.linspace(0.2, 2.0, 37)
    pool = [p_simulated(m, 0.5, 1, 20) for m in mvals]
    ch = p_lower_chain(np.log10(mvals), np.full(mvals.size, np.log10(0.5)), np.ones(mvals.size), D=20)
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    ax.plot(mvals, pool, label="every observer weighted equally (single pool)")
    ax.plot(mvals, ch, "--", label="every root universe weighted equally (per chain)")
    ax.axvline(1, color="gray", ls=":")
    i1 = int(np.argmin(np.abs(mvals - 1)))
    ax.plot([1, 1], [pool[i1], ch[i1]], "ko", ms=4)
    ax.annotate(num(round(pool[i1], 2)), (1, pool[i1]), xytext=(6, 4), textcoords="offset points", fontsize=10)
    ax.annotate(num(round(float(ch[i1]), 2)), (1, ch[i1]), xytext=(6, -12), textcoords="offset points", fontsize=10)
    ax.set_xlabel("m (mean offspring number)"); ax.set_ylabel("fraction of observers in a sublayer")
    ax.set_title("Two measures, two different answers (f = 0.5, α = 1, D = 20)")
    ax.xaxis.set_major_formatter(FuncFormatter(num)); ax.yaxis.set_major_formatter(FuncFormatter(num))
    ax.legend(loc="upper left", frameon=False)
    save(fig, "fig3-measure.png")
    print("m=1: single pool", round(pool[i1], 4), "per chain", round(float(ch[i1]), 4))


def fig4(S, res):
    """Left: distribution of x (closed budget, κ=1 vs κ open).
    Right: P(x>1) and mean P_lower under the two measures as the κ range widens."""
    style(base=10, title=10.5)
    fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.9), gridspec_kw={"width_ratios": [1.2, 1]})
    ax = axs[0]
    bins = np.linspace(-45, 105, 151)
    for key, lab, col in [("budget_k1", "closed budget, κ = 1", "#c05621"),
                          ("budget", "closed budget, κ ≤ 10⁸⁴", "#2b6cb0")]:
        lx = S[key]["lx_AB"]
        ax.hist(lx, bins=bins, density=True, histtype="stepfilled", alpha=0.35, color=col, label=lab)
        ax.hist(lx, bins=bins, density=True, histtype="step", color=col, lw=1.2)
    ax.axvline(0, color="k", ls="--", lw=1)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
    ax.text(2, ax.get_ylim()[1] * 0.62, "x = 1", fontsize=10)
    ax.set_xlabel("log₁₀ x")
    ax.set_ylabel("probability density")
    ax.set_title("Distribution of x\n(if substrate independence holds)")
    ax.legend(loc="upper right", frameon=False)
    ax.set_xlim(-45, 105)
    ax.xaxis.set_major_formatter(FuncFormatter(num))
    ax.yaxis.set_major_formatter(FuncFormatter(num))

    ax = axs[1]
    kd = res["kappa_upper_end"]
    ks = [0, 6, 12, 24, 48, 84]
    p1 = [kd[f"κ ≤ 1e{k}"]["P(x>1|AB)"] for k in ks]
    p2 = [kd[f"κ ≤ 1e{k}"]["P_lower mean | AB (SSA)"] for k in ks]
    p3 = [kd[f"κ ≤ 1e{k}"]["P_lower mean | AB, per chain (SSA)"] for k in ks]
    ax.plot(ks, p1, "o-", color="#2b6cb0", ms=5, label="P(x > 1)")
    ax.plot(ks, p2, "s--", color="#c05621", ms=4, label="mean $P_{\\mathrm{lower}}$, single pool")
    ax.plot(ks, p3, "^:", color="#2f855a", ms=5, label="mean $P_{\\mathrm{lower}}$, per chain")
    ax.set_ylim(0, 1)
    ax.set_xlabel("upper end of the κ range, log₁₀")
    ax.set_ylabel("probability (if substrate\nindependence holds)")
    ax.set_title("As the κ range widens\n(closed budget)")
    ax.set_xticks(ks)
    ax.legend(loc="lower right", frameon=False, fontsize=10)
    ax.xaxis.set_major_formatter(FuncFormatter(num))
    ax.yaxis.set_major_formatter(FuncFormatter(num))
    ax.grid(alpha=0.25)
    save(fig, "fig4-uncertainty.png")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    with open(RESULTS, encoding="utf-8") as fh:
        res = json.load(fh)
    n = 1_000_000
    S = {"budget": sample(n, "budget", seed=2026),
         "budget_k1": sample(n, "budget", seed=2026, kappa_hi=0.0)}
    # consistency check against the saved results
    print("P(x>1|AB) κ open:", np.mean(S["budget"]["lx_AB"] > 0),
          "saved", res["budget_kappa_open"]["summary"]["P(x>1 | AB)"])
    print("P(x>1|AB) κ=1:", np.mean(S["budget_k1"]["lx_AB"] > 0),
          "saved", res["budget_kappa1"]["summary"]["P(x>1 | AB)"])
    fig4(S, res)
