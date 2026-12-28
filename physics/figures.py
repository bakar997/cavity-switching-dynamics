"""Draw the repository figures from seed records and the two-qubit Hamiltonian.

Run 'python -m physics.figures'. Output goes to build/figures by default.
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FormatStrFormatter, PercentFormatter

from .estimates import intervals, points, verify
from .records import WIDTHS, direct_data, flux_data, passage
from .spectrum import Cavity
from .transfer import propagate

INK = "#132F45"
MUTED = "#455F72"
TEAL = "#00766B"
RUST = "#B54518"
GRID = "#DCE4E8"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "axes.labelsize": 12,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "axes.edgecolor": GRID,
        "axes.spines.left": False,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.major.pad": 7,
        "ytick.major.pad": 5,
        "axes.labelpad": 10,
        "axes.axisbelow": True,
        "savefig.dpi": 170,
        "savefig.facecolor": "white",
    }
)


def save(fig, out, name):
    fig.savefig(out / f"{name}.png", metadata={"Software": "Matplotlib"})
    plt.close(fig)


def paired_panels(first, second):
    fig = plt.figure(figsize=(12.6, 5.1))
    a, b = (fig.add_axes([x, 0.185, 0.385, 0.60]) for x in (0.08, 0.585))
    for ax, (title, subtitle) in zip((a, b), (first, second)):
        ax.text(-0.09, 1.22, title, weight="bold", size=16, transform=ax.transAxes)
        ax.text(-0.09, 1.105, subtitle, color=MUTED, size=11.6, transform=ax.transAxes)
    return fig, a, b


def switching(out, values, bounds):
    fig, path, ratios = paired_panels(
        (
            "One switch, two forward crossings",
            "A single coupled trajectory, sampled every 0.01",
        ),
        ("Which events count as switches?", "Same 64 trajectories · 95% bootstrap intervals"),
    )
    time, x, crossings = passage()
    path.set(
        xlim=(-0.04, 6.07),
        ylim=(-1.3, 1.2),
        yticks=[-0.8, 0, 0.8],
        xlabel="Elapsed time (reduced units)",
        ylabel="Molecular position  x",
    )
    for start, stop in [(-1.3, -0.8), (0.8, 1.2)]:
        path.axhspan(start, stop, color="#E2F2EF", zorder=0)
    for c in [-0.8, 0.8]:
        path.axhline(c, color=TEAL, lw=0.95, alpha=0.7)
    path.axhline(0, color=RUST, ls=(0, (4, 3)), lw=1.2)
    path.plot(time, x, color=INK, lw=2.3)
    path.text(2.05, -1.10, "Left well   A", color=TEAL, weight="bold", size=11)
    path.text(0.2, 0.94, "Right well   B", color=TEAL, weight="bold", size=11)
    path.text(0.2, 0.10, "Saddle", color=RUST, size=11)
    for i in crossings:
        path.scatter(time[i], x[i], s=76, facecolor=RUST, edgecolor="white", lw=1.5, zorder=4)
    path.scatter(
        time[-1], x[-1], marker="D", s=90, facecolor=TEAL, edgecolor="white", lw=1.5, zorder=4
    )
    for j, (i, offset) in enumerate(zip(crossings, [(-0.25, 0.38), (0.04, -0.50)]), 1):
        path.annotate(
            f"Crossing {j}",
            (time[i], x[i]),
            xytext=(time[i] + offset[0], offset[1]),
            color=RUST,
            fontsize=11,
            weight="bold",
            ha="center",
            arrowprops=dict(arrowstyle="-", color=RUST, lw=1.1, shrinkB=7),
        )

    ratios.set(
        xlim=(-0.07, 1.075),
        ylim=(0.635, 1.08),
        xticks=[0, 0.2, 0.4, 0.6, 0.8, 1],
        yticks=[0.7, 0.8, 0.9, 1.0],
        xlabel="Core half-width  c",
        ylabel="Rate ratio  (coupled / free)",
    )
    ratios.grid(axis="y", color=GRID, linewidth=0.8)
    ratios.axhline(1, lw=1.2, ls=(0, (4, 3)), color=MUTED)
    ratios.text(1.035, 1.016, "Equal rates", ha="right", color=MUTED, size=11)
    keys = [f"direct/h=0.01/c={c:g}" for c in WIDTHS]
    ratios.plot(WIDTHS, [values[k] for k in keys], color="#8198A4", lw=1.5, zorder=2)
    for c, key in zip(WIDTHS, keys):
        color = RUST if c == 0 else TEAL if c == 0.8 else MUTED
        y = values[key]
        lo, hi = bounds[key]
        ratios.errorbar(
            c,
            y,
            [[y - lo], [hi - y]],
            fmt="o",
            ms=10 if c in (0, 0.8) else 6.5,
            capsize=4,
            capthick=1.5,
            elinewidth=1.5,
            color=color,
            zorder=3,
        )
    ratios.text(
        0.078,
        0.958,
        f"Sign only   {values[keys[0]]:.3f}",
        color=RUST,
        size=11.5,
        weight="bold",
    )
    ratios.text(
        0.98,
        0.878,
        f"Core to core   {values[keys[6]]:.3f}",
        ha="right",
        color=TEAL,
        size=11.5,
        weight="bold",
    )
    save(fig, out, "switching")


def restarts(out, values, bounds):
    fig = plt.figure(figsize=(12.6, 4.95))
    ax = fig.add_axes([0.235, 0.18, 0.53, 0.60])
    fig.text(
        0.04,
        0.89,
        "Position and momentum shift the estimate in opposite directions",
        weight="bold",
        size=16,
    )
    fig.text(
        0.04,
        0.80,
        "Change in estimated rate relative to retaining the full state · 95% paired intervals",
        size=11.8,
        color=MUTED,
    )
    ax.set(
        xlim=(-14, 14),
        ylim=(-0.54, 2.57),
        xticks=[-10, -5, 0, 5, 10],
        yticks=[],
        xlabel="Change in rate estimate",
    )
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    ax.grid(axis="x", color=GRID)
    ax.axvline(0, lw=1.3, color=MUTED)
    for y in [0.5, 1.5]:
        ax.axhline(y, color=GRID, lw=0.9)
    for y, arm, word in [
        (2, "q", "Position only"),
        (1, "p", "Momentum only"),
        (0, "both", "Both variables"),
    ]:
        transform = ax.get_yaxis_transform()
        ax.text(-0.36, y, word, transform=transform, va="center", weight="bold", size=12)
        for group, offset, color, marker, label in [
            ("repeat", 0.15, INK, "o", "Repeat"),
            ("fresh", -0.15, TEAL, "D", "Fresh"),
        ]:
            key = f"redraw/{group}/{arm}"
            effect = 100 * (values[key] - 1)
            lo, hi = [100 * (z - 1) for z in bounds[key]]
            ax.errorbar(
                effect,
                y + offset,
                xerr=[[effect - lo], [hi - effect]],
                color=color,
                fmt=marker,
                lw=1.9,
                ms=7,
                capsize=4,
                capthick=1.6,
            )
            ax.text(
                1.045,
                y + offset,
                label,
                transform=transform,
                color=color,
                va="center",
                size=11,
            )
            ax.text(
                1.35,
                y + offset,
                f"{effect:+.1f}%",
                transform=transform,
                color=color,
                ha="right",
                va="center",
                size=11.8,
                weight="bold",
            )
    save(fig, out, "restarts")


def optics(out):
    model = Cavity()
    center = model.minimum()
    gap = model.pair(center)["gap"]
    fig, a, b = paired_panels(
        ("The avoided crossing", f"Minimum gap {gap:.7f} in qubit frequency units"),
        ("One photon excites two qubits", "Closed system at the gap minimum"),
    )
    shift = np.linspace(-0.01, 0.01, 401)
    scan = [model.pair(center + delta) for delta in shift]
    a.grid(axis="y", color=GRID)
    a.axvline(0, color=MUTED, ls="--", lw=1.1)
    for key, color in [("upper", INK), ("lower", TEAL)]:
        a.plot(1e3 * shift, [row[key] for row in scan], color=color, lw=2.6)
    a.set_yticks(np.arange(1.980, 2.001, 0.005))
    a.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    a.set(
        xlabel=r"Cavity detuning from minimum  ($10^{-3}$)",
        ylabel="Energy above dressed ground",
        xticks=[-10, -5, 0, 5, 10],
    )
    a.annotate(
        "Gap",
        (0, (scan[200]["lower"] + scan[200]["upper"]) / 2),
        xytext=(-6.8, scan[200]["upper"] + 0.003),
        color=RUST,
        weight="bold",
        arrowprops=dict(arrowstyle="->", color=RUST, lw=1.3),
    )
    grid = np.linspace(0, 2, 20001)
    pop, _ = propagate(model, center, np.pi / gap, grid)
    b.grid(axis="y", color=GRID)
    b.plot(grid, pop[:, 0], color=INK, alpha=0.88, lw=1.1, label=r"Initial  $|gg,1\rangle$")
    b.plot(grid, pop[:, 1], color=TEAL, lw=1.5, label=r"Target  $|ee,0\rangle$")
    b.set(
        ylim=(-0.045, 1.20),
        xlim=(0, 2),
        xticks=[0, 0.5, 1, 1.5, 2],
        yticks=np.linspace(0, 1, 6),
        xlabel=r"Time in units of $\pi$ / gap",
        ylabel="Population",
    )
    b.legend(loc="upper center", frameon=False, ncol=2, fontsize=10.8)
    save(fig, out, "optics")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/figures"))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    direct, sources = direct_data(), flux_data()
    values, bounds = points(direct, sources), intervals(direct, sources)
    verify(values, bounds)
    switching(out, values, bounds)
    restarts(out, values, bounds)
    optics(out)
    print(f"Rendered three figures in {out}")


if __name__ == "__main__":
    main()
