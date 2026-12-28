"""Reproduce the switching estimates from CSV records using standard Python.

Use --bootstrap to recalculate the 95% intervals with NumPy.
"""

import argparse
import csv
from pathlib import Path

from physics.estimates import growth, intervals, points, verify
from physics.records import BLOCKS, direct_data, flux_data, passage, pooled


def report(values, bounds, direct, sources):
    def line(name, key):
        text = f"{name:<36}{values[key]:.6f}"
        if bounds is not None:
            lo, hi = bounds[key]
            text += f"   [{lo:.6f}, {hi:.6f}]"
        print(text)

    print("Cavity switching | coupled / free")
    print(f"{'Local saddle approximation':<36}{growth(.8)/growth(0):.6f}")
    line("Positive saddle crossings", "direct/h=0.01/c=0")
    for h in BLOCKS:
        line(f"Completed switches (h={h:g})", f"direct/h={h:g}/c=0.8")
    print()
    for group in ("free", "coupled"):
        runs = direct[0.01, group, 0.8]
        print(
            f"{group:7}  {sum(x.forward for x in runs):4d} switches / "
            f"{sum(x.exposure for x in runs)*.01:9.2f} time = {pooled(runs,.01):.8f}"
        )
    print()
    line("Forward flux, initial (24 per arm)", "ffs/initial/rate")
    line("Forward flux, repeat (96 per arm)", "ffs/repeat/rate")
    line("  Exit flux", "ffs/repeat/flux")
    line("  Commitment per exit", "ffs/repeat/commitment")
    print("\nRedrawn / retained at each interface")
    for group in ("free", "repeat", "fresh"):
        for arm in ("q", "p", "both"):
            line(f"{group:7}  redraw {arm}", f"redraw/{group}/{arm}")
    print(
        f"\n{sum(len(group) for group in sources.values())} branching sources. "
        "Protocols sharing one source stay paired."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bootstrap", action="store_true", help="recompute 20,000-draw intervals"
    )
    parser.add_argument("--export", type=Path, help="write estimates to a new CSV file")
    args = parser.parse_args()
    direct, sources = direct_data(), flux_data()
    passage()
    calculated = points(direct, sources)
    if args.bootstrap:
        try:
            bounds = intervals(direct, sources)
        except ModuleNotFoundError as exc:
            parser.error(f"{exc}. Install NumPy for --bootstrap.")
    else:
        bounds = None
    verify(calculated, bounds)
    report(calculated, bounds, direct, sources)
    detail = " and 95% intervals" if bounds is not None else ""
    print(f"Verified all {len(calculated)} estimates{detail} against edition 1.1.")
    if args.export:
        args.export.parent.mkdir(parents=True, exist_ok=True)
        with args.export.open("x", newline="", encoding="utf-8") as stream:
            output = csv.writer(stream, lineterminator="\n")
            output.writerow(
                ["contrast", "estimate"] + (["lo", "hi"] if bounds is not None else [])
            )
            for key, estimate in calculated.items():
                values = [estimate] + (list(bounds[key]) if bounds is not None else [])
                output.writerow([key, *(f"{v:.14g}" for v in values)])


if __name__ == "__main__":
    main()
