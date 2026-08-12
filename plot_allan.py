#!/usr/bin/env python3
"""
plot_allan.py - draws an Allan deviation curve from the CSV that imu_sim writes.

An Allan curve is read by its slopes. Each noise term has its own, so the shape of the
curve tells you which term dominates at which averaging time:

    slope -1     quantization noise
    slope -1/2   white noise (angle or velocity random walk)
    flat         bias instability, the floor of the curve
    slope +1/2   rate random walk
    slope +1     rate ramp

Usage:
    imu_sim --mode allan --grade tactical --duration 7200 --out allan.csv
    python3 tools/plot_allan.py --csv allan.csv --out allan.png
"""

import argparse
import csv
import sys


def load(path):
    """Reads the CSV that imu_sim writes."""
    taus, devs = [], []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            taus.append(float(row["tau_s"]))
            devs.append(float(row["allan_deviation"]))
    return taus, devs


def describe(taus, devs):
    """Prints the slope in each region, which is how the curve is actually read."""
    print(f"{len(taus)} points, averaging times {taus[0]:.3g} to {taus[-1]:.3g} s")

    lo = min(range(len(devs)), key=lambda i: devs[i])
    print(f"minimum deviation {devs[lo]:.4g} at tau = {taus[lo]:.3g} s")
    print(f"  implied bias instability (flicker convention) = {devs[lo] / 0.664:.4g}")

    print("\nlocal slope by decade:")
    import math
    i = 0
    while i < len(taus) - 1:
        j = i
        while j < len(taus) - 1 and taus[j] < taus[i] * 10:
            j += 1
        if j > i:
            slope = (math.log10(devs[j]) - math.log10(devs[i])) / \
                    (math.log10(taus[j]) - math.log10(taus[i]))
            print(f"  {taus[i]:8.3g} to {taus[j]:8.3g} s : slope {slope:+.2f}")
        i = j


def main():
    parser = argparse.ArgumentParser(description="Plot an Allan deviation curve")
    parser.add_argument("--csv", default="allan.csv")
    parser.add_argument("--out", default="allan.png")
    parser.add_argument("--title", default="Allan deviation")
    args = parser.parse_args()

    taus, devs = load(args.csv)
    if not taus:
        print("No data in the file.")
        return 1

    describe(taus, devs)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed, so no plot was drawn.")
        print("Install it with: pip install matplotlib")
        return 0

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.loglog(taus, devs, linewidth=2, label="measured")

    # Reference slopes anchored on the curve, so the eye can match them to the data.
    mid = len(taus) // 2
    anchor_tau, anchor_dev = taus[mid], devs[mid]
    for slope, style, name in ((-0.5, "--", "white noise, slope -1/2"),
                               (0.5, ":", "rate random walk, slope +1/2")):
        ref = [anchor_dev * (t / anchor_tau) ** slope for t in taus]
        ax.loglog(taus, ref, style, linewidth=1, alpha=0.55, label=name)

    lo = min(range(len(devs)), key=lambda i: devs[i])
    ax.plot([taus[lo]], [devs[lo]], "o", markersize=8, label="minimum (bias instability)")

    ax.set_xlabel("averaging time, tau (s)")
    ax.set_ylabel("Allan deviation")
    ax.set_title(args.title)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    fig.tight_layout()
    fig.savefig(args.out, dpi=130)
    print(f"\nPlot written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
