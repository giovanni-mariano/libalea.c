# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Plot the D026b study. Pass the camera_convergence test log and output stem."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np


def read_log(path):
    mc, rr = {}, {}
    for row in csv.reader(path.read_text().splitlines()):
        if row and row[0] == "MC":
            mc[tuple(map(int, row[1:5]))] = np.array(row[5:], float)
        if row and row[0] == "RR":
            rr[tuple(map(int, row[1:7]))] = np.array(row[7:], float)
    if len(mc) != 48 or len(rr) != 60 or "0 failed" not in path.read_text():
        raise ValueError("Expected a complete passing run with ALEA_CAMERA_STUDY=1")
    return mc, rr


def projection_loss(values):
    point, sx, averaged, sy, diff, sd = values
    # Delta method for the ratio. Recover covariance from the paired difference.
    ratio = averaged / point
    covariance = (sx*sx + sy*sy - sd*sd) / 2
    variance = sy*sy + ratio*ratio*sx*sx - 2*ratio*covariance
    return -100*diff/point, 100*np.sqrt(max(0, variance))/point


def plot(mc, rr, output):
    ink, gray = "#142f46", "#48657c"
    colors = ["#077d79", "#ca5c29"]
    fig = plt.figure(figsize=(14, 9), facecolor="white")

    def label(x, y, text, size, bold=False):
        fig.text(x, y, text, color=ink if bold else gray, fontsize=size,
                 weight="bold" if bold else "normal")

    def axes(left, bottom, width, height):
        ax = fig.add_axes([left, bottom, width, height])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=gray, labelsize=10.5)
        ax.grid(axis="y", color="#dce6ee")
        ax.set_axisbelow(True)
        return ax

    label(.05, .935, "How spatial averaging changes the camera signal", 24, True)
    label(.05, .889, "D026b    /    Synthetic toroidal source    •    One million paired collision samples per mesh", 13)
    label(.05, .819, "Signal lost when the incident neutron flux is averaged over each region", 15, True)
    factors = [1, 2, 4, 8]
    for b, name in enumerate(["Downscattered neutrons", "Secondary photons"], 1):
        left = .085 + .48*(b-1)
        ax = axes(left, .496, .366, .245)
        label(left, .765, name, 12, True)
        for c, channel in enumerate(["Upper channel", "Lower channel"]):
            y, se = np.array([projection_loss(mc[f, 0, c, b]) for f in factors]).T
            ax.errorbar(range(4), y, yerr=se, color=colors[c], capsize=4, lw=2,
                        marker="o", ms=6, label=channel)
            for x, val in enumerate(y):
                ax.annotate(f"{val:.2f}%", (x, val), xytext=(0, 10 if c == 0 else -16),
                            textcoords="offset points", ha="center", color=colors[c], fontsize=10)
        ax.set(xlim=(-.28, 3.28), ylim=(-.72, 7.1))
        ax.set_yticks([0, 2, 4, 6])
        ax.yaxis.set_major_formatter(PercentFormatter(100, 0))
        ax.set_xticks(range(4), ["Original", "2×", "4×", "8×"])
        ax.legend(loc="upper right", frameon=False, labelcolor=ink)
    label(.085, .426, "Subdivision factor along each coordinate. The 2× mesh adjusts one cut to avoid regions entirely inside a bore.", 11)
    label(.05, .362, "Where the original mesh loses signal", 14, True)
    ax = axes(.085, .155, .36, .165)
    keys = [(0, 1), (1, 1), (0, 2), (1, 2)]
    base = np.zeros(4)
    for part, title, color in [(2, "Collimator", "#395b78"), (1, "Panel", "#95c8ce")]:
        values = np.array([mc[1, part, c, b][4]/mc[1, 0, c, b][4]*100 for c, b in keys])
        ax.barh(range(4), values, left=base, height=.65, color=color)
        for i, val in enumerate(values):
            ax.text(base[i]+val/2, i, f"{val:.0f}%", va="center", ha="center",
                    color="white" if part == 2 else ink, weight="bold")
        base += values
    ax.invert_yaxis()
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks(range(4), ["Upper n", "Lower n", "Upper γ", "Lower γ"])
    ax.set_xlim(0, 100)
    label(.135, .13, "Collimator", 11, True)
    label(.382, .13, "Panel", 11, True)

    label(.53, .362, "Random Ray vs. the same mesh average", 14, True)
    ax = axes(.565, .16, .37, .16)
    for i, (c, b) in enumerate(keys):
        projected, se = mc[1, 0, c, b][2:4]
        for j, sets in enumerate([5, 16]):
            rate, sr = rr[1, 262144, 1, sets, c, b]
            offset = 100*(rate/projected - 1)
            error = 100*np.hypot(sr, rate*se/projected)/projected
            ax.errorbar(i+.18*(j-.5), offset, yerr=error, fmt="o" if not j else "s",
                        capsize=4, color=colors[j], label=f"{sets} sets" if not i else None)
    ax.axhline(0, color=ink, lw=1)
    ax.set_xticks(range(4), ["Upper n", "Lower n", "Upper γ", "Lower γ"])
    ax.yaxis.set_major_formatter(PercentFormatter(100, 0))
    ax.legend(loc="lower center", bbox_to_anchor=(.5, .99), ncol=2, frameon=False)
    label(.05, .063, "Whiskers show one sampling standard error. Each Random Ray set contains 262,144 chords. The two sets of seeds are disjoint.", 11)
    label(.05, .032, "The 4× and 8× results isolate spatial averaging by Monte Carlo integration. They are not full Random Ray runs.", 11)
    for ext in (".pdf", ".png"):
        fig.savefig(output.with_suffix(ext), dpi=165)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(*read_log(args.log), args.output)
