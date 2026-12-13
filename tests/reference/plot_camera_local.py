# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Plot the D026c independent chord sets and the paired projection study."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from plot_camera_convergence import projection_loss, read_log


def plot(folder):
    mc, _ = read_log(folder / "tokamak_camera_convergence.txt")
    samples = np.loadtxt(folder / "tokamak_camera_local.csv", delimiter=",", skiprows=1)
    if not np.array_equal(samples[:, 0], np.arange(9201, 9249)):
        raise ValueError("Expected the 48 independent sets with seeds 9201 through 9248")
    signals = samples[:, 1:]
    # Paired collision integral with four million histories and seed 17321.
    local_loss = [0.7792, 0.7259, 0.7817, 0.7297]
    keys = [(c, b) for c in range(2) for b in (1, 2)]
    original = [projection_loss(mc[1, 0, c, b])[0] for c, b in keys]
    names = ["Upper neutron", "Upper photon", "Lower neutron", "Lower photon"]
    ink, gray = "#142f46", "#48657c"
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5.6))
    fig.subplots_adjust(left=.14, right=.965, bottom=.24, top=.72, wspace=.28)
    fig.text(.035, .90, "Local refinement in the two-channel camera",
             fontsize=21, weight="bold", color=ink)
    fig.text(.036, .827, "Synthetic toroidal source    /    Downscattered neutrons and secondary photons",
             fontsize=12, color=gray)
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=gray)
        ax.set_axisbelow(True)
    left.set_title("Signal lost to spatial averaging", color=ink, loc="left", weight="bold", pad=14)
    y = np.arange(4)
    for values, offset, color, label in [(original, -.17, "#476482", "Original"),
                                          (local_loss, .17, "#00847c", "Local")]:
        bars = left.barh(y+offset, values, height=.28, color=color, label=label)
        left.bar_label(bars, fmt="%.2f%%", color=color, padding=4, fontsize=9)
    left.set_yticks(y, names)
    left.invert_yaxis()
    left.set_xlim(0, 7.4)
    left.xaxis.set_major_formatter(PercentFormatter(100, 0))
    left.grid(axis="x", color="#deeaee")
    left.legend(ncol=2, loc="lower center", bbox_to_anchor=(.5, -.31), frameon=False)
    right.set_title("Random Ray relative standard error", color=ink, loc="left", weight="bold", pad=14)
    right.grid(axis="y", color="#deeaee")
    n = np.arange(5, len(signals)+1)
    errors = np.array([100*x.std(0, ddof=1)/np.sqrt(len(x))/x.mean(0)
                       for x in (signals[:i] for i in n)])
    right.axhline(1, color=gray, linestyle=":", linewidth=1.5)
    right.text(5, 1.07, "1% target", color=gray)
    for c, color in enumerate(["#00847c", "#c55728"]):
        for b, style in enumerate(["-", "--"]):
            i = 2*c+b
            right.plot(n, errors[:, i], style, color=color, lw=1.65, label=names[i])
    right.set_xticks([5, 12, 24, 36, 48])
    right.set_xlabel("Independent sets of 1,048,576 chords", color=gray)
    right.yaxis.set_major_formatter(PercentFormatter(100, 1))
    right.set_ylim(bottom=0)
    right.legend(ncol=2, fontsize=9, frameon=False, loc="upper right")
    fig.text(.035, .046, "The two panels show separate sources of error. Neither measures the total difference from the pointwise reference.",
             color=gray, fontsize=10)
    fig.savefig(folder / "tokamak_camera_local.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(__file__).resolve().parents[2] / "plan")
