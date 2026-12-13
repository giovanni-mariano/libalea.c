# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Compare the two D026d sampling budgets using saved per-set detector rates."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np


def plot(folder):
    # Independent mesh projection, seed 17321, four million collision histories.
    reference = np.array([.585032, 1.184106, .507200, 1.027607])
    ref_se = np.array([.000983, .001951, .000777, .001550])
    names = ["Upper slow neutron", "Upper photon", "Lower slow neutron", "Lower photon"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5.3), sharey=True)
    fig.subplots_adjust(left=.165, right=.96, bottom=.25, top=.7, wspace=.15)
    ink, gray = "#142f46", "#48657c"
    fig.text(.035, .89, "Focused sampling in the two-channel camera",
             fontsize=21, weight="bold", color=ink)
    fig.text(.036, .81, "Synthetic toroidal source    /    Same local mesh and aperture quadrature",
             fontsize=12, color=gray)
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=gray)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#deeaee")
    left.set_title("Relative standard error", color=ink, loc="left", weight="bold", pad=14)
    right.set_title("Difference from the mesh-averaged reference",
                    color=ink, loc="left", weight="bold", pad=14)
    left.axvline(1, color=gray, linestyle=":", linewidth=1.5)
    right.axvline(0, color=gray, linewidth=1)
    for file, start, n, chords, shift, color, label in [
        ("local", 9201, 48, 1048576, -.17, "#476482", "Uniform"),
        ("focus", 9401, 32, 131072, .17, "#00847c", "Focused"),
    ]:
        data = np.loadtxt(folder / f"tokamak_camera_{file}.csv", delimiter=",", skiprows=1)
        if data.shape != (n, 5) or not np.array_equal(data[:, 0], np.arange(start, start+n)):
            raise ValueError(f"Expected {n} consecutive seeds from {start} for {label}")
        mean = data[:, 1:].mean(axis=0)
        se = data[:, 1:].std(axis=0, ddof=1) / np.sqrt(n)
        y = np.arange(4) + shift
        bars = left.barh(y, 100*se/mean, height=.28, color=color,
                         label=f"{label}    {n*chords/1e6:.2f} million chords")
        left.bar_label(bars, fmt="%.2f%%", color=color, padding=4, fontsize=9)
        ratio = mean / reference
        error = 100*np.hypot(se, ratio*ref_se) / reference
        right.errorbar(100*(ratio-1), y, xerr=error, fmt="o", color=color, capsize=4)
    left.set_yticks(np.arange(4), names)
    left.invert_yaxis()
    left.set_xlim(0, 1.12)
    left.xaxis.set_major_formatter(PercentFormatter(100, 1))
    right.xaxis.set_major_formatter(PercentFormatter(100, 1))
    fig.legend(loc="lower center", bbox_to_anchor=(.5, .08), ncol=2, frameon=False)
    fig.text(.035, .036, "Whiskers show one combined standard error. Both calculations share the same spatial averaging error.",
             color=gray, fontsize=10)
    fig.savefig(folder / "tokamak_camera_focus.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(__file__).resolve().parents[2] / "plan")
