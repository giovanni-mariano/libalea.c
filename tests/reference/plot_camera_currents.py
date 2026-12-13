# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Check surface balance and plot the upper photon response from camera_contributon_balance."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np


def read_scores(path):
    records = {"face": [], "vector": []}
    with path.open() as stream:
        for line in stream:
            tag, *values = line.strip().split(",")
            if tag in records:
                records[tag].append([float(v) for v in values])

    def scores(tag, count):
        rows = np.array(records[tag])
        expected = np.indices((16, count, 3)).reshape(3, -1).T
        if (rows.shape != (len(expected), 6) or not np.isfinite(rows).all()
                or not np.array_equal(rows[:, :3], expected)):
            raise ValueError(f"Incomplete or unordered {tag} scores")
        return rows[:, 3:].reshape(16, count, 3, 3)

    faces = scores("face", 10)
    rates = faces[:, 0, 0, 2]
    if np.any(rates <= 0) or not np.all(faces[..., 2] == rates[:, None, None]):
        raise ValueError("Inconsistent detector rates")
    fractions = (faces[..., 0] - faces[..., 1]) / rates[:, None, None]
    np.testing.assert_allclose(fractions[:, :7].sum(axis=2), 1, rtol=1e-10)
    np.testing.assert_allclose(fractions[:, 7] + fractions[:, 8], fractions[:, 2],
                               atol=1e-10, rtol=0)
    np.testing.assert_allclose(fractions[:, 9, 0], 1, rtol=1e-10)
    for label, patch in zip(("Vacuum", "Metal"), (7, 8)):
        percent = 100 * fractions[:, patch].sum(axis=1)
        print(f"{label} at x=5 cm   {percent.mean():.3f}% +/- {percent.std(ddof=1)/4:.3f} pp")

    # Sum material volumes over the two y strips and all groups.
    vectors = scores("vector", 72).reshape(16, 6, 2, 6, 3, 3).sum(axis=(2, 4))
    return fractions[:, :7], (vectors / rates[:, None, None, None]).mean(axis=0)


def plot(path, output):
    frac, vectors = read_scores(path)
    x = np.array([4.5, 4.75, 5, 5.375, 5.75, 6.125, 6.5])
    z = np.array([-1.5, -.85, -.45, 0, .45, .85, 1.5])
    ink, gray = "#142f46", "#48657c"
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 6))
    fig.subplots_adjust(left=.075, right=.965, bottom=.22, top=.73, wspace=.23)
    fig.text(.035, .90, "How the upper camera receives its photon signal",
             fontsize=21, weight="bold", color=ink)
    fig.text(.036, .827, "Synthetic toroidal neutron source    /    16 focused ray sets    /    65,536 chords per set",
             fontsize=12, color=gray)
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=gray)
        ax.set_xlabel("x (cm)", color=gray)
    left.set_title("Net response through each plane", loc="left", color=ink, weight="bold", pad=14)
    left.grid(axis="y", color="#deeaee")
    left.yaxis.set_major_formatter(PercentFormatter(1))
    for group, color, label in [(0, "#1c6691", "Neutrons"), (2, "#c45621", "Photons")]:
        values = frac[:, :, group]
        left.errorbar(x, values.mean(axis=0), yerr=values.std(axis=0, ddof=1)/4,
                      marker="o", capsize=3, color=color, label=label, linewidth=2)
    left.legend(frameon=False, loc="center right")
    left.set_ylim(-.04, 1.04)
    left.set_xticks(x[::2])
    right.set_title("Response current in metal", loc="left", color=ink, weight="bold", pad=14)
    right.set_ylabel("z (cm)", color=gray)
    # Integrated current divided by projected bin area and detector rate.
    area = np.outer(np.diff(x), np.diff(z))
    u, v = vectors[:, :, 0]/area, vectors[:, :, 2]/area
    magnitude = np.hypot(u, v)
    mesh = right.pcolormesh(x, z, magnitude.T, cmap="Blues", vmin=0)
    xx, zz = np.meshgrid((x[:-1]+x[1:])/2, (z[:-1]+z[1:])/2, indexing="ij")
    mask = magnitude > .01*magnitude.max()
    right.quiver(xx[mask], zz[mask], u[mask]/magnitude[mask], v[mask]/magnitude[mask],
                 color=np.where(magnitude[mask] > .52*magnitude.max(), "white", ink),
                 angles="xy", scale_units="width", scale=11, pivot="mid", width=.006)
    bar = fig.colorbar(mesh, ax=right, pad=.025)
    bar.set_label("Projected current / detector rate (1/cm)", color=gray)
    fig.text(.036, .056, "Left   Mean fractions with one standard error.     Right   Direction of the mean normalized current, summed over y and energy groups.",
             color=gray, fontsize=10)
    fig.savefig(output, dpi=160)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.scores, args.output)
