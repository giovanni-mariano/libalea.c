#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Plot the D041f paired camera rate shifts from comparison.csv."""

import argparse
import csv
import math
from pathlib import Path

from compare_camera import NEUTRON_BINS, PHOTON_BANDS, VIEWS, finite_rate, read_rows


BANDS = {"neutron": NEUTRON_BINS, "photon": PHOTON_BANDS}
STEPS = (("base", "z2"), ("z2", "x2z2"))
AXES_STEPS = (("base", "z2"), ("base", "x2"))
STEP_STYLES = (
    ("#0072B2", "o", -.17),
    ("#D55E00", "s", .17),
)


def read_comparison(path, *, axes_only=False):
    steps = AXES_STEPS if axes_only else STEPS
    levels = ("base", *(current for _, current in steps))
    channels = [(view, species, low, high) for view in VIEWS
                for species, bands in BANDS.items() for low, high in bands]
    expected = {(level, *channel) for level in levels for channel in channels}
    fields = ("level", "view", "species", "low_mev", "high_mev", "rr_per_s",
              "previous_level", "shift_per_s", "shift_se_per_s")
    rows = {}
    for row in read_rows(path, fields):
        key = (row["level"], row["view"], row["species"],
               float(row["low_mev"]), float(row["high_mev"]))
        if key not in expected:
            raise ValueError(f"{path}: unexpected channel {key}")
        if key in rows:
            raise ValueError(f"{path}: duplicate channel {key}")
        rows[key] = row
    if missing := expected.difference(rows):
        raise ValueError(f"{path}: missing channel {min(missing)}")

    shifts = {}
    for channel in channels:
        base = rows[("base", *channel)]
        base_rate = finite_rate(base["rr_per_s"])
        if base_rate <= 0:
            raise ValueError(f"{path}: base RR rate must be positive for {channel}")
        if any(base[field].strip() for field in ("previous_level", "shift_per_s", "shift_se_per_s")):
            raise ValueError(f"{path}: base has a refinement shift for {channel}")
        for previous, current in steps:
            key = current, *channel
            row = rows[key]
            if row["previous_level"] != previous:
                raise ValueError(f"{path}: expected previous level {previous} for {key}")
            try:
                shift = finite_rate(row["shift_per_s"])
                se = finite_rate(row["shift_se_per_s"])
                if se < 0:
                    raise ValueError("paired standard error must be nonnegative")
                percent, percent_se = 100 * (shift / base_rate), 100 * (se / base_rate)
                if not math.isfinite(abs(percent) + percent_se):
                    raise ValueError("normalized interval must be finite")
            except ValueError as exc:
                raise ValueError(f"{path}: {key}: {exc}") from exc
            shifts[key] = percent, percent_se
    return shifts


def make_figure(shifts, *, axes_only=False):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    steps = AXES_STEPS if axes_only else STEPS
    ink, gray = "#172A3A", "#40566A"
    fig = Figure(figsize=(12, 6), facecolor="white")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, 2, sharex=True)
    fig.subplots_adjust(left=.18, right=.965, bottom=.22, top=.72, wspace=.52)
    fig.text(.055, .925, "Camera rate shifts under spatial refinement", fontsize=23,
             color=ink, weight="bold")
    direction = "Each refined mesh minus base" if axes_only else "Current mesh minus previous mesh"
    fig.text(.056, .863, f"{direction}  ·  Arrival energy bands in MeV",
             fontsize=12, color=gray)
    legend = [
        Line2D([], [], marker=marker, linestyle="none", markersize=7, color=color,
               label=f"{previous} → {current}")
        for (previous, current), (color, marker, _) in zip(steps, STEP_STYLES)
    ]
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(.044, .833),
               ncol=2, frameon=False, labelcolor=ink, fontsize=11)
    fig.supxlabel("Paired rate shift (% of base Random Ray rate)", y=.107, fontsize=12, color=ink)
    fig.text(.056, .046, "Whiskers show ±1 paired standard error, scaled by the same fixed base rate.",
             color=gray, fontsize=10)

    extent = max(abs(shift) + se for shift, se in shifts.values())
    limit = 1.1 * extent if extent else 1.0
    axes[0].set_xlim(-limit, limit)
    axes[0].xaxis.set_major_locator(MaxNLocator(nbins=6, symmetric=True))
    axes[0].xaxis.set_major_formatter(PercentFormatter(xmax=100))
    positions = [0, 1, 2, 3.7, 4.7, 5.7]
    for ax, (species, bands), title in zip(axes, BANDS.items(), ("Collided neutrons", "Secondary photons")):
        ax.set_title(title, fontsize=14, color=ink, loc="left", pad=10, weight="bold")
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#E0E7ED")
        ax.axvline(0, color="#687F92", linewidth=1.1, zorder=1)
        ax.axhline(2.85, color="#DCE5EC", linewidth=1, zorder=1)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#A3B4C1")
        ax.tick_params(axis="both", length=0, pad=7, colors=gray, labelsize=10)
        labels = []
        channels = [(view, low, high) for view in VIEWS for low, high in bands]
        for position, (view, low, high) in zip(positions, channels):
            labels.append(f"{view.title()}  ·  [{low:g}, {high:g})")
            for (_, current), (color, marker, offset) in zip(steps, STEP_STYLES):
                shift, se = shifts[current, view, species, low, high]
                ax.errorbar(shift, position + offset, xerr=se, fmt=marker, color=color,
                            markersize=5.5, elinewidth=1.4, capsize=3)
        ax.set_yticks(positions, labels)
        ax.set_ylim(6.3, -.6)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", metavar="COMPARISON_CSV", type=Path)
    parser.add_argument("output", metavar="FIGURE_PNG", type=Path)
    parser.add_argument("--axes-only", action="store_true", help="plot z2 and x2 each compared with base")
    args = parser.parse_args()
    try:
        shifts = read_comparison(args.comparison, axes_only=args.axes_only)
        fig = make_figure(shifts, axes_only=args.axes_only)
        fig.savefig(args.output, format="png", dpi=180)
    except ImportError as exc:
        parser.exit(1, f"{parser.prog}: plotting requires matplotlib ({exc})\n")
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
