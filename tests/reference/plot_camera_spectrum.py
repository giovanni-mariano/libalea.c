#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Plot the D041e Monte Carlo and Random Ray camera band rates from comparison.csv."""

import argparse
import csv
import math
from pathlib import Path

from compare_camera import NEUTRON_BINS, PHOTON_BANDS, VIEWS, read_rows


BANDS = {"neutron": NEUTRON_BINS, "photon": PHOTON_BANDS}
SERIES = (
    ("mc", "Continuous-energy Monte Carlo (next event)", "#0072B2", "o", -0.15),
    ("rr", "Multigroup Random Ray (nominal)", "#D55E00", "s", 0.15),
)


def read_comparison(path):
    expected = {(view, species, low, high) for view in VIEWS
                for species, bands in BANDS.items() for low, high in bands}
    fields = ("view", "species", "low_mev", "high_mev",
              "mc_per_s", "mc_se_per_s", "rr_per_s", "rr_se_per_s")
    rates = {}
    for row in read_rows(path, fields):
        bands = tuple(row[field] for field in fields[:4])
        view, species, low, high = bands
        try:
            key = view, species, float(low), float(high)
            estimates = []
            for method, *_ in SERIES:
                rate = float(row[f"{method}_per_s"])
                se_text = row[f"{method}_se_per_s"].strip()
                se = float(se_text) if se_text else None
                if not math.isfinite(rate):
                    raise ValueError(f"{method}_per_s must be finite")
                if se is not None and (se < 0 or not math.isfinite(se + abs(rate))):
                    raise ValueError(f"{method}_se_per_s must be nonnegative with finite endpoints")
                estimates.append((rate, se))
        except ValueError as exc:
            raise ValueError(f"{path}: band {bands}: {exc}") from exc
        if key not in expected:
            raise ValueError(f"{path}: unexpected band {key}")
        if key in rates:
            raise ValueError(f"{path}: duplicate band {key}")
        rates[key] = estimates
    if missing := expected.difference(rates):
        raise ValueError(f"{path}: missing band {min(missing)}")
    return rates


def make_figure(rates):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator

    ink, gray = "#172A3A", "#40566A"
    fig = Figure(figsize=(11, 6.7), facecolor="white")
    FigureCanvasAgg(fig)
    axes = fig.subplots(2, 2, sharex="col")
    fig.subplots_adjust(left=.16, right=.965, bottom=.155, top=.743, wspace=.52, hspace=.45)
    fig.text(.055, .937, "Two-view camera spectra", fontsize=24, weight="bold", color=ink)
    fig.text(.056, .882, "Collided neutrons and secondary photons  ·  10⁶ source neutrons/s",
             fontsize=12, color=gray)
    legend = [Line2D([], [], marker=marker, linestyle="none", markersize=7, color=color,
                     label=label) for _, label, color, marker, _ in SERIES]
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(.049, .854),
               ncol=2, frameon=False, labelcolor=ink, fontsize=11)
    fig.supylabel("Arrival energy band (MeV)", x=.055, y=.45, fontsize=11, color=ink)
    fig.text(.056, .042, "Whiskers show ±1 sampling standard error. Open markers indicate missing SE.",
             color=gray, fontsize=10)

    for column, (species, bands) in enumerate(BANDS.items()):
        estimates = [estimate for view in VIEWS for low, high in bands
                     for estimate in rates[view, species, low, high]]
        low_rate = min(rate - (se or 0) for rate, se in estimates)
        high_rate = max(rate + (se or 0) for rate, se in estimates)
        use_log = low_rate > 0 and high_rate / low_rate >= 10
        if use_log:
            rate_axis = axes[1, column]
            rate_axis.set_xscale("log")
            rate_axis.xaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
            rate_axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            rate_axis.xaxis.set_minor_locator(NullLocator())

        for index, view in enumerate(VIEWS):
            ax = axes[index, column]
            ax.set_title(f"{view.title()} view · {species.title()}s", loc="left",
                         color=ink, fontsize=13, weight="bold", pad=10)
            ax.set_yticks(range(len(bands)), [f"[{low:g}, {high:g})" for low, high in bands])
            ax.set_ylim(len(bands) - .5, -.5)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.spines["bottom"].set_color("#A3B4C1")
            ax.tick_params(axis="both", length=0, pad=6, colors=gray, labelsize=10)
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#DCE5EC")
            ax.grid(axis="y", color="#EEF2F5")
            ax.margins(x=.09)
            for band, (low, high) in enumerate(bands):
                for (_, _, color, marker, offset), (rate, se) in zip(
                    SERIES, rates[view, species, low, high]
                ):
                    ax.errorbar(rate, band + offset, xerr=se, fmt=marker, color=color,
                                markerfacecolor="white" if se is None else color,
                                markersize=5.5, markeredgewidth=1.3, elinewidth=1.4, capsize=3)
        scale_label = " · log scale" if use_log else ""
        axes[1, column].set_xlabel(f"Band-integrated rate (counts/s){scale_label}",
                                  color=ink, fontsize=11, labelpad=8)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", metavar="comparison.csv", type=Path)
    parser.add_argument("output", metavar="output.png", type=Path)
    args = parser.parse_args()
    try:
        fig = make_figure(read_comparison(args.comparison))
        fig.savefig(args.output, format="png", dpi=180)
    except ImportError as exc:
        parser.exit(1, f"{parser.prog}: plotting requires matplotlib ({exc})\n")
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
