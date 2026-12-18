#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Plot per-seed D041f mesh shifts from the 32 expected attempts, including missing pairs."""

import argparse
import json
import math
from pathlib import Path

from compare_camera import SEEDS as CAMERA_SEEDS
from compare_camera_spectrum import KEYS as CHANNELS


SEEDS = tuple(map(int, CAMERA_SEEDS))
LEVELS = ("z2", "x2", "x2z2")
RAY_COUNT = 32768
STATUS_MARKERS = {"missing": "–", "invalid": "×", "nonconverged": "N"}
MISSING = ("missing", {})


def read_attempts(path):
    attempts = {}
    with path.open(encoding="utf-8") as stream:
        for line_num, line in enumerate(stream, 1):
            if not line.strip():
                continue
            try:
                record = json.loads(line)
                level, seed = record["level"], record["seed"]
                if (level not in ("base", *LEVELS) or type(seed) is not int or seed not in SEEDS
                        or record["ray_count"] != RAY_COUNT):
                    raise ValueError(f"unexpected solve schedule for {level}, seed {seed}")
                key = level, seed
                if key in attempts:
                    raise ValueError(f"duplicate solve for {level}, seed {seed}")
                status = record["status"]
                if status not in ("ok", "invalid", "nonconverged"):
                    raise ValueError(f"unexpected solve status {status!r}")
                rates = {}
                if status == "ok":
                    for row in record["rates"]:
                        channel = row["view"], row["species"], (row["low_mev"], row["high_mev"])
                        if channel not in CHANNELS or channel in rates:
                            raise ValueError(f"unexpected or duplicate channel {channel}")
                        rate = row["scattered_per_s"]
                        if type(rate) not in (int, float) or not math.isfinite(rate) or rate < 0:
                            raise ValueError(f"invalid scattered rate for {channel}")
                        rates[channel] = rate
                attempts[key] = status, rates
            except (KeyError, TypeError, ValueError, OverflowError) as exc:
                raise ValueError(f"{path}:{line_num}: {exc}") from exc
    return attempts


def paired_shift(base, refined, channel):
    marks = []
    for status, rates in (base, refined):
        if status != "ok":
            marks.append(STATUS_MARKERS[status])
        elif channel not in rates:
            marks.append(STATUS_MARKERS["missing"])
    if marks:
        return "".join(dict.fromkeys(marks))

    base_rate = base[1][channel]
    if base_rate == 0:
        return "!"
    shift = 100 * ((refined[1][channel] - base_rate) / base_rate)
    return shift if math.isfinite(shift) else "!"


def make_figure(attempts):
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    panels = [
        [[paired_shift(attempts.get(("base", seed), MISSING),
                       attempts.get((level, seed), MISSING), channel) for seed in SEEDS]
         for channel in CHANNELS]
        for level in LEVELS
    ]
    limit = max((abs(value) for panel in panels for row in panel for value in row
                 if isinstance(value, float)), default=0) or 1
    cmap = colormaps["RdBu_r"].with_extremes(bad="#D5D9DD")
    ink, gray = "#172A3A", "#40566A"
    fig = Figure(figsize=(13, 7.3), facecolor="white")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, 3, sharey=True)
    fig.subplots_adjust(left=.208, right=.965, bottom=.25, top=.785, wspace=.12)
    fig.text(.055, .933, "Per-seed camera rate shifts", fontsize=23, color=ink, weight="bold")
    fig.text(.056, .876, "Refined minus base for the same seed  ·  32,768 chords per solve  ·  Energy bands in MeV",
             fontsize=11, color=gray)
    fig.supxlabel("Chord seed (9400 + column label)", y=.18, fontsize=11, color=ink)
    fig.text(.056, .025, "Gray cells   – Missing pair     × Failed solve     N Nonconverged solve     ! Undefined relative shift",
             fontsize=10, color=gray)

    labels = [f"{view.title()} {species}  ·  [{low:g}, {high:g})"
              for view, species, (low, high) in CHANNELS]
    for ax, level, panel in zip(axes, LEVELS, panels):
        data = np.ma.masked_invalid([[np.nan if isinstance(value, str) else value for value in row]
                                     for row in panel])
        heatmap = ax.imshow(data, cmap=cmap, vmin=-limit, vmax=limit,
                            aspect="auto", interpolation="nearest")
        ax.set_title(f"{level} vs base", color=ink, fontsize=14, weight="bold", loc="left", pad=10)
        ax.set_xticks(range(len(SEEDS)), [f"{seed - 9400:02d}" for seed in SEEDS])
        ax.set_yticks(range(len(CHANNELS)), labels)
        ax.tick_params(length=0, pad=5, colors=gray, labelsize=10)
        ax.spines[:].set_visible(False)
        for index in range(3, len(CHANNELS), 3):
            ax.axhline(index - .5, color="white", linewidth=1.5)
        for row, values in enumerate(panel):
            for col, value in enumerate(values):
                if isinstance(value, str):
                    ax.text(col, row, value, ha="center", va="center", color=ink, fontsize=9)

    cax = fig.add_axes([.39, .126, .39, .022])
    bar = fig.colorbar(heatmap, cax=cax, orientation="horizontal", format=PercentFormatter(xmax=100))
    bar.set_label("Shift as % of same-seed base rate", color=ink, fontsize=11)
    bar.ax.tick_params(colors=gray, labelsize=9)
    bar.outline.set_visible(False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("attempts", metavar="ATTEMPTS_JSONL", type=Path)
    parser.add_argument("output", metavar="FIGURE_PNG", type=Path)
    args = parser.parse_args()
    try:
        fig = make_figure(read_attempts(args.attempts))
        fig.savefig(args.output, format="png", dpi=180)
    except ImportError as exc:
        parser.exit(1, f"{parser.prog}: plotting requires matplotlib ({exc})\n")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
