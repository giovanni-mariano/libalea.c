#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Giovanni MARIANO
# SPDX-License-Identifier: MPL-2.0
"""Run the D038 camera in coupled continuous-energy transport.

Run python examples/python/camera_continuous.py DATA_ROOT OUTPUT to write
rates.csv and report.json. Add --next-event to compare analogue and
next-event scores on the same histories in next_event.csv.
Use --spectral to score both estimators in three energy bands per species
and write spectrum.csv and report.json. Each band includes its lower edge
and excludes its upper edge.
Lengths are in cm, times in seconds and energies in MeV.
The D038 energy windows apply at the disks. Transport follows particles
outside those windows.
"""

import argparse
import csv
import hashlib
import json
import math
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import pyalea


MATERIAL_FILE = Path(__file__).resolve().parents[2] / "plan/tokamak_camera_materials.json"
EMISSION = 1e6  # neutrons/s
HISTORY_LIMIT = (1 << 32) - 1
SEED_LIMIT = (1 << 64) - 1
SOURCE = dict(particle="neutron", energy=14.1, angle=dict(type="isotropic"),
              space=dict(type="torus", major_radius=3., minor_radius=1.))
BIAS_TARGETS = {
    # Circumscribe the panel and collimator boxes, with both disks inside.
    "assembly": ((5.5, 0., 0.), math.sqrt(1.**2 + 1.2**2 + 1.5**2)),
    "apertures": ((6.7, 0., 0.), .58),
}
VIEWS = (("upper", .45), ("lower", -.45))
COMPONENTS = (("neutron", "all"), ("neutron", "uncollided"),
              ("neutron", "collided"), ("photon", "all"))
# Every transported photon descends from a neutron source history.
NEXT_EVENT_CONTROLS = {"neutron": "collided", "photon": "all"}
ENERGY_BOUNDS = {"neutron": (0.1, 14.2), "photon": (0.1, 20.)}
SPECTRAL_EDGES = {"neutron": (0.1, 10., 14., 14.2), "photon": (0.1, 0.5, 2., 20.)}


def camera_deck(metadata):
    """Build the D038 material regions, coalescing subcells of the same material."""
    cells = []
    cards = []
    materials = {material["name"]: material for material in metadata["materials"]}
    for cell, name in enumerate(("panel", "collimator"), start=1):
        composition = materials[name]["composition"]
        densities = [entry["number_density_atoms_per_barn_cm"] for entry in composition]
        density = math.fsum(densities)
        cells.append(f"{cell} {cell} {density!r} -{cell} 3 4 imp:n=1 imp:p=1")
        for i, (entry, number_density) in enumerate(zip(composition, densities)):
            prefix = f"m{cell} " if i == 0 else "     "
            cards.append(f"{prefix}{entry['neutron_ace_id']} {number_density / density!r}")

    return "\n".join([
        "D038 continuous-energy tokamak camera",
        *cells,
        "3 0 -5 #1 #2 imp:n=1 imp:p=1",
        "99 0 5 imp:n=0 imp:p=0",
        "",
        "1 rpp 4.5 5 -1.2 1.2 -1.5 1.5",
        "2 rpp 5 6.5 -1.2 1.2 -1.5 1.5",
        "3 c/x 0 .45 .29",
        "4 c/x 0 -.45 .29",
        "5 so 8",
        "",
        "mode n p",
        *cards,
        "",
    ])


def camera_channels(next_event):
    channels = [(view, height, species, history)
                for view, height in VIEWS for species, history in COMPONENTS]
    if next_event:
        channels.extend((view, height, species, "collided")
                        for view, height in VIEWS for species in NEXT_EVENT_CONTROLS)
    return channels


def camera_tallies(next_event=False, spectral=False):
    # Every source point and material point is within the D038 11 cm
    # aperture trace limit, so no additional flight-length filter is needed.
    # One energy bin keeps the broadband sum of squares, including
    # correlations among all accepted hits from the same history.
    energy_edges = SPECTRAL_EDGES if spectral else ENERGY_BOUNDS
    tallies = [
        dict(score="surface_current", domain="surface", shape="disk",
             center=[6.7, 0, height], normal=[-1, 0, 0], radius=.13, mu_min=.965,
             particle=species, history=history, energy_edges=list(energy_edges[species]),
             response=[1.] * (len(energy_edges[species]) - 1))
        for _, height, species, history in camera_channels(next_event or spectral)
    ]
    for tally in tallies[len(VIEWS) * len(COMPONENTS):]:
        tally["estimator"] = "next_event"
    return tallies


def camera_source(bias_fraction, bias_target):
    bias_fraction = float(bias_fraction)
    if not 0. <= bias_fraction < 1.:
        raise ValueError("bias fraction must be in [0, 1)")
    if bias_target not in BIAS_TARGETS:
        raise ValueError("bias target must be assembly or apertures")
    if bias_fraction == 0.:
        return SOURCE
    center, radius = BIAS_TARGETS[bias_target]
    return dict(SOURCE, angle=dict(
        type="isotropic", sphere_bias=dict(
            center=list(center), radius=math.nextafter(radius, math.inf),
            fraction=bias_fraction)))


def history_chunks(histories, jobs):
    """Return contiguous (history_offset, count) pairs for a common seed."""
    if not 1 <= histories <= HISTORY_LIMIT:
        raise ValueError(f"histories must be in 1..{HISTORY_LIMIT}")
    if jobs < 1:
        raise ValueError("jobs must be positive")
    jobs = min(histories, jobs)
    count, remainder = divmod(histories, jobs)
    return [(job * count + min(job, remainder), count + (job < remainder))
            for job in range(jobs)]


def run_chunk(data_root, metadata, deck, seed, chunk, *, source=SOURCE, next_event=False,
              spectral=False):
    from camera_ace import camera_xsdir

    offset, count = chunk
    config = dict(histories=count, seed=seed, history_offset=offset, coupled=True,
                  source=source, tallies=camera_tallies(next_event, spectral))
    system = pyalea.load_mcnp_string(deck)
    with camera_xsdir(data_root, metadata) as xsdir:
        result = pyalea.transport_run(system, xsdir, config)
    tallies = result["tallies"]
    if result["histories"] != count or any(tally["histories"] != count for tally in tallies):
        raise RuntimeError(f"incomplete transport for histories {offset}..{offset + count - 1}")
    specs = config["tallies"]
    if len(tallies) != len(specs) or any(tally["bin_count"] != len(spec["response"])
                                        for tally, spec in zip(tallies, specs)):
        raise RuntimeError(f"unexpected surface tally layout at history offset {offset}")
    if (next_event or spectral) and any(tally.get("estimator") != spec.get("estimator", "crossing")
                                        for tally, spec in zip(tallies, specs)):
        raise RuntimeError(f"unexpected surface tally estimator at history offset {offset}")
    return dict(history_offset=offset, histories=result["histories"],
                sums=[float(value) for tally in tallies for value in tally["sum"]],
                sums_squared=[float(value) for tally in tallies for value in tally["sum_squared"]])


def pool_rates(chunks, histories, next_event=False, spectral=False):
    """Pool raw history moments and scale the sample mean and its SE to rates."""
    channels = camera_channels(next_event or spectral)
    bins = []
    for (view, _, species, history), spec in zip(channels, camera_tallies(next_event, spectral)):
        edges = spec["energy_edges"]
        for low, high in zip(edges, edges[1:]):
            row = dict(view=view, species=species, history=history)
            if spectral:
                row["estimator"] = spec.get("estimator", "crossing")
            row.update(energy_min_mev=low, energy_max_mev=high)
            bins.append(row)
    completed = 0
    for chunk in chunks:
        if chunk["history_offset"] != completed:
            raise RuntimeError(f"missing or overlapping chunk at history offset {completed}")
        if any(len(chunk[key]) != len(bins) for key in ("sums", "sums_squared")):
            raise RuntimeError(f"unexpected surface tally layout at history offset {completed}")
        completed += chunk["histories"]
    if completed != histories:
        raise RuntimeError(f"completed {completed} of {histories} requested histories")

    for index, row in enumerate(bins):
        total = math.fsum(chunk["sums"][index] for chunk in chunks)
        squared = math.fsum(chunk["sums_squared"][index] for chunk in chunks)
        if not (math.isfinite(total) and math.isfinite(squared) and total >= 0 and squared >= 0):
            raise RuntimeError("invalid moments for {view} {species} {history}".format(**row))
        mean = total / histories
        error = None
        if total > 0 and histories > 1:
            # The exact numerator is nonnegative, with roundoff possible
            # when all histories have the same score.
            residual = max(0., squared - total * mean)
            error = EMISSION * math.sqrt(residual / (histories * (histories - 1)))
        row.update(sum=total, sum_squared=squared, counts_per_s=EMISSION * mean,
                   standard_error_per_s=error)
    return bins


def compare_next_event(analogue_rates, next_event_rates, histories):
    controls = {(row["view"], row["species"], row["history"]): row for row in analogue_rates}
    comparison = []
    for row in next_event_rates:
        view, species = row["view"], row["species"]
        control = controls[view, species, NEXT_EVENT_CONTROLS[species]]
        analogue_error = control["standard_error_per_s"]
        next_event_error = row["standard_error_per_s"]
        gain = None
        if analogue_error is not None and next_event_error:
            # The two estimators have the same normalization and history count.
            gain = (analogue_error / next_event_error)**2
        comparison.append(dict(
            view=view, species=species, histories=histories,
            energy_min_mev=row["energy_min_mev"], energy_max_mev=row["energy_max_mev"],
            analogue_history=control["history"], next_event_history=row["history"],
            analogue_sum=control["sum"], analogue_sum_squared=control["sum_squared"],
            analogue_counts_per_s=control["counts_per_s"],
            analogue_standard_error_per_s=analogue_error,
            next_event_sum=row["sum"], next_event_sum_squared=row["sum_squared"],
            next_event_counts_per_s=row["counts_per_s"],
            next_event_standard_error_per_s=next_event_error, variance_gain=gain))
    return comparison


def solve(data_root, *, histories, seed, jobs, bias_fraction=0., bias_target="assembly",
          next_event=False, spectral=False):
    start = perf_counter()
    next_event = next_event or spectral
    chunks = history_chunks(histories, jobs)
    if not 0 <= seed <= SEED_LIMIT:
        raise ValueError(f"seed must be in 0..{SEED_LIMIT}")
    source = camera_source(bias_fraction, bias_target)
    material_bytes = MATERIAL_FILE.read_bytes()
    metadata = json.loads(material_bytes)["metadata"]
    deck = camera_deck(metadata)
    if len(chunks) == 1:
        results = [run_chunk(data_root, metadata, deck, seed, chunks[0],
                             source=source, next_event=next_event, spectral=spectral)]
    else:
        with ProcessPoolExecutor(max_workers=len(chunks),
                                 mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = [pool.submit(run_chunk, data_root, metadata, deck, seed, chunk,
                                   source=source, next_event=next_event, spectral=spectral)
                       for chunk in chunks]
            results = [future.result() for future in futures]

    rates = pool_rates(results, histories, next_event, spectral)
    analogue_count = len(VIEWS) * len(COMPONENTS)
    rate_output = dict(spectrum=rates) if spectral else dict(rates=rates[:analogue_count])
    report = dict(
        provenance=dict(model="D038 continuous-energy tokamak camera",
                        libalea=pyalea.version(), length_unit="cm", energy_unit="MeV",
                        data_root=str(data_root.resolve()), material_file=MATERIAL_FILE.name,
                        material_sha256=hashlib.sha256(material_bytes).hexdigest(),
                        material_metadata=metadata, mcnp_deck=deck,
                        source=dict(source, emission_per_s=EMISSION), coupled=True,
                        tallies=camera_tallies(next_event, spectral), seed=seed, jobs=len(chunks)),
        histories_requested=histories,
        histories_completed=sum(result["histories"] for result in results),
        chunks=[dict(history_offset=offset, histories=count) for offset, count in chunks],
        **rate_output,
        uncertainty="One source-history standard error. Null for zero score or one history.",
        elapsed_seconds=perf_counter() - start,
    )
    if next_event:
        report["provenance"].update(next_event=True, time_unit="s")
    if spectral:
        report["provenance"]["spectral"] = True
    elif next_event:
        report["next_event"] = compare_next_event(report["rates"], rates[analogue_count:], histories)
        report["next_event_uncertainty"] = (
            "Both estimators use the same source histories. Variance gain is the ratio "
            "of analogue to next-event marginal variances. Gain is null when either standard "
            "error is unavailable or the next-event variance is zero. Assessing the "
            "significance of a rate difference requires the within-history covariance."
        )
    return report


def write_rates(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_root", type=Path, help="directory with the D038 ACE data")
    parser.add_argument("output", type=Path, help="output directory")
    parser.add_argument("--histories", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=9401)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--bias-fraction", type=float, default=0.,
                        help="fraction sampled toward the target sphere, in [0, 1)")
    parser.add_argument("--bias-target", choices=BIAS_TARGETS, default="assembly",
                        help="target the camera assembly or just the detector apertures")
    parser.add_argument("--next-event", action="store_true",
                        help="compare collided next-event disk scores with analogue scores")
    parser.add_argument("--spectral", action="store_true",
                        help="write three energy bands per species (implies --next-event)")
    args = parser.parse_args()
    try:
        report = solve(args.data_root, histories=args.histories, seed=args.seed, jobs=args.jobs,
                       bias_fraction=args.bias_fraction, bias_target=args.bias_target,
                       next_event=args.next_event, spectral=args.spectral)
        report_text = json.dumps(report, indent=2, allow_nan=False)
        args.output.mkdir(parents=True, exist_ok=True)
        if args.spectral:
            write_rates(args.output / "spectrum.csv", report["spectrum"])
        else:
            write_rates(args.output / "rates.csv", report["rates"])
            if args.next_event:
                write_rates(args.output / "next_event.csv", report["next_event"])
        (args.output / "report.json").write_text(report_text + "\n", encoding="utf-8")
    except (OSError, ValueError, RuntimeError, OverflowError, ImportError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Completed {report['histories_completed']} histories. Saved results to {args.output}")


if __name__ == "__main__":
    main()
