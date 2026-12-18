# Spatial refinement of the two-view camera

The detector sees a narrow part of the metal around each bore. Averaging
the scattering source over a large region can therefore change the
secondary signal. We test three changes to the spatial mesh while keeping
the physical camera, source and chord sets fixed.

## What the sweep established

All eight baseline solves reproduced the archived D039d channel rates.
**Seed 9408 reached the 500-iteration limit on all three refinements.**
This prevents an eight-set estimate of the spatial shift. The [forward solver](../../src/transport/random_ray_iteration.c)
runs neutrons first, applies the 500-iteration cap to each stage and
reports the sum. A failure at exactly 500 iterations therefore occurred
in the neutron stage. No photon rate is available for that solve.
The residual checks the maximum change across active moments divided
by their maximum absolute value, with a tolerance of 10⁻¹³.

![Per-seed percentage changes for each refinement, with nonconvergence marked N](shifts.png)

The largest observed change was in lower-view collided neutrons in
[14, 14.2) MeV for seed 9403. Splitting z increased the rate by
0.116 counts/s (6.97%). Splitting both axes increased it by 0.129
counts/s (7.78%). The largest observed absolute x-only change across
all channels was 0.87%. These are individual observations. In particular,
vertical shifts near the neutron line changed sign between chord sets.

| Mesh | Converged | Iterations on success | Median solve time (s) | Median peak RSS (MiB) |
|---|---:|---:|---:|---:|
| Base | 8/8 | 48–89 | 132.5 | 58.0 |
| Vertical | 7/8 | 48–57 | 172.3 | 62.7 |
| Along bore | 7/8 | 48–69 | 247.7 | 62.8 |
| Both | 7/8 | 49–302 | 513.6 | 84.2 |

The medians include failed attempts. Time covers the forward detector
call. Peak resident memory covers the whole worker process. These are
observations under shared CPU load on a Linux i7-8550U machine with
Python 3.11.2. Each solve ran in a fresh process with one transport
and one BLAS thread. The three original meshes ran with up to six
workers. The x-only check used up to three additional workers. Changing
load and iteration counts limit comparisons of wall time across meshes.

A [separate pilot](pilot.jsonl) used seed 9401 and 4,096 chords.
The base, vertical and combined meshes all hit the iteration limit.
At 32,768 chords those same cases converged in 48, 48 and 49 iterations.

## Doubling the chord count for seed 9408

At 65,536 chords the base, vertical and along-bore solves converged in
47, 76 and 80 iterations. The 291-region mesh again reached the neutron
limit at 500. The first process for that mesh terminated without
returning a result. The [run log](double_attempts.jsonl) includes its
completed retry. The [channel comparison](double_channels.csv) leaves
those rates blank. Doubling the chord count helped both 147-region
meshes on this seed. It did not ensure convergence on the finer mesh.

Before another large sweep, measure neutron residuals by iteration
and the number and weight of chords visiting each region. Check
whether a few regions dominate the change in the neutron field.

## Meshes

The [camera](../../examples/python/03_random_ray_camera.py) contains a
panel and a collimator with two horizontal bores. Its six layers along x
each contain a central strip and an outer cell. The CSG clips the metal
to the space outside the bores. All coordinates below are in cm.

| Level | Regions | Spatial mesh |
|---|---:|---|
| `base` | 75 | Original six z intervals in each of 12 metal cells |
| `z2` | 147 | Bisect every z interval at its midpoint |
| `x2` | 147 | Bisect each x layer and keep the original z intervals |
| `x2z2` | 291 | Bisect both x layers and z intervals |

The counts include the same two plasma regions and one vacuum region
at every level. The original z edges are −1.5, −0.85, −0.45, 0, 0.45,
0.85 and 1.5. The original x edges are 4.5, 4.75, 5, 5.375, 5.75, 6.125
and 6.5. In y, the central strip extends from −0.42 to 0.42 and the
outer cell combines the two remaining strips out to ±1.2. The refined
meshes use [Python refinement boxes](../../bindings/python/README.md)
without changing any CSG surfaces.

## Comparison

We use the [D040 Compact solver](../d040/README.md) with 24 neutron
and 30 photon groups, P9 neutron scattering, P4 photon scattering and
P0 prompt production. The plasma emits 10⁶ isotropic 14.1 MeV neutrons/s.
Each detector uses two radial and four azimuthal points on the disk,
16 cosine bins and 32 azimuths in direction. Each solve scores three
energy bands per species and view. We subtract the folded direct Green
response from the neutron rate to isolate scattered neutrons. Every
photon is secondary. Rates are integrated over each band in counts/s.

Seeds 9401–9408 each generate 32,768 chords. The solver draws the
chords before splitting tracks at mesh boundaries. The same seed, focus
and sampling sphere therefore give the same physical chords across
levels. The [attempts](attempts.jsonl) cover four meshes per seed. The
[per-channel table](channels.csv) shows each refined rate minus the
base rate for the same seed. A failed solve leaves the rate and derived
differences blank. The figure scales each shift by that seed’s base rate.

We retain both [D041e continuous-energy Monte Carlo](../d041e/README.md)
estimates and their source-history standard errors. The last columns
give each Monte Carlo estimate minus the corresponding Random Ray rate.
These individual differences include chord sampling variation. A single
chord set cannot estimate its own sampling error.

For a complete sweep, subtract rates within each seed before taking the
mean and sample standard deviation divided by √8. This retains the
correlation between meshes. We withhold a paired mean if a required
solve fails, following D039d.1. We also keep the higher chord count
separate. Changing the chord count changes the boundary between the
uniform and focused samples.

## Reproduce

Build the Python extension with the box binding. From the repository
root, with that package on `PYTHONPATH`, run the following in a fresh
output directory. The study reads the [master](../d039d/p7.json),
[neutron](../d039d/neutron_p11.json) and [photon](../d039d/photon_p11.json)
packages already in the repository. No local ACE files are needed.

```sh
out=build/camera-spatial
python3 examples/python/camera_spatial.py "$out" --all-levels \
    --ray-count 32768 --sets 8 --seed 9401 --jobs 6
python3 tests/reference/camera_spatial_attempts.py "$out/attempts.jsonl" > "$out/channels.csv"
python3 tests/reference/plot_camera_spatial_attempts.py "$out/attempts.jsonl" "$out/shifts.png"
```

If any solve fails, the runner returns a nonzero exit code and keeps
`attempts.jsonl`. Run the two analysis commands separately in that
case. They also work with the archived log. Only the plot needs
Matplotlib. For the seed 9408 check, use a fresh directory, replace the
sampling arguments with `--ray-count 65536 --sets 1 --seed 9408` and
pass `--double` to the table script.

If all solves converge, the runner also writes `rates.csv`. For
the original three-level sequence, omit `--all-levels` and use
`tests/reference/compare_camera_spatial.py rates.csv > comparison.csv`
followed by `tests/reference/plot_camera_spatial.py comparison.csv shifts.png`.
To compare both 147-region meshes against the base, pass `--axes-only`
to the runner, comparator and plotter. These aggregate comparisons
require all eight sets of 32,768 chords and verify each baseline
component against D039d.
