# Next-event estimates for the two-view camera

The [D041b camera](../d041b/README.md) emits 10⁶ isotropic 14.1 MeV
neutrons/s from a uniform torus. This run uses the same nuclear data
and disk acceptance. It scores each secondary signal two ways on the
same source histories. The source is sampled without directional bias.

## Results from 20 million histories

Each rate is in counts/s ± one source-history standard error. The gain
is the variance of the ordinary crossing estimate divided by the variance
of the next-event estimate. The two columns use identical histories.

| View | Signal | Ordinary crossing | Next event | Variance gain |
|---|---|---:|---:|---:|
| Upper | Collided neutrons | 3.000 ± 0.387 | 2.725 ± 0.119 | 10.68× |
| Lower | Collided neutrons | 2.700 ± 0.367 | 2.635 ± 0.118 | 9.62× |
| Upper | Photons | 0.900 ± 0.212 | 0.865 ± 0.047 | 20.64× |
| Lower | Photons | 0.900 ± 0.212 | 0.800 ± 0.039 | 29.89× |

The ordinary photon tallies recorded just 18 hits in each view. Their
relative standard error was 23.6%. Next-event estimates reached 5.4%
and 4.9%. Collided neutrons reached 4.35% and 4.50%. The figures show
the scale of improvement for this camera. The small number of ordinary
hits limits the precision of the variance ratios.

Scoring both estimators took 82.78 seconds with four processes, compared
with 79.04 seconds for the earlier [D041c control](../d041c/README.md).
These single timings include data loading and reflect shared machine
load. The table reports variance gains at fixed history count.

The ordinary and next-event scores within this run are correlated.
For an independent statistical comparison, use [D041b](../d041b/comparison.csv)
with 100 million histories and seed 9401. The four next-event rates
are within 0.86 combined standard errors of that analogue run. They
also differ from the D039d Random Ray rates by less than one combined
sampling standard error. Combine independent standard errors in
quadrature. The methods share evaluated data and geometry code, and
the current precision cannot establish percent-level accuracy.

## Reproduce

Build the Python binding and set `DATA_ROOT` to the directory containing
the Lib80x and eprdata14 libraries described in D041b. From the repository
root run

```sh
export ALEA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 examples/python/camera_continuous.py "$DATA_ROOT" build/camera-next \
  --histories 20000000 --jobs 4 --seed 9411 --next-event
```

The [comparison](next_event.csv) contains sums, sums of squares, rates,
standard errors and variance ratios. The eight ordinary rows in
`rates.csv` reproduced the D041c control at the same seed and history
count byte for byte. `report.json` includes the source, material and
tally definitions, process ranges and elapsed time.

## What is sampled

At a collision the sampled energy and polar angle of each outgoing
particle are retained. The [conditional azimuth sampler](../../src/transport/next_event_angle.h)
draws a direction on the arc that can reach the sphere enclosing the
detector. Only paths that intersect the actual disk within its acceptance
contribute. The [path calculation](../../src/transport/next_event_path.h)
uses the probability of reaching the disk without another collision.
See the [scoring convention](../../docs/TRANSPORT_TALLIES.md#next-event-estimation-for-collided-disk-current)
for the weight and boundary handling.

This approach uses the azimuthal symmetry of the collision kernels.
It keeps the sampled polar anisotropy of fast neutrons and any correlation
between polar angle and outgoing energy. It still samples the reaction,
multiplicity, energy, polar angle and later collisions. A cone that misses
the aperture contributes zero. The primary uncollided signal remains a
separate observable.

## Checks

A numerical check placed a disk of radius 0.13 cm perpendicular to the
line from the emission point to its center, 3 cm away. For a directional
density (1 + b μ)/(4π) and center angle β from the incident axis, the
exact hit probability is (1 − c) [1 + b (1 + c) cos β / 2] / 2, where
c = 3 / √(3² + 0.13²). A sweep over two million polar midpoints with
azimuths from a golden-ratio sequence agreed within
0.05% for b = 0 and 0.8 at β = 0°, 45°, 90°, 135° and 180°.

The [slab regression](../../tests/integration/test_next_event.c) exercises
both species, history replay and a reflected path. The path tests check
exponential transmission and reuse of unresolved resonance probability
table draws across adjacent cells of the same material.
