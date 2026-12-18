# Directional source bias for the two-view camera

The [D041b camera](../d041b/README.md) emits 10⁶ isotropic 14.1 MeV
neutrons/s from a uniform torus. This study changes only the distribution
used to sample initial directions. The original source, material data,
transport and detector responses are unchanged.

**Use aperture targeting for the direct neutron signal.** At a 10% bias
fraction it reduced the direct neutron variance per history by about
26×. The gain after accounting for runtime was about 10×. Neither target
gave a consistent improvement per second for collided neutrons or
photons. Keep analogue sampling as the default.

## Efficiency by signal

Each cell gives the upper and lower view in that order. Gains above
one favor biasing. The two configurations differ in both target and
fraction, so the results compare configurations and do not isolate
the effect of target size.

| Signal | Assembly, per history | Assembly, per time | Apertures, per history | Apertures, per time |
|---|---:|---:|---:|---:|
| Direct neutrons | 2.55 / 2.70 | 0.68 / 0.71 | 26.90 / 25.74 | 10.46 / 10.01 |
| Collided neutrons | 2.63 / 2.08 | 0.70 / 0.55 | 1.59 / 1.44 | 0.62 / 0.56 |
| All neutrons | 2.56 / 2.64 | 0.68 / 0.70 | 11.50 / 10.88 | 4.47 / 4.23 |
| Photons | 3.42 / 4.49 | 0.91 / 1.19 | 1.44 / 1.44 | 0.56 / 0.56 |

[Assembly results](assembly.csv) and [aperture results](apertures.csv)
include rates and one standard error in counts/s. For example, the
aperture run gave direct rates of 30.02 ± 0.78 and 29.78 ± 0.77 counts/s.
The independent point-to-disk integral gives 31.001 ± 0.010 counts/s.
Across the eight signals and two configurations, the largest difference
from the [100-million-history analogue run](../d041b/rates.csv) was
approximately 1.26 combined standard errors. This is a consistency check.
Signals share histories, and the secondary scores have large uncertainties.

For sample mean standard error s, completed histories N and elapsed
seconds t, the per-history gain is the analogue value of N s² divided
by its biased value. The time gain uses t s² in the same ratio. Each
history includes its descendants. Use the total neutron row directly
to retain covariance between direct and collided scores.

| Run | Histories | Seed | Fraction | Elapsed seconds |
|---|---:|---:|---:|---:|
| Analogue control | 20,000,000 | 9411 | 0 | 79.04 |
| Assembly | 4,000,000 | 9412 | 0.25 | 59.71 |
| Apertures | 2,000,000 | 9413 | 0.10 | 20.32 |

These are single runs on a shared machine with four worker processes.
Elapsed time includes worker startup and ACE loading. Other work ran
concurrently, so timings are indicative. The control recorded only
18 photons per view. A few highly weighted off-axis paths can change
a secondary rate and its estimated variance substantially.

## Check that descendants carry the source weight

As a separate check, enlarge the disk at (6.7, 0, 0) cm to radius
3 cm, accept the entire incoming hemisphere and all energies, and tally
only collided neutrons and photons. With 30,000 histories, assembly
fraction 0.25 and seed 9415, changing the initial weight from 1 to 2.5
scaled both sums by 2.5 and both sums of squares by 6.25 to within
10⁻¹³ relative error. The wider acceptance supplies enough secondary
crossings to test weight propagation. The benchmark above uses the
original 0.13 cm disks.

## Reproduce

Use the Python binding and ACE directory layout from D041b. Run from
the repository root with `DATA_ROOT` pointing to the libraries.

```sh
export ALEA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 examples/python/camera_continuous.py "$DATA_ROOT" build/analogue \
  --jobs 4 --histories 20000000 --seed 9411
python3 examples/python/camera_continuous.py "$DATA_ROOT" build/assembly \
  --jobs 4 --histories 4000000 --seed 9412 --bias-fraction 0.25 --bias-target assembly
python3 examples/python/camera_continuous.py "$DATA_ROOT" build/apertures \
  --jobs 4 --histories 2000000 --seed 9413 --bias-fraction 0.1 --bias-target apertures
for target in assembly apertures
do
  python3 tests/reference/compare_camera_bias.py build/analogue/report.json \
    "build/$target/report.json" > "build/$target.csv"
done
```

The assembly sphere is centered at (5.5, 0, 0) cm with radius √4.69 cm.
It encloses the panel, collimator and disks. The aperture sphere is
centered at (6.7, 0, 0) cm with radius 0.58 cm. It encloses both disks.
The [mixture weights](../../docs/FIXED_SOURCE_WORKFLOW.md#biasing-an-isotropic-source-toward-a-sphere)
account for directions that either sampling branch can generate.
An isotropic component keeps tracks that initially miss the sphere
and later scatter into a detector. A source point inside the assembly
sphere retains its original isotropic distribution.
