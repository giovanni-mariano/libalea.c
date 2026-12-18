# Two-view camera spectra

How well does multigroup Random Ray reproduce the energy distribution
of the secondary signal? We use the [D041b camera](../d041b/README.md)
with 10⁶ isotropic 14.1 MeV source neutrons/s. The detectors count
accepted crossings with unit efficiency. The direct neutron peak alone
contributes about 31 counts/s per view, so we exclude uncollided neutrons
from the comparison. Every photon descends from a source neutron.

![Energy bands for collided neutrons and secondary photons in both views](spectrum.png)

Each point gives counts/s integrated over a band, including its lower
edge and excluding its upper edge. Neutron rates use a logarithmic axis.
The bars show one sampling standard error (SE).

## What changed on repeating the run?

The largest initial difference was in the lower view’s [10, 14) MeV
neutron band. Random Ray gave 0.09686 ± 0.00266 counts/s. Monte Carlo
gave 0.07164 ± 0.01235 and then 0.08984 ± 0.01756 counts/s in a
[second 20-million-history run](repeat.csv) with seed 9412. The gap
fell from 2.00 to 0.40 combined SEs. Raising the neutron order changed
the Random Ray result by only +0.000003 ± 0.000030 counts/s in this band.

The [repeat comparison](repeat_comparison.csv) uses the same Random Ray
results. Its largest absolute difference in SE units was 1.54 for
upper-view photons below 0.5 MeV. The repeat tests Monte Carlo sampling
variability. It cannot rule out a common bias.

## Sampling and angular order

The [Monte Carlo scores](spectrum.csv) use 20 million histories with
seed 9411 and no source bias. Ordinary crossings and [next-event
estimates](../d041d/README.md) share histories. Summing the three
bands reproduces each D041d broadband rate to within 10⁻¹² counts/s.
Use the broadband run for the uncertainty of a sum because a history
can contribute to multiple bands.

The [comparison](comparison.csv) uses the next-event estimates and
eight independent sets of 32,768 Random Ray chords (seeds 9401–9408).
For [neutrons](../d039d/neutron/rates.csv) we take the scattered P9
rate. For [photons](../d039d/refine/rates.csv) we take the total P4
rate with P9 neutron scattering. The Random Ray SE is the sample
standard deviation across sets divided by √8. Each z value is Monte
Carlo minus Random Ray divided by the two independent SEs combined
in quadrature. The twelve comparisons share histories and chord sets.
These values describe the differences without defining a pass threshold.

The order shift is the mean paired change on the same chord sets,
from P9 to P11 for neutron scattering or P4 to P9 for photon scattering
at fixed neutron P9. The largest absolute change was −0.00790 ± 0.00317
counts/s for lower-view neutrons in [14, 14.2) MeV. This check covers
only scattering order. Spatial and energy discretization, prompt photon
emission and transport below the group cutoff remain possible sources
of differences. Both calculations share geometry and nuclear data.

## Reproduce

Use the [D041b ACE data and Python setup](../d041b/README.md). Only
the plot needs Matplotlib. From the repository root run

```sh
export ALEA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=build/camera-spectrum
python3 examples/python/camera_continuous.py "$DATA_ROOT" "$out" \
    --histories 20000000 --jobs 4 --seed 9411 --spectral
python3 tests/reference/compare_camera_spectrum.py "$out/spectrum.csv" > "$out/comparison.csv"
python3 tests/reference/plot_camera_spectrum.py "$out/comparison.csv" "$out/spectrum.png"
```

The two postprocessing commands also work with `out=plan/d041e`
without local ACE files.

To reproduce the repeat, change the output directory and use seed
9412. Its `spectrum.csv` and `comparison.csv` are archived here as
`repeat.csv` and `repeat_comparison.csv`.
