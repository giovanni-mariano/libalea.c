# Two-view camera with continuous-energy transport

This benchmark measures the number of accepted crossings per second
for 10⁶ isotropic 14.1 MeV source neutrons/s. It uses the simplified
centimetre-scale camera. Both detectors have unit efficiency. The upper
and lower rates should agree in expectation by reflection symmetry.

## Results from 100 million histories

All entries are counts/s ± one sampling standard error. The direct
Random Ray value has no between-set variation.

| View | Signal | Continuous-energy Monte Carlo | Random Ray |
|---|---|---:|---:|
| Upper | Direct neutrons | 31.06 ± 0.56 | 30.973 |
| Lower | Direct neutrons | 30.81 ± 0.56 | 30.973 |
| Upper | Collided neutrons | 2.85 ± 0.17 | 2.604 ± 0.080 |
| Lower | Collided neutrons | 2.76 ± 0.17 | 2.541 ± 0.113 |
| Upper | All neutrons | 33.91 ± 0.58 | 33.577 ± 0.080 |
| Lower | All neutrons | 33.57 ± 0.58 | 33.514 ± 0.113 |
| Upper | Photons | 0.780 ± 0.088 | 0.838 ± 0.010 |
| Lower | Photons | 0.850 ± 0.092 | 0.804 ± 0.019 |

Monte Carlo scored 285 and 276 collided neutron crossings. Its rates
exceed Random Ray by 0.246 and 0.219 counts/s. Taking the two methods'
sampling errors in quadrature gives differences of 1.32 and 1.09
standard errors. The common sign deserves a closer look with more precise
secondary scores. The dominant direct signal masks this difference in
the totals.

Only 78 and 85 photons reached the detectors. Relative standard errors
are about 11%, so the comparison cannot resolve a 1% photon discrepancy.
At the observed hit rates, reaching 1% relative Monte Carlo uncertainty
by brute force would require roughly 12–13 billion source histories.
This estimate assumes the same variance per history.

## Reproduce the comparison

Build PyAlea from this checkout and make the package importable. Set
`DATA_ROOT` to the directory containing `Lib80x/xsdir` and
`eprdata14/eprdata14/xsdir` and their referenced ASCII ACE files.
Run from the repository root.

```sh
python3 examples/python/camera_continuous.py "$DATA_ROOT" build/camera-ce \
    --histories 100000000 --seed 9401 --jobs 6
python3 tests/reference/compare_camera.py build/camera-ce/rates.csv \
    > build/camera-ce/comparison.csv
python3 tests/reference/camera_direct.py
```

The [driver](../../examples/python/camera_continuous.py) writes
`report.json` with the geometry, source, table identifiers, material
package hash, detector definitions, history ranges and elapsed time.
The [raw rates](rates.csv) include sums and sums of squares accumulated
over complete source histories. Each worker loads its own tables and
runs a disjoint range of history IDs at the same seed. A one-process
run and a two-process run gave identical rates and moments for the first
100,000 histories. Reducing the history count is useful for a smoke test.
An empty error field indicates insufficient information to estimate
uncertainty.

## What the two methods share

The plasma fills a torus with major radius 3 cm and minor radius 1 cm.
The continuous-energy sampler draws points uniformly in volume, including
the cylindrical Jacobian R. Both models use the same steel and tungsten
regions and two cylindrical bores. Monte Carlo merges adjacent cells
of identical composition and treats the plasma as void during flight.
The [material package](../tokamak_camera_materials.json) supplies the
isotope number densities in atoms/(barn cm) and the Lib80x and eprdata14
table identifiers. Monte Carlo uses the original pointwise data.

Each disk at x = 6.7 cm, y = 0 and z = ±0.45 cm has radius 0.13 cm
and accepts particles with direction cosine along +x of at least 0.965.
The neutron window is [0.1, 14.2) MeV and the photon window is [0.1, 20)
MeV. These limits apply at the detector. Continuous-energy transport can
follow particles outside the group grid and score their descendants.
The two solvers also differ in their treatment of scattering, production
and spatial averaging. They share libalea geometry and evaluated data,
so this comparison cannot exclude common errors.

## Reading the results

The [comparison](comparison.csv) uses the [D039d neutron](../d039d/neutron/rates.csv)
and [photon](../d039d/refine/rates.csv) runs at 32,768 chords per set.
For neutrons, sum the three energy bands within each P9 set before
computing the mean and standard error. For photons, use the broadband
row with P9 neutron transfer, P4 photon transfer and P0 prompt production.
The eight chord sets use seeds 9401–9408. Their variation measures
sampling uncertainty only. The direct Random Ray term is deterministic
at fixed aperture quadrature.

The [independent direct check](../../tests/reference/camera_direct.py)
samples 50 million source and aperture point pairs using NumPy. It
integrates the projected solid angle and exponential transmission through
the two slabs, subtracting both bore intersections analytically. The
macroscopic totals at 14.1 MeV are 0.2197530 and 0.3394472 cm⁻¹ from
summing number density times pointwise total cross section. The estimate
is **31.0014 ± 0.0101 counts/s** per view. The D039d quadrature with
16 × 32 directions gives 30.9730. The original D038 calculation with
48 × 64 directions gives 31.0052. The two multigroup cases also use
different energy grids and material packages.
