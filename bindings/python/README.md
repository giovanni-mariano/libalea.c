<!--
SPDX-FileCopyrightText: 2026 Giovanni MARIANO

SPDX-License-Identifier: MPL-2.0
-->

# pyAlea native bindings

This directory builds the native Python interface to libalea. The package is
named `pyalea`; its implementation extension is the private module
`pyalea._alea`. It uses only headers from `include/` and statically links the
complete libalea archive.

The release archives are intended for applications to bundle inside their
platform-specific distributions. They are tied to a CPython ABI,
operating system, architecture, and the platform baseline used by the release
builder. Installing NumPy is still required at runtime. The package includes a
`py.typed` marker and a public type stub; native names remain available through
`pyalea._alea`, while `pyalea.__all__` is explicitly maintained.

One archive is released per CPython ABI and platform, covering CPython
3.12–3.14. Separate archives are not needed for each NumPy minor release. The
extension is built against the oldest practical NumPy 2.x release for each
Python version: 2.0.2 for Python 3.12, 2.1.3 for Python 3.13, and 2.3.3
for Python 3.14. Every artifact is tested against the
latest compatible NumPy 2.x release without rebuilding the extension.
Consumers should currently declare `numpy>=2.0,<3`; Python's package
resolver will select a newer NumPy where an older release does not support that
Python version.

## Programmatic fill transforms

Named and inline transforms are separate because named transforms replace a
caller-selected ID, while inline transforms are deduplicated and receive an
automatically assigned ID. Both return the ID accepted by `System.set_fill()`:

```python
transform_id = system.add_transform(10, (5.0, 0.0, 0.0))
system.set_fill(cell_index, universe_id, transform=transform_id)

inline_id = system.add_inline_transform(
    (5.0, 0.0, 0.0), cell_id=cell_id, role="fill"
)
```

Set `degrees=True` when rotation entries are MCNP angles instead of direction
cosines. Transform sequences use the MCNP displacement, optional rotation, and
optional trailing direction flag accepted by libalea.

Models can also be exported without a temporary path:

```python
mcnp_text = system.export_mcnp_string()
openmc_xml = system.export_openmc_string()
serpent_text = system.export_serpent_string()
alea_xml = system.export_alea_string()

native_system = pyalea.load_alea("model.alea.xml")
```

## Paged slice error analysis

Use one native query for all pages of a required validation rectangle:

```python
with system.slice_error_query(
    origin, normal, up, view_bounds, required_bounds,
    tile_columns=8, tile_rows=8,
) as query:
    for index in range(query.page_count):
        page = query.run_page(index)
        consume(page["receipt"], page["intervals"],
                page["regions"], page["unresolved"])
```

Pages may be requested in any order. Their receipts share a process-local
`query_id`; each result remains a Python-owned snapshot after the query closes.
The query keeps the system alive and rejects pages after a geometry change.
Keep the system unchanged while a page is running. The query holds Python's
GIL during each bounded page call to prevent concurrent Python mutation.
`System.slice_error_page()` remains a convenience call for one page and creates
a fresh native query each time.

## Random Ray diagnostics

For an end-to-end example, start with the
[two-view tokamak diagnostics notebook](../../examples/python/08_tokamak_diagnostics.ipynb).
It uses the [processed material data](../../plan/tokamak_camera_materials.json)
to calculate neutron and gamma rates, then reuses Green functions to vary
the plasma profile. A separate synthetic model illustrates spatial response
and absorption sensitivity. Use a kernel with the current PyAlea build,
NumPy and Matplotlib. From the repository root, launch JupyterLab with

```sh
python3 -m jupyterlab examples/python/08_tokamak_diagnostics.ipynb
```

For an inverse problem, open the
[fan camera reconstruction notebook](../../examples/python/09_fan_camera_reconstruction.ipynb).
It builds a different camera with eleven angled bores, scores neutrons
and photons separately and fits the emission in eight horizontal plasma
bands. The notebook uses [fan_camera.py](../../examples/python/fan_camera.py)
for geometry and transport inputs and [fan_inversion.py](../../examples/python/fan_inversion.py)
for the source basis and nonnegative fit. Run it from a checkout with the
same Python environment as notebook 08. The fit requires only NumPy.

The [camera example](../../examples/python/03_random_ray_camera.py) builds a toroidal
source, two collimator bores and four detector responses. It uses synthetic
multigroup data and only requires PyAlea and NumPy. From the repository root
with the same Python interpreter used to build the extension, run

```sh
make -C bindings/python -j4
export PYTHONPATH="$PWD/bindings/python/build/$(python3 bindings/python/scripts/config.py value python-tag)-$(python3 bindings/python/scripts/config.py value platform)/package"
python3 examples/python/03_random_ray_camera.py output
python3 examples/python/03_random_ray_camera.py output --reuse --emission 1e14
```

The first command running the example writes `output/camera.grn` and
`output/profiles.csv`. The second reads the same matrix and replaces the
CSV with rates for 101 plasma profiles at the specified total emission
in fast neutrons/s. It runs no transport. Two independent chord sets keep
the example short. Use more for a sampling uncertainty study.

For an interactive version, install JupyterLab, Matplotlib and ipywidgets
in the environment used to build PyAlea. From the repository root, run

```sh
python3 -m jupyterlab examples/python/04_camera_diagnostics.ipynb
```

From an extracted archive, open `examples/04_camera_diagnostics.ipynb`.
Keep `03_random_ray_camera.py` and `camera_study.py` beside the notebook.
Choose **Run All**. Adjust the fraction of emission above the midplane,
total emission, detector channel and extra fast absorption. **Check with
transport** compares the linear estimate with a fresh forward solve.
Without ipywidgets, edit `initial` and rerun the controls cell.

For spatial Green functions, open [05_plasma_green.ipynb](../../examples/python/05_plasma_green.ipynb)
beside the camera notebook. The adjoint solve produces response coefficients
for 88 toroidal source bins. Select the emitted group and plot direct,
scattered or total counts per emitted particle. The example folds a Gaussian
emission density with these coefficients and the clipped bin volumes.
For axisymmetric volumetric emissivity, the same notebook compares the
toroidal mean and the poloidal kernel. The camera helper expects the last
two axes of its input to be Z and R.

```python
from camera_study import plasma_green, poloidal_kernel

gf = plasma_green()
mean = (gf["direct"] + gf["scattered"])[..., 0]  # fast neutron emission
kernel = poloidal_kernel(mean)                    # counts cm per particle
# For a source density q[z, r] in particles per cubic cm per second
# rates = (kernel * q * gf["areas"]).sum(axis=(-2, -1))
```

The example helper uses this camera's circular plasma boundary. For
other geometries, compute the area and volume of each actual source bin.

To check camera opacity and numerical convergence, open
[06_camera_validation.ipynb](../../examples/python/06_camera_validation.ipynb).
Keep `camera_validation.py` with the other camera helpers. This notebook
also needs SciPy for its independent Sobol reference. Select **Run All**
after rebuilding PyAlea and restarting the kernel. The study compares
the upper neutron channel with an analytic calculation of bore lengths
and separates disk, angular, spatial and random sampling effects.

### Camera with evaluated group data

With PyAlea and NumPy on the Python path, run this from the repository root.

```sh
python3 examples/python/07_material_camera.py plan/tokamak_camera_materials.json build/material-camera
```

The [D038 camera](../../examples/python/07_material_camera.py) uses the
two views from example 03 with a steel surrogate and tungsten. The
[material file](../../plan/tokamak_camera_materials.json) contains the
processed coefficients, so the example does not need the ACE libraries.
See the [generation instructions](../../tests/nucdata/README.md#camera-materials)
to rebuild the file. The isotropic source emits one million 14.1 MeV
neutrons per second uniformly across both halves of the torus.

Read `rates.csv` for direct, scattered and total rates in counts/s for
each view and species. The scattered gamma signal includes prompt
neutron-induced photons. The ideal detectors accept all retained groups
of their species with unit efficiency. The standard errors describe
variation across independent ray sets. Increase `--sets` and
`--ray-count` for a sampling study. The default two sets are a smoke test.

`report.json` records the inputs and forward versus adjoint checks.
Use `pyalea.green_matrix_read` on `camera.grn` to reuse the detector rows.
For example, compare equal emission from the lower and upper plasma halves.

```python
import numpy as np
import pyalea

matrix = pyalea.green_matrix_read("build/material-camera/camera.grn")
profiles = np.zeros((2, *matrix["direct"].shape[1:]))
for half in range(2):
    profiles[half, half, 0] = 1e6 / matrix["volumes"][0, half]
print(pyalea.green_matrix_fold(matrix, profiles)["mean"])
```

The columns are upper neutron, upper gamma, lower neutron and lower gamma.
The first five incident groups are neutrons and the last six are photons.

#### D039c spectral camera

Pass `--spectral` with a coarse, intermediate or fine D039c material file.
Use the D038 file to run the coarse spectral case.

```sh
python3 examples/python/07_material_camera.py plan/tokamak_camera_materials.json build/d039c-coarse --spectral
```

The three accepted transport grid pairs have 5 neutron and 6 photon groups,
12 neutron and 8 photon groups, or 24 neutron and 16 photon groups. Use P1
material data collapsed with flat energy weighting, with the D038 materials
and coefficients in cm⁻¹. The monoenergetic 14.1 MeV source goes in the
containing neutron group. Its zero-based index is 0 for coarse, 1 for
intermediate and 3 for fine, where the bounds are 14.075–14.125 MeV.

Each view scores the same five neutron and six photon measurement bins on
every grid. In each bin the response sums all contained transport groups
with unit efficiency. The 22 detector rows are ordered upper neutron, upper
photon, lower neutron and lower photon, with descending energy within each
species. The source group axis of `camera.grn` follows the transport grid.
To fold a new 14.1 MeV source, use the `source.group_index` in the matrix
metadata when building the density array in the example above.

The matrix metadata and `report.json` list the detector bounds in MeV as
`[low, high]`, the response vectors and the source group. Each bin has
direct, scattered and total rates in `rates.csv` and forward–adjoint checks
for every chord set in `report.json`. The spectral solve uses a source
iteration tolerance of `1e-13` for the weak bins. The report also includes
solve wall time and, on Linux and macOS, the peak resident memory of the
process in bytes.

#### D039c.1 Lowest photon group split

```sh
python3 examples/python/camera_photon_split.py plan/d039c/fine.json build/d039c-photon-split \
    --sets 4 --ray-count 4096 --seed 9401
```

The script starts from the D039c fine P1 package with flat collapse spectra.
It writes `merged.json` with the 0.3 MeV photon edge removed. For P0 and P1,
it sums the two outgoing photon groups in the prompt and photon transfer
blocks. It averages the two incident photon rows, totals and excess
coefficients by their interval widths. The neutron blocks and groupwise
prompt production are preserved.

The two cases use the same chord seeds, a uniform 14.1 MeV neutron source
and 16 × 32 aperture directions. Each view scores photons from 0.1 to 0.5
MeV with unit efficiency. The script checks zero direct response and
forward–adjoint agreement for both cases and views on every seed.

`rates.csv` gives merged and split rates and their difference in counts/s
for each seed and view. `summary.json` records the run settings, input and
merged file hashes, reciprocity residual and paired statistics. Differences
are split minus merged. Their standard error is the sample standard
deviation of the per-seed differences divided by the square root of the
number of pairs. For one pair, the standard error is `null`. Repeat the
command with the same fine package, seed and run settings to replay the
comparison.

#### D039c.2 Low-energy photon grids

```sh
python3 examples/python/camera_photon_grid.py plan/d039c/photon_grid/master.json build/d039c-grid \
    --sets 4 --ray-count 4096 --seed 9401
```

By default the script runs all five grids. Use `--grid 2`, `4`, `8`, `16` or
`adaptive8` to select one. The labels give the number of photon groups from
0.1 to 0.5 MeV. The P1 master uses flat collapse spectra, the 24 D039c fine
neutron groups, the same photon edges above 0.5 MeV, and 16 equal photon
intervals with edges `i / 40` MeV for integer `i` from 20 down to 4. The
reference study uses D039c material seeds 4101, 4102 and 4103, four draws per
energy node and 1024 draws for neutron production in the source group.
Independent realizations can supply other unsigned 64-bit material seeds and
positive 32-bit draw counts. Omit `source_neutron_samples` when the source
group uses the same sampling as the other neutron groups.

The uniform grids retain the 0.3 MeV edge. `adaptive8` starts with that edge
and bisects the interval with the largest range of log tungsten total cross
section until there are eight intervals. Ties go to the higher-energy
interval. Coarsening averages incident photon coefficients by interval width
and sums outgoing photon coefficients in the prompt and photon transfer
blocks. Both angular moments, all neutron coefficients and total prompt
production are preserved.

The script uses the two D039c.1 views with 16 × 32 directions and scores
0.1–0.3 and 0.3–0.5 MeV photons in each view. It checks zero direct response
and forward–adjoint agreement for every measurement and seed.
`rates.csv` records the forward rate in counts/s and the two scattered Green
coefficients for the 14.1 MeV source group, in counts per emitted neutron.
Multiply each coefficient by its half's emission rate in
`summary.json` and sum the two products to replay a bin rate.

`summary.json` records the master hash and material provenance, selected
edges, transport settings, reciprocity residuals and solve wall time. On
Linux and macOS it includes peak process RSS in bytes. When all grids run,
it reports mean grid-minus-16 differences and standard errors for the
0.1–0.5 MeV totals in each view and for their sum. Each total and difference
is formed within one shared chord set before estimating the standard error.
One set gives a `null` standard error.

#### D039d Angular-order comparison

~~~sh
python3 examples/python/camera_angular.py plan/d039d/p7.json build/d039d \
    --sets 4 --ray-count 8192 --seed 9401 \
    --cosine-bins 16 --direction-azimuths 32 --max-iterations 500
~~~

The [saved master](../../plan/d039d/p7.json) is a P7 material package on the D039c low16 grid with 24
neutron groups, 30 photon groups and flat collapse weights. The program
runs P1, P3, P5 and P7 by default. Pass `--order 1`, `3`, `5` or `7` to
run one order. Each case takes planes 0 through the selected order from
the same neutron, prompt and photon transfer blocks. Totals, production
budgets, geometry and group boundaries are shared across orders.

Each view counts neutrons in 14–14.2, 10–14 and 0.1–10 MeV, and photons
in 0.1–20 MeV, with unit efficiency. The combined solver uses a source
iteration tolerance of `1e-13` and checks forward–adjoint agreement for
every seed and bin. P7 failed to converge on seeds 9401–9403 with 4096
chords per set. Increase `--ray-count` if a run fails to converge.

`rates.csv` records direct, scattered and total counts/s and the direct
and scattered Green coefficients for each source half at 14.1 MeV, in
counts per emitted neutron.
Multiply each coefficient by its source-half emission rate from
`summary.json` and sum the two products to replay each component. The
CSV retains signed rates and coefficients, including negative scattered
values. The summary records the number of negative scattered rates,
material provenance, wall time and peak process RSS on Linux and macOS.

When all four orders run, the summary gives paired differences and
standard errors for the scattered and total rates in each bin. Each
difference is the selected order minus P7 on the same chord seed. A
single seed gives a `null` standard error.

#### D039d.1 Forward stability study

~~~sh
python3 examples/python/camera_stability.py plan/d039d/p7.json build/d039d-stability \
    --rays 8192 16384 --sets 8 --seed 9401
~~~

Each chord count uses the same consecutive seeds for P5 and P7. The
decision record's three-count sweep adds 32768 with
`--rays 8192 16384 32768`. The study scores the eight D039d channels with
forward transport, 16 × 32
aperture directions, a source iteration tolerance of `1e-13` and a cap of
500 iterations per stage. It folds the direct Green coefficients against
the source and subtracts that rate from the forward total. Scattered
rates retain their sign.

The script writes each attempt to `attempts.jsonl` and its eight channel rows
to `rates.csv`. On nonconvergence, the iteration count and independently
computed direct rates are retained. The Python binding reports the
iteration count but omits the residual and forward rates on failure.
Unavailable values appear as `null` in JSON and empty fields in the CSV.
Unrelated solver errors stop the run, with completed attempts already
written to disk.

`summary.json` reports within-seed scattered rate differences for P5
minus P7 at each chord count and for each lower chord count minus the
largest at the same order. The standard error uses the sample standard
deviation of the paired differences divided by the square root of the
number of pairs. If any expected pair failed or is missing, the mean and
standard error for that comparison are `null`. A single complete pair
gives a mean and a `null` standard error.

For parallel runs, load the example with `runpy.run_path`. Call
`run_case(master, order=7, ray_count=8192, seed=9401)` independently in
each worker and save its returned attempt. Call
`aggregate(attempts, ray_counts=(8192, 16384), seeds=range(9401, 9409))`
with the collected records and the full expected seed list. Aggregation
joins records by order, chord count and seed, regardless of completion
order.

#### D039d.2 Higher neutron orders

~~~sh
python3 examples/python/camera_neutron_order.py plan/d039d/p7.json \
    plan/d039d/neutron_p11.json build/d039d-neutron-order \
    --rays 16384 32768 --sets 8 --seed 9401
~~~

The script runs P7, P9 and P11 on the same seeds and scores the three
D039d neutron bins in each view. Neutron totals and excess come from the
P7 master. The extension adds four neutron transfer planes, 8 through 11,
for the panel and collimator in that order. The coupled solver uses one
inert photon group with zero production and response. Its reported
iteration count includes the inert stage. Scattered rates are the forward
totals minus the folded direct Green rates.

The extension's SHA-256 must match the raw bytes of the P7 master. Git
uses LF line endings for both saved packages. To create an extension
from full P11 generator output on the `low16` grid with four draws and
1024 source neutron draws, use the helper below. It checks that truncating
all three transfer blocks through P7 reproduces the master exactly.

~~~python
import json
import runpy
from pathlib import Path

study = runpy.run_path("examples/python/camera_neutron_order.py")
master_bytes = Path("plan/d039d/p7.json").read_bytes()
full_p11 = json.loads(Path("build/full_p11.json").read_bytes())
extension = study["make_extension"](master_bytes, full_p11)
Path("build/neutron_p11.json").write_bytes((json.dumps(extension) + "\n").encode("utf-8"))
~~~

For parallel studies, call
`run_case(master_bytes, extension, order=11, ray_count=32768, seed=9401)`
in each worker. Pass the JSON-serializable records to
`aggregate(attempts, ray_counts=(16384, 32768), seeds=range(9401, 9409))`.
The summary reports P7 minus P9 and P9 minus P11 within each seed and chord
count. It also compares each lower chord count with the largest at fixed
order. A missing or failed pair makes the corresponding mean and standard
error `null`. The CLI preserves individual attempts in `attempts.jsonl` and
signed channel rates in `rates.csv` alongside `summary.json`.

#### D039d.3 Gamma angular transfer controls

~~~sh
python3 examples/python/camera_gamma_order.py plan/d039d/p7.json build/d039d-gamma-order \
    --ray-count 16384 --sets 8 --seed 9401
~~~

All five cases use the P7 solver, the D039d source and geometry, and the
same transfer P0 planes, totals, excess and production. `isotropic` zeros
all higher planes. `neutron`, `prompt` and `photon` retain planes 1 through
7 in their respective transfer block. `full` retains all the P7 planes.
Each view scores 0.1–0.5, 0.5–2, 2–20 and 0.1–20 MeV in that order. The
study checks zero direct gamma counts and that the three narrow bands sum
to the broadband response in every converged solve.

Load the script with `runpy.run_path` for parallel runs. Call
`run_case(master, case="prompt", ray_count=16384, seed=9401)` with the parsed
P7 JSON in each worker. The returned attempt records the case, seed, chord
count, convergence status, iterations, residual if available, and eight
signed rate rows in upper then lower view order. The CLI writes these
records to `attempts.jsonl` and the channel rows to `rates.csv`. Failed
solves keep their diagnostic record and use empty CSV fields for unavailable
rates.

Call `aggregate(attempts, ray_count=16384, seeds=range(9401, 9409))` with the
full expected seed list. `summary.json` stores per-seed differences in counts/s
and their means and standard errors by channel. The `full`, `neutron`,
`prompt` and `photon` effects subtract the isotropic rate within each seed.
The interaction subtracts the three lone effects from the full effect
within that same seed. Each effect uses every required seed or has a
`null` mean and standard error. A single complete seed gives a mean and a
`null` standard error.

#### D039d.4 Photon scattering orders

~~~sh
python3 examples/python/camera_photon_order.py plan/d039d/p7.json \
    plan/d039d/neutron_p11.json plan/d039d/photon_p9.json build/d039d-photon-order \
    --ray-count 16384 --sets 8 --seed 9401
~~~

Every case uses the P9 solver, P9 neutron transfer and P0 prompt
production. The sweep retains photon scattering planes 0 through the
requested degree for each order from P0 to P9 and fills the remaining
planes with zeros. It scores the eight D039d.3 gamma channels and checks
broadband closure and zero direct gamma counts. The common solver basis
keeps the transport configuration comparable across photon orders.

Both extensions carry the SHA-256 of the raw P7 master. The photon
extension holds two 30 × 30 planes in cm⁻¹ for each material, with the
panel followed by the collimator. To extract planes 8 and 9 from the
matched full P11 package, load this script with `runpy.run_path` and call
`make_photon_extension(master_bytes, full_p11)` with the parsed P11 JSON.
The helper verifies the full package against the P7 master before
copying the photon planes.

For parallel runs call `run_case(master_bytes, neutron_extension,
photon_extension, photon_order=5, ray_count=16384, seed=9401)` with parsed
extension objects. The JSON-serializable attempt records `photon_order`
separately from the fixed solver `order`. It includes convergence details,
signed rates and broadband closure residuals. The CLI writes attempts to
`attempts.jsonl` and channel rows to `rates.csv`.

Pass the collected records to
`aggregate(attempts, ray_count=16384, seeds=range(9401, 9409))`. The
`paired_orders` in `summary.json` give candidate-minus-P9 channel means and
paired standard errors in counts/s, candidate and P9 means, and the
dimensionless `relative_shift`. The shift divides the mean paired
difference by the mean P9 rate. An incomplete pair set leaves its
difference, standard error and relative shift null. A single complete
pair leaves its standard error null. A zero or negative P9 mean leaves
the relative shift null.

#### D039d.5 Photon scattering refinement

~~~sh
python3 examples/python/camera_photon_order.py plan/d039d/p7.json \
    plan/d039d/neutron_p11.json plan/d039d/photon_p11.json build/d039d-photon-refine \
    --refine
~~~

Refinement defaults to 32768 chords per set and seeds 9401–9408. It
keeps the D039d.4 channels, source, quadrature and iteration settings.
Photon P2, P4 and P9 use the P9 solver basis. Photon P11 uses the P11
basis with neutron planes 10–11 set to zero. Every case keeps neutron
transfer at P9 and prompt production at P0.

The photon extension carries the same raw master digest and stores
four planes per material, covering degrees 8 through 11. Use
`make_photon_extension(master_bytes, full_p11, refine=True)` to extract
them from a verified full package. For parallel runs, pass `refine=True`
to `run_case(...)` and `aggregate(...)`. Attempt and CSV records use
`photon_order` for the scattering order and `order` for the solver basis.

`summary.json` reports P2−P9, P4−P9, P2−P11, P4−P11 and P9−P11 in
`paired_orders`. Each channel records the mean paired difference and
sample standard error in counts/s, `candidate_mean_counts_per_s` and
`reference_mean_counts_per_s`. The signed `relative_shift` divides the
mean paired difference by the mean reference rate.
`relative_difference_with_2se` divides the absolute mean difference
plus twice the paired standard error by that same rate. Both measures
are dimensionless. Missing or failed pairs leave the paired statistics
null. A nonpositive reference rate leaves both relative fields null.
With one complete pair, the standard error and the two-SE field are null.

### Camera sampling study

The [D039a study](../../examples/python/camera_convergence.py) measures
how sampling the Fe-56 and W-184 fast neutron transfer affects detector
rates. Run it from the repository root with PyAlea and NumPy available.
The [row generation instructions](../../tests/nucdata/README.md#camera-neutron-transfer-sampling)
describe how to replace the saved CSV with freshly processed data.

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_convergence.py \
    plan/tokamak_camera_rows.csv build/d039a --sets 4 --ray-count 8192 --jobs 4
```

The full study runs 196 forward solves. Reduce the cost with
`--draws 1 1024` to compare just the endpoints or use fewer transport
sets. The script always checks all source rows and computes all coefficient
statistics. Use `--jobs 1` for serial execution.

* `coefficients.csv` gives the mean, sample standard deviation and standard
  error of each outgoing P0 and P1 coefficient over eight generation seeds.
* `rates.csv` separates direct and collided rates in counts/s for each
  material pair, transport seed and channel. The reference is the original
  D038 material package evaluated on the same transport rays.
* `rate_summary.csv` measures variability across material pairs after
  averaging the transport sets, and across transport sets after averaging
  materials. A blank uncertainty means there is only one sample on that
  axis. These conditional estimates share data. Do not add them in
  quadrature as independent uncertainties.

### Direct response

Use `direct = pyalea.direct_green(system, config)` for the uncollided
response alone. Supply the same groups, materials, cell assignments,
meshes, angular orders and detectors as for `detector_response`, including
physical source volumes. The result is a NumPy array indexed by detector, region and
emitted group in counts per emitted particle. Zero-volume regions score
zero. This calculation uses deterministic aperture quadrature. The `options`
dictionary is optional here, and values such as `None` are treated as omitted.
When a dictionary is supplied, only its `solver` entry is read.
Scattering and secondary production require the full solver.

The initial solve of the command-line camera also compares the absorption sensitivity from the
contribution map with two forward perturbations using identical chords.
It prints the first-order percentage change expected when the collimator
fast absorption increases by 0.01/cm with all transfer coefficients fixed.

### Trying a detector solve

In a Python session at the repository root, reuse the example geometry
and place one fast neutron per second in the upper half of the torus.

```python
import runpy
import numpy as np
import pyalea

camera = runpy.run_path("examples/python/03_random_ray_camera.py")
system, config = camera["camera"]()
volumes = config["detectors"][0]["volumes"]
source = camera["profiles"](volumes, np.array([1.0]), 1.0)[0]

forward = pyalea.detector_response(system, dict(config, mode="forward", source=source))
adjoint = pyalea.detector_response(system, dict(config, mode="adjoint"))
green = adjoint["direct"] + adjoint["scattered"]
folded = (green * source * volumes[:, None]).sum(axis=(1, 2))
np.testing.assert_allclose(folded, forward["rates"], rtol=1e-10)

cut = dict(center=[5, 0, 0], normal=[1, 0, 0])
bore = dict(center=[5, 0, .45], normal=[1, 0, 0], radius=.29)
combined = pyalea.detector_response(
    system, dict(config, mode="combined", source=source, contribution=True, planes=[cut, bore])
)
positive, negative = np.moveaxis(combined["crossings"], -1, 0)
net = (positive - negative).sum(axis=-1)
print("Upper bore as percent of each detector rate", 100 * net[:, 1] / combined["rates"])
```

The example uses common volumes for every detector. With different
volumes use the corresponding row for each detector. Net crossing rates
include repeated passages in both directions. A plane cutting a scattering
region can have a local imbalance due to the region-averaged source.
Check spatial refinement before interpreting a patch percentage.
Only compute a percentage for a positive detector rate.

### Input conventions

Use a flat `System` with transmissive surfaces and explicit vacuum cells
throughout the traced domain. Keep the system and input buffers unchanged
during the call. Supply a dictionary to `detector_response(system, config)`.
Let N and P denote neutron and photon group counts, G = N + P, R the number
of source regions, and T the detector count.
All lengths are in cm. Neutron groups precede photon groups.

| Key | Contents |
|---|---|
| `mode` | `"combined"` (default), `"forward"` or `"adjoint"` |
| `neutron_groups`, `photon_groups`, `order` | Positive group counts and optional common Legendre order, default 0 |
| `angular_orders` | Optional dictionary of separate Legendre orders. All three keys `neutron`, `photon` and `prompt` are required. If `order` is also supplied, it must equal their maximum. |
| `materials` | List of macroscopic coefficient dictionaries, in 1/cm |
| `cell_material` | One zero-based index into that list per cell in internal cell order, −1 for vacuum |
| `meshes` | Optional list in cell order. Use `None`, a one-dimensional mesh (`x`, `y`, `z`, `sphere` or `cylinder_z` with increasing `cuts` and optional `center`), or a refinement box. |
| `options` | Sampling sphere `radius`, optional `center`, `ray_count`, `seed`, `max_iterations`, `tolerance` and optional `solver` |
| `focus` | Optional sampling sphere with `center`, `radius` and a chord `fraction` strictly between 0 and 1 |
| `detectors` | List of aperture and response dictionaries |
| `source` | Isotropic emission density [R,G] in particles/(cm³ s) for forward and combined modes |

Regions follow cell order, then increasing mesh coordinate. To refine
part of one cell, use a box entry in `meshes`.

```python
box = dict(kind="box", lo=[-1, -1, -1], hi=[1, 1, 1],
           cuts=[[0], [], [-0.5, 0.5]], remainder=True)
```

Coordinates are global in cm. Each axis includes its lower bound and
excludes its upper bound. Cuts must increase strictly inside the bounds.
The example gives six bins clipped to the cell, with z varying fastest,
then y, then x. A seventh region combines all material in that cell
outside the box. With `remainder=False` (the default), the box must
cover the cell. Every region must receive some chord length. Size source
and detector arrays for the new region count and use clipped physical
volumes for active source regions. See the [camera refinement study](../../plan/d041f/README.md).

Each Legendre order is an integer from 0 to 32. For example,
`angular_orders=dict(neutron=9, photon=4, prompt=0)` takes 10 neutron
transfer planes, 5 photon transfer planes and 1 prompt production plane.
For each species supply `neutron_total` or `photon_total` with one entry
per group and `neutron_transfer` or `photon_transfer` with shape
[L+1, incoming group, outgoing group], where L is that block's order.
Keep the leading dimension for
isotropic scattering. Use forward transfer matrices even for adjoint
solves. For coupled production include both `prompt_production` [N] and
`prompt_transfer` [L+1,N,P] using the prompt order. Optional
`neutron_excess` and `photon_excess` default to zero.

Set `options["solver"]` to `"classic"`, `"compact"` or `"auto"`. Classic
is the default and stores moments through the largest order for every group.
Compact stores moments through the larger of each species' scattering order
and the prompt order. A group stored through order L uses (L+1)² real
moments per region. Auto selects Compact when it reduces that total.

Each detector has a disk `center`, scene-facing `normal`, `radius`,
acceptance cosine `mu_min`, quadrature counts `radial_bins`,
`disk_azimuths`, `cosine_bins`, `direction_azimuths`, and `max_distance`
for the last flight. Supply `response` [G] in counts per incident particle.
For adjoint and combined solves, supply `volumes` [R] in cm³. Zero
excludes a source column. Passive regions still participate in transport.

### Outputs and storage

| Mode | Main outputs |
|---|---|
| `forward` | `rates` [T] in counts/s |
| `adjoint` | `direct` and `scattered` [T,R,G] in counts per emitted particle |
| `combined` | Both sets of outputs and optional maps |

When `angular_orders` or `options["solver"]` is supplied, the result also
includes the resolved `solver` (`"classic"` or `"compact"`) and
`moments_per_region`, the harmonic coefficient count summed over groups.
Iteration counts and residuals can differ between solvers for the same
physical inputs.

Each result includes `reports`, one dictionary per detector with
`forward` and `adjoint` entries. Unused directions are `None`. A selected
direction reports iteration count, residual, convergence and balance
terms. The residual is the largest final relative change over species.
A species without self-scattering needs only one sweep and can report
a change of 1 from its zero initial field even when converged. The
forward balance uses sampled volumes. A solve that reaches the iteration limit without convergence
raises `RuntimeError`. A forward solve also returns `multiplication`.
The binding copies the geometry and input data for each solve and
returns NumPy-owned arrays. Account for the copies when sizing large cases.

In combined mode set `contribution=True` for the integrated flux–importance
product [T,R,G] or `current=True` for its vector current [T,R,G,3], both in
counts cm/s. For crossings, supply either `sides` [S,R] for oriented region
interfaces (−1 to +1, 0 excluded) or `planes` for S planes or disks.
A plane has a center and normal, with zero or omitted radius for an
unbounded plane and positive radius for a disk. Geometric planes are
scored separately from the vector current and region interface options.
The `crossings` array has shape [T,S,G,2] in counts/s, with positive
travel first.

Use `green_matrix_write(path, matrix)` and `green_matrix_read(path)` for
native ALEAGRN1 files. The matrix contains `direct` [T,R,G], `volumes`
[T,R], `scattered` [samples,T,R,G], `neutron_groups`, `photon_groups`,
`first_seed` and a nonempty UTF-8 `metadata` string. Save separate
scattered rows from successive seeds and describe the model and group
ordering in JSON metadata. Verify that metadata before reuse.
`green_matrix_fold(matrix, density)` accepts [profiles,R,G] and returns
`mean` and `standard_error` arrays [profiles,T] in counts/s. The latter is
NaN for one sample. These estimates cover chord sampling only.

## Unix development build

To create an isolated development environment with `uv`, run from the repository
root:

```sh
export UV_PYTHON_INSTALL_DIR="$PWD/bindings/python/.uv-python"
uv venv --managed-python --python 3.14 bindings/python/.venv
uv pip install --python bindings/python/.venv/bin/python 'numpy==2.3.3' pytest
make -C bindings/python test PYTHON="$PWD/bindings/python/.venv/bin/python"
```

The managed interpreter includes the development headers needed to compile the
extension. NumPy 2.3.3 matches the Python 3.14 release-build baseline. Both the
interpreter and environment are ignored by Git and survive `make clean`.

Install NumPy and pytest for the selected interpreter, then run:

```sh
make -C bindings/python PYTHON=python3
make -C bindings/python test PYTHON=python3
make -C bindings/python package PYTHON=python3
```

`pytest` is needed only to run the binding tests. Released applications require
NumPy but do not require pytest.

Build products remain below `bindings/python/build/`; the ordinary repository
`build/` and `bin/` directories are not modified.

## Windows MSVC build

From an x64 Native Tools Command Prompt:

```bat
cd bindings\python
nmake /f Makefile.msvc PYTHON=C:\path\to\python.exe
nmake /f Makefile.msvc PYTHON=C:\path\to\python.exe test
nmake /f Makefile.msvc PYTHON=C:\path\to\python.exe package
```

The Python installation and NumPy must match the target architecture.

## Artifact layout

`make package` writes a `.tar.gz` archive on Unix or `.zip` on Windows, plus a
SHA-256 checksum. GitHub Releases also include `pyalea-manifest.json`, which
lists every binding archive with its size and digest. Extracting an archive
produces:

```text
pyalea-<version>-<python>-<abi>-<platform>/
    pyalea/
        __init__.py
        _alea<extension suffix>
        _build_info.json
    LICENSES/
    README.md
    examples/
        01_geometry.py
        02_visualization.py
        ...
```

Add the extracted top-level directory to `PYTHONPATH`, or copy its `pyalea/`
directory into an application's wheel staging area. Applications should import
the public package:

```python
import pyalea

system = pyalea.System()
```

From an extracted archive, run `python examples/01_geometry.py output` to
build, query, export, and reload a model, or
`python examples/02_visualization.py output` to save slice and cutaway images.
The geometry, visualization and Random Ray camera scripts need only PyAlea
and NumPy. The fixed-source Monte Carlo examples require external ACE
nuclear data and describe their inputs in their module docstrings.
For continuous-energy Monte Carlo detectors, see the
[surface current example](../../docs/TRANSPORT_TALLIES.md#surface-current)
for `pyalea.transport_run`. The tally accepts virtual apertures or an
existing physical boundary and supports angle and energy bins.

From a repository checkout, the [continuous-energy camera](../../examples/python/camera_continuous.py)
uses the same two views and material compositions as the multigroup
camera. Supply a directory containing `Lib80x/xsdir` and
`eprdata14/eprdata14/xsdir` with their ASCII ACE files.

```sh
python3 examples/python/camera_continuous.py /data/ace build/camera-ce \
    --histories 1000000 --seed 9401 --jobs 2
python3 tests/reference/compare_camera.py build/camera-ce/rates.csv
```

Each process loads its own nuclear data. Changing the process count
partitions the same source histories. One million histories is a smoke
test. The photon detectors typically receive fewer than two hits each
at this sample size. See the [benchmark](../../plan/d041b/README.md)
for the longer run and the independent uncollided check.

To bias an isotropic source, add
[`sphere_bias`](../../docs/FIXED_SOURCE_WORKFLOW.md#biasing-an-isotropic-source-toward-a-sphere)
to its angle dictionary. The camera example accepts `--bias-target assembly`
or `--bias-target apertures` with `--bias-fraction` in [0, 1). The default
fraction of zero preserves analogue sampling. The two targets favor
different paths, so compare the efficiency for each signal separately.

```sh
python3 examples/python/camera_continuous.py /data/ace build/camera-biased \
    --histories 1000000 --seed 9402 --jobs 2 \
    --bias-target apertures --bias-fraction 0.1
python3 tests/reference/compare_camera_bias.py \
    build/camera-ce/report.json build/camera-biased/report.json
```

Use independent seeds and the same process count. A `time_gain` above
one means the biased run had a smaller product of estimated variance
and elapsed seconds. See the [camera study](../../plan/d041c/README.md)
for the measured trade-offs and limits of short runs.

To compare ordinary crossings with
[next-event estimation](../../docs/TRANSPORT_TALLIES.md#next-event-estimation-for-collided-disk-current)
on identical histories, run

```sh
python3 examples/python/camera_continuous.py /data/ace build/camera-next \
    --histories 20000000 --seed 9411 --jobs 4 --next-event
```

The original eight channels remain in `rates.csv`. The additional
`next_event.csv` compares collided neutron and photon scores by view,
including history moments, standard errors and the ratio of the two
estimated variances. Both estimators use the same physical histories.
Use either estimate for the collided contribution. Adding the two
would double count it. See the [two-view comparison](../../plan/d041d/README.md).

For the [energy-resolved comparison](../../plan/d041e/README.md), run
from the repository root with the same ACE libraries.

```sh
python3 examples/python/camera_continuous.py /data/ace build/camera-spectrum \
    --histories 20000000 --jobs 4 --seed 9411 --spectral
python3 tests/reference/compare_camera_spectrum.py \
    build/camera-spectrum/spectrum.csv > build/camera-spectrum/comparison.csv
python3 tests/reference/plot_camera_spectrum.py \
    build/camera-spectrum/comparison.csv build/camera-spectrum/spectrum.png
```

`--spectral` enables both estimators and writes `spectrum.csv` and
`report.json`. Each rate is integrated over a half-open energy band in
MeV. The comparison uses the collided next-event rows and the archived
D039d Random Ray chord sets. The ordinary rows include the direct
neutron peak separately. Use the broadband mode to estimate uncertainty
on the sum of the bands because a history can score in multiple bands.
Only the plotting step requires Matplotlib.

Standalone primitives can be evaluated without creating a `System`:

```python
value = pyalea.primitive_evaluate(
    pyalea.PRIMITIVE_SPHERE,
    (0.0, 0.0, 0.0, 2.0),
    (1.0, 0.0, 0.0),
)
```

The result is a signed implicit value, with negative values on the primitive's
interior side and zero on its boundary. Its magnitude is not generally a
Euclidean distance. Parameter sequence lengths follow the corresponding
public `alea_primitive_data_t` geometry fields. Incorrect sequence lengths,
degenerate geometry, non-finite parameters or point coordinates, and unsupported
primitive types raise `ValueError`. Non-sequence inputs or elements that cannot
be converted to numbers raise `TypeError`. If finite inputs produce a non-finite
native result, evaluation raises `ArithmeticError`.

The accepted parameter layouts are:

| Primitive constants | Parameters |
|---|---|
| `PRIMITIVE_PLANE` | `a, b, c, d` for `ax + by + cz + d = 0` |
| `PRIMITIVE_SPHERE`, `PRIMITIVE_SPH` | `cx, cy, cz, radius` |
| `PRIMITIVE_CYLINDER_X` | `center_y, center_z, radius` |
| `PRIMITIVE_CYLINDER_Y` | `center_x, center_z, radius` |
| `PRIMITIVE_CYLINDER_Z` | `center_x, center_y, radius` |
| `PRIMITIVE_CONE_X/Y/Z` | `apex_x, apex_y, apex_z, tan_angle_sq, sheet` |
| `PRIMITIVE_RPP` | `xmin, xmax, ymin, ymax, zmin, zmax` |
| `PRIMITIVE_QUADRIC` | `A, B, C, D, E, F, G, H, I, J` |
| `PRIMITIVE_TORUS_X/Y/Z` | `cx, cy, cz, major_radius, minor_radius` |
| `PRIMITIVE_RCC` | base (3), height (3), radius |
| `PRIMITIVE_BOX` | corner (3), then edge vectors v1, v2, v3 (3 each) |
| `PRIMITIVE_TRC` | base (3), height (3), base radius, top radius |
| `PRIMITIVE_ELL` | first focus (3), second focus (3), full major-axis length |
| `PRIMITIVE_REC` | base (3), height (3), ellipse axes a1 and a2 (3 each) |
| `PRIMITIVE_WED` | vertex (3), then edge vectors v1, v2, v3 (3 each) |
| `PRIMITIVE_RHP` | base (3), height (3), radial vectors r1, r2, r3 (3 each) |

Cone `sheet` is `-1`, `0`, or `1`. RHP permits the regular-hex shorthand in
which r2 and r3 are zero vectors. `PRIMITIVE_ARB` is not accepted by this
sequence interface.

The registered cone constructors also accept an optional final positional
argument `sheet`, defaulting to `0`:

```python
surface_index, positive_node, negative_node = system.cone_z_surface(
    10, 0.0, 0.0, 0.0, 1.0, 1,
)
```

The arguments are `surface_id, apex_x, apex_y, apex_z, tan_angle_sq, sheet`;
`cone_x_surface()` and `cone_y_surface()` use the same layout. A sheet of `1`
selects the positive axis direction from the apex, `-1` the negative direction,
and `0` both sheets. Omitting the final argument preserves the two-sheet
behavior. These constructors return the surface index and its positive and
negative halfspace node IDs, and raise `RuntimeError` if native surface creation
fails, including an invalid sheet selection.
