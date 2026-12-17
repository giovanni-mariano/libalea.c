<!--
SPDX-FileCopyrightText: 2026 Giovanni MARIANO

SPDX-License-Identifier: MPL-2.0
-->

# External nuclear-data tests

The broad external-library tests are optional when their evaluated-data
libraries are absent. The pinned moderator fixtures are required by
`make test-thermal-required`.

## Camera materials

The [camera material generator](camera_material.c) condenses neutron production,
prompt photon production and photoatomic transport for the two-view
camera. To run transport directly, use the [processed P1 example](../../plan/tokamak_camera_materials.json)
and the [PyAlea instructions](../../bindings/python/README.md#camera-with-evaluated-group-data).

To regenerate the data, supply a directory containing `Lib80x/xsdir`
and `eprdata14/eprdata14/xsdir` with their referenced ACE tables.
The optional targets `make -C tests/nucdata data-endfb80 data-eprdata14`
download large libraries into `tests/nucdata`. With existing local data,
set `data_root` below to its absolute directory instead.

From the repository root on Linux, run

```sh
data_root="$PWD/tests/nucdata"
make -j4 transport
make -C tests/nucdata camera_material test-camera-material-cli
tests/nucdata/camera_material "$data_root" 1 1 > build/camera-materials.json
python3 examples/python/07_material_camera.py build/camera-materials.json build/material-camera
```

The generator accepts the following positional arguments.

```text
camera_material DATA_ROOT [order [samples [coarse|intermediate|fine|low16 [source_samples]]]]
```

`order` is the Legendre order (0–32). `samples` is the number of draws
per quadrature energy for sampled laws (1–4294967295). The default is
P1 with one draw on the D038 coarse grid. D039c adds two nested grids.
Each grid uses flat weighting within every group and a 0.1 MeV lower cutoff.

| Grid | Neutron groups | Photon groups | Zero-based 14.1 MeV source group | Source group bounds (MeV) |
| --- | ---: | ---: | ---: | --- |
| `coarse` | 5 | 6 | 0 | 14–14.2 |
| `intermediate` | 12 | 8 | 1 | 14.05–14.15 |
| `fine` | 24 | 16 | 3 | 14.075–14.125 |
| `low16` | 24 | 30 | 3 | 14.075–14.125 |

D039c.2 uses `low16`. It keeps the fine neutron grid and the photon
edges above 0.5 MeV. The sixteen equal photon intervals from 0.5 down to
0.1 MeV have edges `i / 40` MeV for integer `i` from 20 down to 4.

Supply `source_samples` after the grid name to change the draw count for
neutron production in the source group. Its range is the same as
`samples`. Prompt photon production, photoatomic transport and neutron
production in the other incident groups use `samples`. The JSON records
the derived index as `source_neutron_group` and the optional override as
`source_neutron_samples`.

The neutron library is ENDF/B-VIII.0 Lib80x at room temperature. The
elemental photon tables are EPRDATA14. The generator records ACE identifiers,
temperatures, densities, group boundaries, spectra and sampling parameters
in the JSON. It writes progress to standard error. Generation can take
several minutes. Reuse the file for subsequent transport calculations.

All coefficients are in cm⁻¹. Transfer arrays use degree, incoming group
and outgoing group in that order. The prompt block maps neutron groups to
photon groups. The `excess` terms account for secondary multiplicity in
each species. They do not increase the attenuation cross section.

Run `make -C tests/nucdata test-camera-material CAMERA_DATA_ROOT="$data_root"`
to regenerate and check the default data independently of PyAlea.
The package checker verifies transfer dimensions and budgets and compares
attenuation averaged over the first D038 bin of each species against the
independently integrated ACE totals. To generate and check the D039c fine
package, run

```sh
tests/nucdata/camera_material "$data_root" 1 4 fine 1024 > build/camera-materials-fine.json
python3 tests/nucdata/check_camera_material.py build/camera-materials-fine.json --grid fine --source-samples 1024
```

For D039c.2, use the same sampling settings and select `low16`.

```sh
tests/nucdata/camera_material "$data_root" 1 4 low16 1024 > build/camera-materials-low16.json
python3 tests/nucdata/check_camera_material.py build/camera-materials-low16.json --grid low16 --source-samples 1024
```

## Camera neutron transfer sampling

[D039a](../../plan/neutron_gamma_decisions.md#d039a-measure-sampling-uncertainty-in-the-source-group-transfer)
isolates the effect of sampling the Fe-56 and W-184 neutron transfer
from the 14–14.2 MeV incident group. Use the same Lib80x directory as
above. EPRDATA14 is unnecessary for this step because the photon data
stay fixed. From the repository root, run

```sh
make -j4 transport
make -C tests/nucdata camera_rows test-camera-rows CAMERA_DATA_ROOT="$data_root"
tests/nucdata/camera_rows "$data_root" > build/camera-rows.csv
```

The [generator](camera_rows.c) writes one record per isotope, draw count,
generation seed and zero-based outgoing neutron group. P0 and P1 are
macroscopic coefficients in cm⁻¹, already weighted by each isotope's
D038 number density. The seed 4101 rows reproduce the Fe and W terms
used by the original D038 camera. The other seeds sample each draw count
independently across eight replicates, with a shared random stream across
draw counts for each replicate.

To run the forward camera sweep without installing ACE data, use the
[saved rows](../../plan/tokamak_camera_rows.csv) and the
[PyAlea instructions](../../bindings/python/README.md#camera-sampling-study).

### D039b incident windows

After building `camera_rows` as above, generate the window sweep with

```sh
tests/nucdata/camera_rows "$data_root" --windows > build/camera-windows.csv
```

The incident windows are centered at 14.1 MeV. The five outgoing groups
keep the D039a edges of 14.2, 14, 10, 5, 1 and 0.1 MeV.

| Width (MeV) | Low (MeV) | High (MeV) |
| --- | --- | --- |
| 0.2 | 14.0 | 14.2 |
| 0.1 | 14.05 | 14.15 |
| 0.05 | 14.075 | 14.125 |

Each window uses flat weighting and Gaussian weighting
`exp(-0.5 * ((E - 14.1) / 0.03)^2)` with fixed sigma 0.03 MeV. The collapse
normalizes by the fluence within the incident window. Both spectra use
1024 draws per quadrature node and the same seeds at each width (4102–4109
for Fe-56 and 5102–5109 for W-184). The isotope number densities are those
of D039a.

The CSV header is `isotope,width_mev,spectrum,draws,seed,outgoing,total,excess,p0,p1`.
The `spectrum` field is `flat` or `gaussian`. The `outgoing` field is the
zero-based outgoing group index. All four coefficients are in cm⁻¹.
`total` is attenuation and `excess` accounts for neutron multiplication.
Both describe the incident window and repeat across its five outgoing
records. The `p0` and `p1` moments apply to the individual outgoing group.
The 0.2 MeV flat moments reproduce the D039a 1024-draw moments for the
corresponding isotope, seed and outgoing group.

## Thermal data

The thermal fixture is the NNDC ENDF/B-VII.1 processed thermal-scattering ACE
archive:

- Source: `ENDF-B-VII.1-tsl.tar.gz`
- SHA-256: `601db93498b51aa5a44800ee7ae7d439ac2bfb3ad36d7d1eb7e4a7be28968bc7`

Reference values in `test_thermal.c` were independently decoded from the pinned
ACE fixture. The required graphite benchmark checks coherent Bragg-edge and
inelastic channel probabilities plus sampled energy and angular moments against
direct integration of the decoded tables.

Continuous `IFENG=2` decoding and sampling are checked with NJOY2016.79 test
74, an H-in-ZrH table generated specifically to exercise that representation:

- Source: `tests/74/referenceTape71` from the NJOY2016.79 release
- SHA-256: `624147b06fc517cc7a5227ceac834a3febf107d00c1c5e86ecdddcfea51cd2d2`

The fixed-draw continuous collision result was independently calculated from
the ACE probability tables and sampling equations.

Run `make test-thermal-required` to download this table, verify its hash, and
run the non-skipping continuous-thermal CI gate. In addition to the decoded
values and fixed-draw collision, the gate checks the sampled outgoing-energy
mean, angular mean, and upscatter probability against independently integrated
values from the pinned probability and cosine tables. A prepared H-in-ZrH
moderator check also verifies macroscopic thermal replacement and the sampled
elastic/inelastic channel ratio.

The required thermal gate also downloads the 1.0 MB 300 K light-water ACE
table from NJOY2016.79 test 25:

- Source: `tests/25/referenceTape70` from the NJOY2016.79 release
- SHA-256: `0e2bcca8e078e55d135391904a3cf851e3170f6b6d8907fb7e38964f75996e98`

Its discrete skewed outgoing-energy law is checked against analytically
integrated bin probabilities and cosine means. Prepared-material checks verify
replacement of the free-hydrogen elastic cross section by the light-water
inelastic channel.

Neutron-induced photon production is checked with the 1.1 MB U-235 ACE table
from NJOY2016.79 test 07:

- Source: `tests/07/referenceTape26` from the NJOY2016.79 release
- SHA-256: `4459a2c249f064888aa7d38ecffbcae39ebea4170678ae412d0b71a4592d84c8`

Run `make data-njoy-test07 test_photon_production`. The GPD totals, YP
multipliers, repeated-knot MF=12 yields, MF=13 aggregate yield, and a discrete
photon line were independently decoded from the pinned ACE fixture.

MF=16 multiplicities and continuous photon spectra are checked with the 1.8 MB
Ni-61 ACE table from NJOY2016.79 test 08:

- Source: `tests/08/referenceTape25` from the NJOY2016.79 release
- SHA-256: `b969e801a59924f526d4f032540dcb3a9ad912214bf4bf4a7c47ec00bdf4c56b`

Run `make test-photon-production-required` to download both compact photon
fixtures, verify their hashes, and run the non-skipping validation gate. The
Ni-61 checks cover five MF=16 channels, independently decoded multiplicities,
the sampled mean of a continuous law-4 spectrum, isotropic angular statistics,
and exact replay with libalea's event RNG. Unit tests cover code-22 unit-base
interpolation and mixed discrete/continuum handling. The gate also exercises
deterministic Lua access to discrete and continuous photon spectra, angular
samples, and a nonelastic outgoing-energy distribution.

The same Ni-61 table contains neutron law 67. Required tests decode its
angle-first conditional spectra, compare sampled joint energy-angle moments
with direct PDF integration, and require the complete table to pass collision
capability inspection. Its derived MT 444 damage response is retained for
cross-section access and excluded from analogue reaction selection.

Production-library photon anisotropy is checked separately with the natural
carbon `6000.71c` table from the official ENDF/B-VII.1 neutron library. Set
`ALEA_PRODUCTION_NEUTRON_XSDIR` to the extracted library's `xsdir` and run:

```sh
make test-production-photon-angles-required \
  ALEA_PRODUCTION_NEUTRON_XSDIR=/path/to/ENDF-B-VII.1-neutron-293.6K/xsdir
```

The gate verifies the MT=51 MF=12 channel's 72 angular tables and compares
131072 sampled photon directions with independently integrated first and
second cosine moments for its 32-bin equiprobable representation. The source
table SHA-256 is
`1b93295279fa1ea1ea84b120d22e330f7f3f641a3eeb03be1fc880e6c63ddcf3`.

Production unresolved-resonance transport is checked with the separately
processed `92238.00c` and `92238.01c` U-238 tables from the official
ENDF/B-VIII.0 Lib80 library. Set `ALEA_ENDFB80_XSDIR` to its extracted `xsdir`
and run:

```sh
make test-production-urr-required \
  ALEA_ENDFB80_XSDIR=/path/to/Lib80x/xsdir
```

The gate pins the U-238 probability-table metadata and factors at 50 keV,
checks coordinated macroscopic reaction rates, and compares transmission
through two consecutive same-material geometry segments with the analytic
attenuation. It also verifies that entering a material with a different number
density requires a new evaluation and scales the sampled macroscopic rate. A
temperature-mixture case verifies that both evaluated temperatures use one URR
quantile and that their weighted sampled rates reproduce evaluations of the
individual tables. The source-table SHA-256 values are
`35f1d10d8248395e8390e0322409a55c76d788197f69134d4335913f06626c27` for
`92238.00c` and
`da2f69bce3b620159923e4c994cf07542ff35fccb1b85371b83b0efd69ba4328` for
`92238.01c`.

The full-library URR representation gate scans the 343 `.00c` tables with URR
data in Lib80 and the 268 `.71c` tables with URR data in the 293.6 K
ENDF/B-VII.1 library. It exercises every URR energy knot and logarithmic
interval midpoint at seven probability quantiles. The matrix includes linear
and log-log interpolation, absolute tables and smooth-cross-section factors,
and negative, zero, and positive competition flags. It requires all Lib80
tables to prepare and evaluate. The older library has two pinned fail-closed
cases: `32070.71c` has an invalid URR table and `63153.71c` has an invalid MT=91
neutron-emission energy distribution. Run it with:

```sh
make test-urr-matrix-required \
  ALEA_ENDFB80_XSDIR=/path/to/Lib80x/xsdir \
  ALEA_ENDFB71_XSDIR=/path/to/ENDF-B-VII.1-neutron-293.6K/xsdir
```

The same pinned U-235 evaluation supplies a resonance-bearing table for the
required temperature-mixing gate. `make test-temperature-mix-required` creates
an independently Doppler-broadened upper table, mixes the two immutable tables,
checks macroscopic cross sections at thermal, resonance, and fast energies, and
verifies the table-selection frequency against the cross-section-weighted
probability.

## Transport performance benchmark

`bench_transport` measures pointwise URR evaluation, flight sampling, elastic
collision sampling, and complete-history scaling. Build the root libraries in
release mode, then run the benchmark against Lib80:

```sh
make RELEASE=1 -j4 lib-core modules
make -C tests/nucdata bench_transport
tests/nucdata/bench_transport /path/to/Lib80x/xsdir 1000000 8
```

The optional arguments are the history count and maximum worker count. The
case uses U-238 at 50 keV, where probability-table sampling is active, and
allocates a private evaluation workspace for each worker. The prepared
material and decoded table are shared and immutable. The checksum keeps all
sampled results observable; timings are informational and are not pass/fail
thresholds.

On an Intel Core i7-8550U with GCC release optimization, the median of three
one-million-history runs measured 1023 ns/evaluation, 377 ns/flight, and
637 ns/collision. Median complete-history throughput was 0.457 million/s with
one worker and 2.235 million/s with eight workers; the median measured speedup
was 4.72-fold. Record a local baseline on the target machine before using the
benchmark to assess a change.

Photoatomic fluorescence metadata is checked with the 1.45 MB uranium ACE
table from NJOY2016.79 test 59:

- Source: `tests/59/referenceTape27` from the NJOY2016.79 release
- SHA-256: `c3a6e20ad375227a65b861c9bdee6e70fbde34f23b484721d7054e92cd7b4127`

Run `make test-photoatomic-relaxation-required` to download the fixture and
validate all edge, phi, cumulative-yield, and representative-energy values in
its averaged fluorescence block.

The EPRDATA12, EPRDATA14, and EPRDATA25 tests validate explicit form-factor grids,
bound-electron Compton profiles and Doppler-broadened events, detailed subshell
cross sections, atomic-transition networks, sampled relaxation cascades, and
eventwise photon-energy balance. `make data-eprdata12`, `make data-eprdata14`, and
`make data-eprdata25` download the official archives and verify their published
SHA-512 digests before extraction. The newer library also exercises repeated
right-continuous shell-threshold knots and locally deposited nonradiative
transitions whose evaluated electron energy is negative.

`bin/nuc_inventory XSDIR [ZAID ...]` emits a tab-separated capability matrix
for an evaluated library. Each row distinguishes successful decoding and
cross-section access from collision readiness, lists the supported sampling
capabilities, and reports the first blocking MT or distribution law. Build it
with `make -C tools ../bin/nuc_inventory` after building the libraries.
