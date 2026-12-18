# Decision record for neutron and gamma diagnostics

This log tracks the [diagnostics plan](neutron_gamma_diagnostics.md). The initial
entries summarize the discussion and the technical note dated 2026-12-13,
`alea_adjoint_diagnostics_codex.pdf`. The date records when the decisions were
documented. Entries follow the order in which the design evolved.

**Agreed** identifies an explicit project objective. **Planned** identifies a
design choice in the current plan. **Proposed** awaits a decision. **Superseded**
preserves an earlier direction and links to its replacement. Implementation
and validation results require separate evidence.

When a decision changes, append a dated entry with the next ID, rationale,
consequences and evidence. Keep the original reasoning and link both entries.
Update the plan when its implementation sequence or scope changes.

## D001 Detector response as the objective

2026-12-13 · Agreed

Compute reusable Green functions for installed neutron and gamma diagnostics.
Each matrix row represents a channel and measurement bin. Each column represents
a normalized plasma source basis. Using total emission rates gives coefficients
in counts per emitted particle. A new emissivity profile can reuse the matrix
while geometry, materials, basis definitions and detector response stay fixed.

## D002 Initial implementation order

2026-12-13 · Superseded by [D004](#d004-shared-forward-and-adjoint-random-ray-prototype)

The technical note recommended starting with deterministic detector quadrature
for the uncollided response. Narrow apertures give globally sampled rays little
chance of resolving the accepted directions. The original sequence deferred
Random Ray until after a deterministic scattering baseline. D004 changes the
order and retains the direct-response benchmark.

## D003 Role of the existing adjoint Monte Carlo solver

2026-12-13 · Planned

An early proposal would have extracted response rows from the existing
[adjoint history score](../src/transport/adjoint.c). Its isotropic multigroup
model can provide a cross-check on simple problems. Extending reverse collision
sampling to correlated energy, angle and secondary production would require
additional sampling laws and variance studies.

Use the forward production data and apply the weighted discrete transpose
during adjoint source iteration. Verify the transpose on asymmetric matrices
and test end-to-end reciprocity with matching spatial and angular projections.

## D004 Shared forward and adjoint Random Ray prototype

2026-12-13 · Planned · Supersedes [D002](#d002-initial-implementation-order)

The requested forward–adjoint product requires a forward field for each plasma
scenario. Begin with a common segment integrator and forward Random Ray, then
add the adjoint sweep. Reuse ALEA CSG tracks and allow independent refinement
of material cells, scattering regions and plasma bins. Keep dedicated aperture
quadrature for the direct signal.

Compare boundary-launched tracks with internal starts in long voids. Measure
coverage, bias and cost at fixed detector accuracy before choosing a production
sampling strategy.

## D005 Diagnostic scope

2026-12-13 · Agreed

Focus on installed tokamak diagnostics. ITER E-lite is a candidate benchmark,
with stellarators a future application. Nuclear heating is outside scope.
Evaluate channel spectra, spatial resolution, background and cross-talk.
The global forward field supports those measurements.

## D006 Interpretation of contribution maps

2026-12-13 · Planned

Use the response coefficient times the source rate to attribute counts to
plasma regions. For transport overlap, integrate the product of angular flux
and importance in the same physical direction. Replay converged characteristics
in reverse to limit angular storage. Validate the product by perturbing local
absorption. Score importance-weighted scattering events separately because a
detected history can contain multiple collisions.

## D007 Prompt secondary gamma response

2026-12-13 · Planned

Track neutron-induced prompt photons as a separate response component,
including their subsequent scattering. Assuming negligible photonuclear
feedback, solve neutrons first in forward mode and photons first in adjoint
mode. Validate production yields and spectra against a coupled reference.
Revisit the solve order if feedback becomes significant.

## D008 Supervised implementation

2026-12-13 · Proposed, adopted in [D009](#d009-configured-supervision)

Assign bounded implementation tasks to GPT-6.2 Sol with GPT-6.3 Astra
responsible for numerical contracts, independent review and verification.
The proposed first task is the segment integrator with analytical tests for
outgoing flux and track integrals in vacuum and absorbing media. Record the
review and test results before expanding the assignment.

## D009 Configured supervision

2026-12-13 · Agreed · Adopts [D008](#d008-supervised-implementation)

Use [Astra at high effort](../.codex/config.toml) as the project default.
For diagnostics implementation, the [delegation instructions](../AGENTS.md)
assign bounded code and test work to [Sol at high effort](../.codex/agents/diagnostics_implementer.toml).
The supervisor sets the acceptance criteria and independently verifies each patch.

Both TOML files passed parsing checks. An explicitly launched Sol worker read
the assignment and correctly identified the first task and review responsibilities.
Automatic selection by agent name remains to be verified in a fresh session.

## D010 Shared characteristic segment integrator

2026-12-13 · Agreed · Phase 1 kernel accepted

Keep the [integrator](../src/transport/characteristic.h) internal while the
sweep API develops. A constant directional source and total cross section
give both the outgoing angular flux and its path integral. A series handles
near-vacuum cancellation. Applying thick attenuation in two half steps keeps
a representable outgoing flux when the full exponential alone underflows.

Sol implemented the kernel and [eight unit tests](../tests/unit/test_characteristic.c).
Astra reviewed the code and added a [CSG reciprocity test](../tests/integration/test_characteristic_tracks.c).
`make -j6 test` and `make test-geometry-queries` passed. After the attenuation
revision both characteristic binaries passed again. A separate 100-digit
reference check covered 2,079 cases with optical depths from 1e-20 to 1e3.
The next phase 1 task is the forward Random Ray sweep and scattering balance.

## D011 Fixed random chords for the first forward sweep

2026-12-13 · Planned baseline implemented · Phase 1

[The forward API](../include/alea_random_ray.h) samples two independent uniform
points on a sphere for each chord. This gives cosine incidence and zero
incoming flux at the spherical boundary, including through long void paths.
Replay one fixed sample throughout isotropic source iteration. A fixed sample
separates iteration residuals from sampling variability and costs memory
proportional to the number of segments. Resampling remains an open comparison.

The sweep carries angular flux multiplied by $4\pi$. Divide each region's
summed track integrals by its total sampled length for scalar flux. Multiply
sampled lengths by $\pi R^2/N$ for region volumes. Reject missed regions.
Balance uses those sampled volumes, so check absolute normalization separately.

The prototype requires flat geometry, transmissive surfaces, explicit void
and one region per cell. The [sphere test](../tests/integration/test_random_ray.c)
checks the constant scattering source approximation. With the same unit
sphere, total coefficient 1/cm, scattering 0.6/cm and seeds 1 through 12,
relative RMS flux errors against the one-region solution were 1.163%, 0.463%
and 0.174% for 256, 2048 and 16384 chords respectively. The largest relative
particle imbalance was below 3.3e-13. Spatial discretization error and
collimated detector accuracy require separate benchmarks.

## D012 Anisotropic scattering for fast neutrons

2026-12-13 · Agreed

Anisotropic scattering is required for fast-neutron diagnostics. D011's
isotropic treatment is the initial benchmark. Phase 2 must preserve ray
directions and allow group transfer moments so phase 5 can extend both
sweeps. Select the angular order from convergence of the measured response,
including the scattered component, for each diagnostic.

## D013 Multigroup sweeps and angular moment convention

2026-12-13 · Implemented in phase 2 · Updates [D012](#d012-anisotropic-scattering-for-fast-neutrons)

Implement anisotropic scattering alongside the multigroup transpose so both
use a common projection and reconstruction. The [API](../include/alea_random_ray.h)
uses forward transfer blocks indexed by degree, incoming group and outgoing
group. Supply integrals against Legendre polynomials. Real spherical harmonics
normalized under $d\Omega/(4\pi)$ supply the $2l+1$ reconstruction factor.
The adjoint reverses segment order, retains the physical forward direction
and transposes the energy transfer at every degree.

Use the same sampled chords and returned volumes for the discrete reciprocity
test. For region $r$ and group $g$, compare $\sum V_r D_{rg}\phi_{rg}$
with $\sum V_r S_{rg}\bar\psi^\dagger_{rg}$. The adjoint output is the
angular mean importance. External sources and responses are isotropic.

The [two-region test](../tests/integration/test_random_ray_mg.c) uses
asymmetric transfer and signed first moments. A separate three-direction
downscatter check against direct Legendre evaluation covered orders 0–32 in
both modes. These synthetic checks establish numerical conventions. Phase 5
still requires representative nuclear data and detector-level validation.

## D014 Generate diagnostic multigroup data in ALEA

2026-12-13 · Agreed

Build on [continuous-energy collapse](../src/nucdata/multigroup.c) to generate
group-to-group angular moments for the chosen diagnostic. Fixed external
libraries can provide comparison cases. The diagnostic determines the energy
resolution, weighting spectrum and angular order. Validate degree zero and
signed higher moments against the same underlying reaction laws. The current
solver bounds total outgoing scattering by removal, so address neutron
multiplication explicitly before using production data with yields above one.

## D015 Direct Green matrix rows for a circular aperture

2026-12-13 · Implemented in phase 3

Use [alea_direct_green_row](../include/alea_diagnostics.h) once per detector
channel and measured energy bin. Direct quadrature samples disk area, direction
cosine and azimuth. The aperture normal points into the scene. The weight
includes $\mu\,dA\,d\Omega/(4\pi)$ once. Each reverse characteristic
integrates attenuation within a cell as well as over preceding segments.
Divide by the full emitting cell volume to obtain counts per emitted particle.
Cells with a zero scoring volume still attenuate the incident radiation.

The caller supplies total cross sections, group response, source volumes and
the trace distance. The geometry must cover that distance with explicit
cells. A finite cutoff limits which sources can contribute. Check convergence
with aperture quadrature and trace distance for each diagnostic.

The [analytic tests](../tests/integration/test_direct_green.c) cover a vacuum
cone, a shielding slab, an off-axis source and self-attenuation. Increasing
direction cosine bins from 8 to 128 reduced relative slab response error
from 1.63e-4 to 6.36e-7. This row represents only the uncollided component.

## D016 Scattered response and integrated contribution

2026-12-13 · Implemented in phase 4

[alea_detector_response](../include/alea_diagnostics.h) uses one fixed set
of global chords for both solves. The aperture quadrature projects uncollided
importance into angular moments $b$ using the physical incoming direction.
Normalize $b$ by the sampled cell volumes, including in non-emitting cells.
With $H$ the global sweep and $K$ the forward transfer operator, the scattered
importance solves $z=H^\dagger K^\dagger(b+z)$. Multiply its scalar component
by sampled volume and divide by the supplied source volume to obtain the
scattered row. Fold both rows with total emission rates.

The forward aperture sweep computes the count rate independently from the
converged emission and scattering source. The specified aperture trace length
limits the final free flight. Keep the sampled aperture paths inside the
global sphere and test the sensitivity to this cutoff.

The integrated contribution is the negative rate derivative with respect to
local absorption at fixed transfer. Add the final-flight product on aperture
tracks to the [paired global sweep](../src/transport/paired_sweep.c) with
adjoint source $K^\dagger(b+z)$. The global replay stores one track's forward
segment states at a time. The product integral uses the same physical
direction on each segment and has units of counts cm/s.

The [split-sphere tests](../tests/integration/test_detector_response.c)
check rate closure, signed P1 transfer, zero scattering, a passive scatterer,
iteration limits and four independent cell-group absorption perturbations.
These checks use fixed tracks and synthetic coefficients. Sampling error,
region refinement and agreement with independent continuous-energy transport
remain separate validation tasks.

## D017 Generate elastic neutron transfer from ACE

2026-12-13 · Implemented in phase 5 · First part of [D014](#d014-generate-diagnostic-multigroup-data-in-alea)

[alea_nuc_mg_elastic_material](../include/alea_nucdata.h) accepts decoded
neutron tables, number densities, a group grid, a weighting spectrum and an
angular order. It produces total attenuation and elastic-only laboratory
transfer moments in the format consumed by D013. Use a spectrum appropriate
to the plasma and material region. The existing default includes a fission
spectrum at high energies.

Integrate each evaluated center-of-mass angular law over the portion of its
cosine intervals mapping into each outgoing group. Use outgoing speed for
the laboratory angular quadrature to handle hydrogen near zero outgoing
energy. For tabular data, CDF increments set bin mass and PDF endpoints set
the within-bin shape. Weight each incident-energy interval by fluence and
reaction cross section. Sum microscopic group constants by number density.

The [Ni-61 fixture tests](../tests/nucdata/test_elastic_moments.c) compare
moments for 14–14.2 MeV incident neutrons against ALEA continuous-energy
collision samples and exercise a three-group detector calculation at P0–P3.
Both methods read the same ACE table. Independent processing and diagnostic
benchmarks are still required.

Only stationary-target MT=2 events feed this transfer matrix. Other reactions
and scattering below the specified energy cutoff remove particles. Extending
the source to inelastic scattering, multiplication and prompt photons requires
their outgoing distributions and yields.

## D018 Add single-neutron inelastic transfer

2026-12-13 · Implemented in phase 5 · Extends [D017](#d017-generate-elastic-neutron-transfer-from-ace)

[alea_nuc_mg_scattering_material](../include/alea_nucdata.h) adds MT=51–91
to the elastic source. Use aggregate MT=4 only when no partial channel has
positive cross section. Count total attenuation once. Keep the elastic-only
entry point for comparisons. Multiplying reactions still contribute only to
attenuation pending a separate production operator.

For an isolated ACE law 3, project the angular distribution deterministically
at the outgoing energy of the level. Apply the center-of-mass velocity shift
when required. For continuum and mixed laws, reuse the continuous-energy
collision sampler to preserve the joint distribution of energy and angle.
Accumulate laboratory Legendre moments within outgoing groups before applying
the incident fluence and cross section. The seed affects data generation.
Forward and adjoint solves must share the same generated matrix.

Record the seed and draws per reaction per incident quadrature node alongside
the group structure, angular order, subdivisions, spectrum and evaluation.
Vary seeds and sample counts separately from the incident quadrature.
Small signed moments can be dominated by sampling uncertainty.

[Analytic tests](../tests/integration/test_inelastic_material.c) cover level
kinematics, mixture scaling, aggregate exclusion and continuum leakage.
[Ni-61](../tests/nucdata/test_elastic_moments.c) checks the 14–14.2 MeV
P0 sum against the integrated elastic and inelastic cross sections and
compares P1 and P2 across two seeds. These checks use the same evaluation.
Independent processing and tokamak channel benchmarks remain open.

### D018 follow-up on level energies at group boundaries

2026-12-16 · Keep the same group assignment when `long double` runs at
binary64 precision, as observed under Memcheck. For a discrete CM angle,
compare the laboratory energy in MeV with the group edge. When rounding
could change the sign, retain the product and sum residuals with separate
binary exponents. The rounding bound selects the calculation only.
An exact internal tie belongs to the higher-energy group, and the upper
cutoff is inclusive. [Regression tests](../tests/unit/test_elastic_angular.c)
cover both sides of an edge, exact ties and cancellation at extreme scales.

## D019 Separate neutron production from attenuation

2026-12-13 · Implemented in phase 5 · Extends [D018](#d018-add-single-neutron-inelastic-transfer)

Use [alea_nuc_mg_production_material](../include/alea_nucdata.h) to build the
neutron-to-neutron block for non-fission materials. Each incident collision
contributes once to total attenuation. Weight each outgoing distribution by
its mean neutron yield at the incident energy before taking the group average.
This computes the first moment of the neutron population needed for an
expected detector rate. Coincidences between secondaries are outside its scope.

Use ACE TYR and the secondary distribution to process channels together.
Prefer active partials MT=50–91 over MT=4 and MT=875–891 over MT=16.
Determine channel activity over the full pointwise table.
Validate fixed yields and tabulated yields, including interpolation regions.
Split the incident integration at yield knots and at crossings of unit yield.
Reject active fission and unsupported emission laws. Keep the existing elastic
and inelastic entry points available for comparisons.

For each incident group, store an additional macroscopic coefficient in
1/cm, averaged with the same incident fluence as the transfer matrix.

$$
X_g = \left\langle \sum_r \Sigma_r(E)\max(\nu_r(E)-1,0) \right\rangle_g
$$

Compute this quantity before the outgoing cutoff. The P0 production sum may
reach $\Sigma_{t,g}+X_g$. The difference between this bound and the P0 sum
is loss, including neutrons outside the grid. In a forward balance add the
volume integral of $X_g\phi_g$ to external emission. The transfer matrix
already includes the yield, so the solver never adds this term to the source
a second time.

[alea_random_ray_multigroup_production](../include/alea_random_ray.h) and
[alea_detector_response_production](../include/alea_diagnostics.h) take
the extra coefficients in region-major order and report multiplication
in particles/s. Both use the same material data in forward and adjoint
mode. The previous APIs retain the nonmultiplying bound. Check convergence
of both solves. Multiplying kernels do not guarantee source iteration
convergence.

The [Ni-61 fixture](../tests/nucdata/test_elastic_moments.c) checks the
14–14.2 MeV row against pointwise MT=2, 4, 16 and 28 and checks the loss
against MT=102, 103, 107 and 111. A lower-energy detector checks the
scattered Green function against a forward solve. The broad low group and
fast weighting spectrum exercise the coupling only. Independent nuclear
data processing, tokamak benchmarks and photon blocks remain open.

## D020 Generate the prompt neutron-to-photon block

2026-12-13 · Implemented in phase 5 · Extends [D019](#d019-separate-neutron-production-from-attenuation)

[alea_nuc_mg_prompt_photon_material](../include/alea_nucdata.h) accepts
separate neutron and photon grids. Weight the incident neutron groups by
the same spectrum used for neutron transport. Store laboratory Legendre
moments in 1/cm with indices [degree][incident neutron][outgoing photon].
The production vector includes photons outside the outgoing grid and
is indexed by incident neutron group.

Use the decoded photon channels. MF=13 provides the production cross section
directly. MF=12 and MF=16 give photons per parent reaction, so multiply by
the parent cross section once, including for (n,2n). A total production
curve alone does not determine the spectrum. Reject positive-density
nuclides without channels. Compare the channel sum with the ACE total
photon production curve (GPD) separately. Interpolating a product can
differ from multiplying the interpolated factors.

Integrate isolated ACE law 2 lines and supported uncorrelated law 4
distributions deterministically. Split incident quadrature at moving line
crossings. For correlated or compound laws and unsupported exact bin
integrals, sample energy and direction jointly using a recorded seed and
draw count. Photons outside the grid contribute to the pre-cutoff total.
Reuse the generated matrix when applying its transpose in the adjoint.

The [Ni-61 comparison](../tests/nucdata/test_photon_production.c) checks
four photon groups through P2 against continuous-energy samples of all
36 channels for 14–14.2 MeV neutrons. The [detector check](../tests/nucdata/test_elastic_moments.c)
places this rectangular block in a combined matrix with neutron groups
first. Add pre-cutoff photon production to the neutron excess vector for
particle accounting. A photon-only detector then checks the forward rate
against the neutron Green function. The photon groups have synthetic
absorption and zero scattering. Evaluated photon transport and independent
diagnostic benchmarks remain open.

## D021 Generate photoatomic transport for diagnostic photons

2026-12-13 · Implemented in phase 5 · Completes the photon block of [D020](#d020-generate-the-prompt-neutron-to-photon-block)

[alea_nuc_mg_photon_material](../include/alea_nucdata.h) accepts elemental
photoatomic tables and atom densities. Use the same descending photon group
edges as the prompt production block. Use a flat photon weighting spectrum
by default. Supply a representative incident spectrum for each material
when available. Integrate the four partial cross sections on the ACE grid,
splitting at absorption edges, subshell thresholds and the pair threshold.

Stratify by reaction at each incident quadrature node. Sample Rayleigh and
Compton scattering with the continuous-energy form factors and available
Compton profiles. Include detailed subshell relaxation after photoelectric
absorption and Compton scattering. Score the isotropic relaxation photons
in P0. If only averaged fluorescence metadata is present, follow the
continuous-energy sampler and omit the relaxation source. Pair production
adds two isotropic 0.51099895069 MeV photons from annihilation at rest.

Count attenuation once and score extra photons per event before applying
the cutoff. Include a surviving Compton photon in the event multiplicity.
Reuse the generated forward transfer moments for the adjoint. Record the
photoatomic evaluation, spectrum, groups, order, subdivisions, seed and
samples per active channel per incident node.

The [synthetic tests](../tests/integration/test_photon_material.c) compare
angular moments with Thomson and Klein–Nishina integrals for free electrons
and exercise repeated absorption edges, relaxation cascades and cutoff losses.
The [NJOY test 59 comparison](../tests/nucdata/test_photoatomic_relaxation.c)
checks group transfer through P2 against analog photon collisions at
2–2.01 MeV. The [coupled nickel test](../tests/nucdata/test_elastic_moments.c)
uses NJOY test 08 neutron data and EPRDATA14 elemental nickel data. It
compares a photon-only detector rate with the adjoint Green function and
checks the neutron and photon absorption sensitivities by centered differences.
Run the fixtures with the corresponding data targets in tests/nucdata.
These checks exercise a small sphere with coarse groups. Independent
processing, convergence studies and tokamak channel benchmarks remain open.

## D022 Solve coupled neutron and photon diagnostics in two stages

2026-12-13 · Implemented in phase 5 · Builds on D019–D021

[alea_mg_coupled_create](../include/alea_multigroup.h) copies the neutron,
prompt photon and photoatomic blocks supplied for each material. A cell
index maps to a material index or SIZE_MAX for vacuum. Matrices are shared
by all cells of a material. Validate each block against its own production
budget before packing the groups in neutron-first order. Reuse this check
for the immutable model because a second tolerance check on the rounded
sum can reject two valid blocks. Validate source values on every solve.
Count prompt
births before the photon energy cutoff, including photons lost below it.

[alea_random_ray_coupled](../include/alea_random_ray.h) solves the neutron
field first and uses its converged angular moments in the photon source.
In adjoint mode solve photons first and transpose the same prompt transfer
to drive the neutron importance. Both stages use the same chords. Applying
the relative tolerance and iteration limit separately keeps a small photon
signal from disappearing in the neutron convergence test. Check the
convergence flag before using results. A stage without self-scattering
needs one sweep regardless of the initial change in flux.

[alea_detector_response_coupled](../include/alea_diagnostics.h) returns
the forward aperture rate, direct and collided Green coefficients and the
angular forward–adjoint product per cell and group. The collided row
includes neutron-induced photon production. Fold both rows with source
density and physical cell volume to recover the rate.

The [integration checks](../tests/integration/test_coupled_transport.c)
compare both directions with a manually assembled P1 model, reduce prompt
production by 15 orders of magnitude, and test isotropic balance and
reciprocity across a vacuum source and converting shell. The
[nickel checks](../tests/nucdata/test_elastic_moments.c) use the public
interface for both the rate and absorption perturbations. These tests
cover one-way prompt coupling. Photonuclear feedback would invalidate the
two-stage solve. An independent tokamak diagnostic benchmark remains open.

## D023 Independent multigroup particle histories for a spherical benchmark

2026-12-13 · Phase 5 transport comparison · Follows D022

No precomputed reference is required. The [test-only Monte Carlo solver](../tests/reference/mg_sphere.c)
samples uniform isotropic births, flights and collisions in concentric
spherical shells. It uses analytic intersections, a separate random stream
and a transparent one-sided disk. At a collision it samples one outgoing
group in proportion to its P0 production and multiplies the weight by the
sum of retained production coefficients divided by incident attenuation.
The weight can exceed one. Exceeding the collision limit fails the run.
For linear angular densities require three times the absolute first moment
to be at most the zeroth moment. Higher angular orders remain open.

Score track length divided by physical volume for scalar flux. Count accepted
crossings within the last-flight distance, including distance across shell
interfaces. Estimate standard errors from complete source histories. Score
total counts within each history to retain covariance between direct and
collided counts. A single history has undefined standard error (NaN).

2026-12-16 · Check the sphere reference's positive infinity escape marker
explicitly after scoring a possible exterior disk crossing and before
applying the collision cap. Under GCC and Memcheck, `isfinite` alone
can classify a `long double` infinity as finite. The [zero-collision
regression](../tests/unit/test_mg_sphere.c) verifies that an escaping
particle still scores the exterior disk when the collision cap is zero.

The [comparison](../tests/integration/test_mg_reference.c) uses a uniform
source of one neutron per cubic centimetre per second in a 2 cm radius
sphere. The neutron group only converts or disappears. The photon group
can scatter. All direct counts are neutrons and all collided counts are
photons. This separates the components in a single run. A separate signed
P1 conversion check compares the change in mean photon path length with a
chord integral. The comparison between solvers uses P0 because full shells
average away the radial first angular moment.

Run the comparison with the normal test suite or build and execute
`bin/tests/integration/test_mg_reference`. The optional NumPy command
`python3 tests/reference/radial_check.py` reproduces the deterministic targets
by direct quadrature and a radial linear solve. The test allows five combined
standard errors plus 1% for source discretization and aperture quadrature.
It also checks each method against the radial targets independently.

The fixed-seed run used one million source histories and four independent
sets of 8,192 chords per mesh. The ± values below are standard errors of
the mean. The radial values use quadrature order 64.

| Observable | Particle histories | Random Ray, 10 shells | Radial integral |
| --- | ---: | ---: | ---: |
| Mean neutron flux (particles/cm²/s) | 0.710424 ± 0.000636 | 0.710373 ± 0.000041 | 0.710610 |
| Mean photon flux (particles/cm²/s) | 0.893220 ± 0.000983 | 0.889489 ± 0.000435 | 0.892673 |
| Direct rate (counts/s) | 0.386173 ± 0.003577 | 0.387306 | 0.387306 |
| Secondary gamma rate (counts/s) | 0.564860 ± 0.004337 | 0.561505 ± 0.000007 | 0.563118 |
| Total rate (counts/s) | 0.951033 ± 0.005603 | 0.948811 ± 0.000007 | 0.950424 |

One shell gave 0.433575 secondary counts/s, 23% below radial quadrature.
Ten shells reduced that discrepancy to 0.29%. The remaining difference
still exceeds the estimated chord sampling error. Repeating seeds alone
cannot measure this bias. A separate refinement run with 32,768 chords
per seed (3001 and 3002) gave mean secondary rates of 0.544796, 0.558627,
0.562024 and 0.562850 counts/s for 3, 6, 12 and 24 shells respectively.
This motivates source mesh refinement in D024.

The sphere isolates spatial and sampling errors for identical synthetic
group data. It does not validate evaluated nuclear data, toroidal geometry,
or a collimated tokamak camera.

## D024 Subdivide coupled source regions independently of CSG

2026-12-13 · Implements the first spatial refinement step after D023

[alea_mg_coupled_create_meshed](../include/alea_multigroup.h) accepts one
material index and one optional subdivision per CSG cell. Supply a mesh
array with zero cuts for cells that stay intact. The model copies the cuts
and shares the material matrix across all bins of each cell. The original
constructor still uses one region per cell.

Choose one coordinate per cell in cm. Cartesian cuts form parallel slabs.
Radial cuts form concentric spherical shells or cylindrical shells around
an axis parallel to z. CSG boundaries clip each bin. Source regions are
numbered in cell index order, then by increasing coordinate. Each cell has
one more region than cuts. Use `alea_mg_coupled_region_count` to size the
outputs. A region can include disconnected pieces of a cell.

[Sampled chords](../src/transport/random_ray.c) and [aperture rays](../src/transport/diagnostics.c)
use the same [segment splitter](../src/transport/source_mesh.c). Retain
repeated visits to a bin in physical travel order. Replay the split tracks
for adjoint and product sweeps. Supply actual clipped volumes to normalize
Green coefficients. Sampled volumes still define the discrete transpose.
The solver rejects any region missed by the chord set, including empty bins.

The [D023 benchmark](../tests/integration/test_mg_reference.c) now uses
nine radial cuts in a single cell. With seed 3001, its mean fluxes and
detector rates match ten explicit CSG cells within 1e-10. Across the four
seeds the secondary rate is 0.561505 counts/s. [Slab and cylinder tests](../tests/integration/test_source_regions.c)
check asymmetric P1 transfer, nonuniform emissivity, weighted reciprocity,
Green folding, contribution maps and the two visits to an outer annulus.

This first interface supports the coupled solver and detector. A single
coordinate cannot resolve simultaneous radial, vertical and toroidal
variation. Multidimensional meshes, automated clipped volumes and
hierarchical CSG instances remain open.

## D025 Estimate detector uncertainty across independent chord sets

2026-12-13 · Implements the sampling uncertainty milestone after D024

Use [alea_detector_response_replicates](../include/alea_diagnostics.h) with
at least two solves. Replicate i uses the base seed plus i modulo 2^64.
The forward and adjoint within each replicate share the same chords and
the aperture quadrature stays fixed. The direct row has zero chord sampling
variance. Return its coefficients once and estimate the mean and standard
error of each collided coefficient, contribution, forward rate and
multiplication rate. The contribution map belongs to the primary source.

For any additional profile, compute the count rate within each replicate
before estimating its uncertainty. For emissivity density q, physical
region volume V and the two Green components D and S, use

$$
R_i(q)=\sum_{r,g} V_r q_{r,g}(D_{r,g}+S_{i,r,g}),\qquad
\mathrm{SE}(\bar R)=\sqrt{\frac{\sum_i(R_i-\bar R)^2}{n(n-1)}}.
$$

This retains correlations between regions and energy groups without
storing a dense covariance matrix. Supply the profiles at solve time.
Marginal errors alone cannot reconstruct the error for an arbitrary later
profile or the covariance between two different rates. The [online
update](../src/transport/replicate_stats.c) retains only running estimates.
Use absolute errors for small signals. Exceeding an iteration limit, missing
a region or interrupting a solve invalidates the series. Do not select only
the seeds that converge.

2026-12-16 · Scale the mean update independently of the previous standard
error. Combine the two standard error terms by dividing the smaller magnitude
by the larger before squaring, with a separate zero case. This keeps the
result in sample units even when Memcheck evaluates `long double` operations
with binary64 range. For samples −a, a, a the [regression tests](../tests/unit/test_replicate_stats.c)
check the mean a/3 and standard error 2a/3 up to `DBL_MAX`.

[Integration tests](../tests/integration/test_detector_replicates.c) compare
the estimates with two-pass statistics from eight individual calls, including
seed wraparound. They check a second profile against separate forward solves,
a zero profile, and failure after partial completion.

The [C example](../examples/c/diagnostic_replicates.c) uses the D023 sphere
and D024 mesh. After building the libraries, run
`make -C examples/c diagnostic_replicates` and `bin/diagnostic_replicates`.
With four chord sets of 8,192 rays, the uniform profile gives
0.94881107 ± 0.00000710 counts/s. Confine the same emission to the inner
half radius and the folded result is 4.54630567 ± 0.00229462 counts/s.
These errors describe variation between chord sets only. The D023 radial
reference for uniform emission is 0.950424 counts/s. The mesh bias exceeds
the measured sampling error, so a separate refinement study remains necessary.

## D026 Compare two views of a toroidal source against collision integrals

2026-12-13 · First simplified camera benchmark in phase 6

The [camera test](../tests/integration/test_tokamak_camera.c) places a
uniform, isotropic fast-neutron source in the upper half of a solid torus
with major radius 3 cm and minor radius 1 cm. Normalize to one neutron/s.
A local vessel panel and collimator contain two parallel circular ports.
The detector disks look along negative x at z = ±0.45 cm. The lower view
measures response to the upper source, including line-of-sight overlap.
The lower/upper direct ratio measures this geometric cross-talk. It does
not measure electronic cross-talk. The two plasma Green coefficients also
check reflection symmetry when both the source and detector are exchanged.

Use the [synthetic dimensions and coefficients](../tests/reference/tokamak_camera.h)
for both methods. In either solid a fast neutron can produce isotropic
lower-energy neutrons and prompt photons. Both secondary groups undergo
pure absorption. Thus a detected particle has zero or one collision.
The neutron detector's direct and collided terms separate the two neutron
groups. The photon detector has zero direct response. Each channel also
checks nonzero contributions in both the panel and the collimator.

The [independent Monte Carlo reference](../tests/reference/tokamak_camera.c)
samples source points with the toroidal volume Jacobian and samples points
uniformly on the disk. Direct counts use the projected disk area, inverse
square distance and transmission. For each secondary group, sample the
accepted direction and a collision position on that ray. Integrate the
incoming attenuated point-source flux times the production coefficient and
outgoing transmission. Analytic box and bore intersections determine both
optical depths. This method uses no libalea ray tracing or source projection.

For Random Ray, split the two solids into six layers along x, two strips
in absolute y and six height bands. The two plasma regions and background
void bring the total to 75 regions. Extend the explicit exterior vacuum to
8 cm while clipping chords at 7 cm. A coincident outer surface had left a
grazing launch outside the modeled geometry in the larger run. The added
vacuum keeps the launch points inside the geometry without moving the
transport boundary.

Run `make bin/tests/integration/test_tokamak_camera` and then
`bin/tests/integration/test_tokamak_camera` for the regression case.
Set `ALEA_CAMERA_EXTENDED=1` for five sets of 262,144 chords starting at
seed 9001. Both modes use one million independent reference histories
with seed 911. The regression allows four combined standard errors plus
3% of the reference for direct rates or 15% for secondary rates. These
are screening thresholds for this fixture. They do not establish an
accuracy requirement for an installed camera.

Extended results in counts per million emitted neutrons follow. The ±
values are one sampling standard error. Random Ray direct integration uses
fixed aperture quadrature and has no chord sampling variation.

| Channel | Component | Random Ray | Independent MC | Difference |
| --- | --- | ---: | ---: | ---: |
| Upper | Direct fast neutron | 32.1274 | 32.3186 ± 0.0738 | −0.59% |
| Upper | Slow neutron | 0.5526 ± 0.0303 | 0.5920 ± 0.0020 | −6.65% |
| Upper | Secondary photon | 1.1206 ± 0.0588 | 1.1975 ± 0.0040 | −6.42% |
| Lower | Direct fast neutron | 13.9221 | 13.8865 ± 0.0314 | +0.26% |
| Lower | Slow neutron | 0.4681 ± 0.0115 | 0.5113 ± 0.0016 | −8.45% |
| Lower | Secondary photon | 0.9483 ± 0.0232 | 1.0357 ± 0.0031 | −8.44% |

Direct lower/upper ratios were 0.433342 and 0.429677 respectively. The
secondary rates were systematically lower in this run. For the lower view
the gap is about 3.7 combined sampling errors. Resolve the discrepancy with
separate source-mesh, aperture and chord refinement studies before using
these backgrounds quantitatively. The routine four-set, 32,768-chord test
is for regression only. It has enough noise to reverse the ordering of the
secondary signals. This comparison does not cover multiple collisions,
continuous-energy data or full-machine geometry.

## D026b Separate spatial averaging from chord and aperture sampling

2026-12-13 · [Convergence plot](tokamak_camera_convergence.pdf) · [Study output](tokamak_camera_convergence.txt)

Prioritize local refinement of the collimator and verify rates with independent
chord sets. Retain the original aperture rule for this benchmark. Leave the
production solver unchanged until the refined rates have tighter uncertainties.

For each mesh, pair one million collision samples (seed 911) with a second
evaluation of incident neutron flux at a uniform point in the same material
region. Hold the outgoing path and detector weight fixed. Exclude both bores
and use reflection symmetry in y. This isolates the effect of replacing
pointwise flux by a region mean. The table gives the percentage of pointwise
signal lost and the collimator share of that loss on the original mesh.

| View and signal | Original | 2× | 4× | 8× | Collimator share |
|---|---:|---:|---:|---:|---:|
| Upper slow neutron | 6.25% | 3.17% | 1.12% | 0.39% | 75% |
| Upper photon | 5.99% | 2.94% | 1.02% | 0.34% | 73% |
| Lower slow neutron | 4.55% | 2.25% | 0.87% | 0.27% | 80% |
| Lower photon | 4.41% | 2.09% | 0.79% | 0.23% | 78% |

Factors apply in each coordinate. The 2× mesh has 576 material regions
instead of 72 and moves the first |y| cut to the bore radius to avoid empty
regions. The 4× and 8× calculations subdivide the original bins uniformly
and use only the independent Monte Carlo integral.

The single-collision model lets us integrate aperture weights once and fold
them with the fast flux from each coupled Random Ray solve. The regression
checks this calculation against the public solver. Rates below are per million
source neutrons with one sampling standard error, using 262,144 chords per set.
The first three columns use the original mesh.

| View and signal | Mesh-averaged integral | 5 sets | 16 independent sets | 2× mesh, 5 sets |
|---|---:|---:|---:|---:|
| Upper slow neutron | 0.5550 ± 0.0019 | 0.5526 ± 0.0303 | 0.5472 ± 0.0119 | 0.5716 ± 0.0315 |
| Upper photon | 1.1258 ± 0.0038 | 1.1206 ± 0.0588 | 1.1106 ± 0.0235 | 1.1588 ± 0.0604 |
| Lower slow neutron | 0.4880 ± 0.0015 | 0.4681 ± 0.0115 | 0.5080 ± 0.0103 | 0.4748 ± 0.0128 |
| Lower photon | 0.9900 ± 0.0031 | 0.9483 ± 0.0232 | 1.0295 ± 0.0204 | 0.9611 ± 0.0260 |

Seeds 9001–9005 pair the original mesh at 32,768, 131,072 and 262,144 chords
and the 2× mesh at the largest count. Doubling each of four aperture orders
changed every secondary mean by less than 0.022%. The lower photon estimate
moved from 4.2% below the original mesh integral to 4.0% above it with seeds
9101–9116. Chord sampling therefore matters for interpreting the D026 gap.
The refined five-set means all moved toward the pointwise rates. Their
uncertainties still preclude a claim of full convergence. These results
apply only to this synthetic single-collision geometry.

Run the study from the repository root or use the saved output as the first
argument of the plotting command to regenerate the figure directly.

```sh
make bin/tests/integration/test_tokamak_camera
ALEA_CAMERA_STUDY=1 ALEA_HIER_MEMORY_RESERVE_MB=96 bin/tests/integration/test_tokamak_camera camera_convergence > /tmp/camera-study.log
python3 tests/reference/plot_camera_convergence.py /tmp/camera-study.log plan/tokamak_camera_convergence
```

MC rows give mesh factor, component (all, panel, collimator), channel, bin,
then mean and standard error pairs for pointwise, averaged and averaged minus
pointwise rates. RR rows give mesh factor, chords, aperture factor, sets,
channel, bin, mean and standard error. Channels start at zero for upper and
one for lower. Bins 0, 1 and 2 denote fast neutrons, slow neutrons and photons.

## D026c Refine selected parts of the camera without changing the CSG

2026-12-13 · User-defined local mesh for coupled transport

Use [alea_mg_coupled_create_refined](../include/alea_multigroup.h) for a
rectilinear box per selected cell. Pass a zero box for cells that keep their
D024 mesh. A selected cell must have zero D024 cuts. Give the box bounds
and nonuniform cut planes in global cm. The constructor copies the arrays.
The CSG clips every region to its material cell.

Within a cell, index the bins as `(ix * ny + iy) * nz + iz`. Each axis
includes its lower face and excludes its upper face. With `remainder = 1`,
all the material outside the box shares one additional region at the end.
With `remainder = 0`, cover the whole cell. The solver rejects uncovered
segments beyond endpoint roundoff and fails if any declared region receives
no chord length. This includes empty regions inside voids and empty remainders.
Continue to supply physical clipped volumes for the Green coefficients.

For example, the following box creates eight interior bins and a ninth
exterior region in a larger material cell.

```c
const double cut[] = {0.0};
const alea_mg_refinement_box_t box = {
    .lo = {-1,-1,-1}, .hi = {1,1,1},
    .cut_count = {1,1,1}, .cuts = {cut,cut,cut}, .remainder = 1
};
```

[Transport tests](../tests/integration/test_source_regions.c) compare a
nonuniform 2 × 2 × 2 box and its remainder to explicit CSG cells. They check
sampled volumes, weighted reciprocity, the forward and adjoint fields,
direct and collided Green coefficients, contributions and folded rates.
The splitter preserves the order of repeated crossings in both directions.

### Camera study

Keep the original 14 CSG cells. Within each x layer, refine the central
strip around both bores and part of the outer strip. Choose the lateral
extent using the disk radius plus the distance to the disk times the tangent
of the acceptance half-angle. The final layer sees only the inside of the
bores. The test verifies this bound. A multiple-scattering problem would
also need to resolve material beyond this cone.

The local mesh has 3,437 material regions plus two plasma regions and one
exterior. That is 25.4% fewer material bins than the nominal 4× uniform
grid (4,608) and 90.7% fewer than the 8× grid (36,864). The uniform counts
are before removing empty bins. D026b evaluated those grids by integration
only, so these counts do not measure a speedup.

The independent collision integral uses four million paired histories with
seed 17321, separate from the layout trials. The projection loss measures
the change in response caused by averaging incident flux within a region.
It is below 1% in all four cases, including three standard errors of the
paired difference. This check covers a synthetic single-collision camera.

[Independent seed results](tokamak_camera_local.csv) · [Convergence plot](tokamak_camera_local.png)

Each of 48 independent Random Ray sets uses 1,048,576 chords, for 50,331,648
chords in total. The five-set pilot (9001–9005) gave relative standard errors
of 1.65–2.62%. The table uses only the subsequent series (9201–9248).
Rates are counts per million source neutrons. The ± values give one standard
error across sets. The last column compares the Random Ray mean to the
pointwise reference.

| Signal | Pointwise | Mesh average | Spatial loss | Random Ray | Relative SE | Difference |
|---|---:|---:|---:|---:|---:|---:|
| Upper slow neutron | 0.58963 | 0.58503 | 0.78% | 0.58157 ± 0.00518 | 0.89% | −1.37% |
| Upper photon | 1.19277 | 1.18411 | 0.73% | 1.17706 ± 0.01010 | 0.86% | −1.32% |
| Lower slow neutron | 0.51120 | 0.50720 | 0.78% | 0.50235 ± 0.00409 | 0.82% | −1.73% |
| Lower photon | 1.03516 | 1.02761 | 0.73% | 1.01760 ± 0.00805 | 0.79% | −1.70% |

The Random Ray means lie within 1.2 combined standard errors of the
mesh-averaged integral. The separate spatial and statistical targets are
met. Total accuracy within 1% remains unproven. Detector bins share
histories, so their deviations are correlated. Prioritize reducing the
chord cost in D026d before considering automated gradient or adjoint
refinement. The acceptance cone alone cannot guide multiple scattering.

Run the following commands at the repository root. Set
`ALEA_CAMERA_LOCAL=1` for the shorter pilot. The plotting script reads the
saved seed series and the D026b log. The 48 sets were evaluated in six
batches of eight and combined in seed order.

```sh
make bin/tests/integration/test_tokamak_camera
ALEA_CAMERA_LOCAL=precision ALEA_HIER_MEMORY_RESERVE_MB=96 bin/tests/integration/test_tokamak_camera camera_local_refinement
python3 tests/reference/plot_camera_local.py
```

## D026c.1 Reduce the cost of constructing Random Ray tracks

2026-12-13 · Chord generation, flight limits and region mapping

Keep the existing cosine incidence law and Philox stream. Index each
endpoint draw by the global ray number so worker scheduling cannot change
the sample. Supply each chord length in cm to the existing internal segment
query. The old call traced up to the sphere diameter even for short chords.
Keep the physical endpoint check when converting returned rows to tracks.

Parallelize track construction with the existing TinyPar executor. Preserve
the original ray order and the direction of travel within every ray. This
keeps downstream reductions in the same order, including for the discrete
adjoint and forward–adjoint product. Keep aperture quadrature, transport
iteration, public interfaces and the shared raycasting module unchanged.
General raycaster investigation (D026c.2) is independent.

Each worker maps a contiguous range into private buffers. Merge these in
ray order and adjust offsets by the preceding segment counts. Release the
raycast batch before allocating the final merged arrays. The one-worker
path transfers buffer ownership directly. Nested operations run serially.

### Performance and replay

Five alternating pairs of fresh processes timed one forward
`alea_random_ray_coupled` call each on the local D026c camera. Both builds
used GCC with `-O3`, eight workers, seed 9001 and 1,048,576 chords. Times
include track preparation and transport. Camera construction, aperture
integration and reference calculations were outside the timer.

| Measurement | D026c | D026c.1 |
|---|---:|---:|
| Median elapsed time | 4.384 s | 2.269 s |
| Observed range | 4.195–4.619 s | 2.170–2.397 s |
| Median peak process RSS | 274 MiB | 210 MiB |
| Ordered transport segments | 2,273,450 | 2,273,450 |

The 1.93× speedup is specific to this geometry, machine and workload.
A separate replay compared directions, offsets, region indices, lengths
and ray weights against the original implementation with 1, 3 and 8
workers. All six camera cases matched byte for byte, including uneven
ranges. Flux, sampled volumes and multiplication also matched in the two
large cases. The [regression test](../tests/integration/test_random_ray.c)
retains the original sampling and diameter-clipping path as a reference.

When the launch sphere coincides with a cell boundary, a per-ray limit can
change endpoint rounding. Among successful isolated sphere checks with
radii 1, 7 and 100 cm the largest observed change from diameter clipping
was 2.12e-12 cm. Results agreed exactly across worker counts. A larger
grazing-ray test exposed a pre-existing coverage failure in both paths.
To reproduce, use a single sphere centered at (1, 2, 3) cm, radius 1 cm,
seed 1234 and 131,071 chords. Ray 92070 (zero-based) traverses an unexpected
exterior interval. Investigate separately in the raycasting module. Keep
the Random Ray coverage check strict.

## D026d Focus Random Ray sampling on a diagnostic region

2026-12-13 · Optional importance sampling for coupled neutron and photon solves

Keep uniform sampling as the default. Configure a focus sphere on the
coupled model before using it. Provide global coordinates and radius in cm
and allocate a fraction of each independent set to lines crossing the sphere.
The original solver options and the physical vacuum boundary stay unchanged.
Use the same model and seed for a forward–adjoint pair. Synchronize changes
to the model with all solves.

For example, the synthetic camera uses the following parameters.

```c
const double center[3] = {5.3, 0, 0};
alea_error_t status = alea_mg_coupled_set_ray_focus(model, center, 1.6, 0.8);
```

Check the return code before solving. Restore the original sampler with
`alea_mg_coupled_set_ray_focus(model, NULL, 0, 0)`.

### Sampling law

Let the physical sphere have radius R and the contained focus sphere
radius r. Of N chords, draw K using the focus sphere and N − K globally.
Use the actual fraction f = K/N after rounding and retaining at least one
draw in each group. Extend each focused line to the outer sphere in both
directions. This preserves incoming radiation from the plasma and the
physical path through the entire model.

For each direction, a uniform global line has a uniformly distributed
impact point on a disk of area πR². The focused proposal restricts that
point to a disk of area πr². Use the inverse mixture density relative to
the global law for **every** chord, including global draws crossing the
focus. With H = 1 for a line crossing the focus and 0 otherwise, the
projected area represented by the chord is

```text
(πR² / N) / (1 − f + H f R²/r²).
```

Apply this weight once to the track integrals, sampled volumes, leakage
and paired products. Attenuation still uses geometric lengths. The
mixture preserves linear integrals in expectation. Region averages are
ratios of sampled quantities, so finite-set bias remains possible.
Estimate uncertainty across independent sets. A small global allocation
can reduce accuracy away from the focus or miss regions entirely.

### Two-channel camera benchmark

The 1.6 cm sphere centered at (5.3, 0, 0) cm covers both views across the
panel and collimator. The acceptance cone bounds the greatest transverse
distance to a visible point. The squared distance to the chosen center is
convex along x, so the [test](../tests/integration/test_tokamak_camera.c)
checks both ends of the metal block. This choice is specific to the
single-collision camera.

[Focused results](tokamak_camera_focus.csv) · [Uniform results](tokamak_camera_local.csv) · [Comparison](tokamak_camera_focus.png)

Use the D026c mesh and aperture weights for both series. Uniform sampling
uses 48 sets of 1,048,576 chords (seeds 9201–9248). Focused sampling uses
32 sets of 131,072 chords (seeds 9401–9432), each with 104,857 targeted
and 26,215 global draws. The table gives counts per million source neutrons
with one standard error across sets. The reference is the independent
four-million-history integral evaluated on the same spatial mesh.

| Signal | Reference | Uniform | Focused | Focused relative SE |
|---|---:|---:|---:|---:|
| Upper slow neutron | 0.58503 | 0.58157 ± 0.00518 | 0.58637 ± 0.00404 | 0.69% |
| Upper photon | 1.18411 | 1.17706 ± 0.01010 | 1.18624 ± 0.00793 | 0.67% |
| Lower slow neutron | 0.50720 | 0.50235 ± 0.00409 | 0.51035 ± 0.00279 | 0.55% |
| Lower photon | 1.02761 | 1.01760 ± 0.00805 | 1.03367 ± 0.00545 | 0.53% |

All four focused means are within 1.1 combined standard errors of the
mesh reference. Both series met the 1% relative sampling target. The
focused series used 4,194,304 chords versus 50,331,648 globally sampled
chords. The same eight-worker machine with GCC `-O3` took 50.8 s and
110.5 s respectively for the two sets of forward solves and detector
folds, excluding geometry setup, aperture integration and the independent
reference. This single timing comparison gives a 2.18× speedup. Focused
chords more often traverse finely subdivided material, so each costs more.
The spatial averaging error from D026c remains. The four response bins
share chords and are correlated.

To repeat the study, run from the project root. The plotting script reads
the saved CSV files. Each FOCUS line in the test log contains the seed and
the four rates in table order.

```sh
make bin/tests/integration/test_tokamak_camera
ALEA_CAMERA_LOCAL=focused ALEA_HIER_MEMORY_RESERVE_MB=96 bin/tests/integration/test_tokamak_camera camera_local_refinement
python3 tests/reference/plot_camera_focus.py
```

## D027 Share tracks across detector tallies and select the solve direction

2026-12-13 · Coupled Random Ray detector modes

Use [alea_detector_response_many](../include/alea_diagnostics.h) for one
or more detector responses on the same model and chord set. A tally pairs
one aperture with one response vector. Repeat an aperture with different
response vectors for separate measured energy bins. All tallies use the
same focus settings, group data and source region ordering.

| Mode | Plasma source | Forward solves | Adjoint solves | Requested results |
|---|---|---:|---:|---|
| ALEA_RR_FORWARD | Required | 1 | 0 | Detector rates |
| ALEA_RR_ADJOINT | Omitted | 0 | One per tally | Direct and scattered Green rows |
| ALEA_RR_COMBINED | Required | 1 | One per tally | Rates, Green rows and optional contribution maps |

For flux alone without detectors, continue to use `alea_random_ray_coupled`.
The detector API returns response coefficients for an aperture. A
volumetric importance source in the flux API has a different normalization.

### Reuse Green rows for several plasma profiles

Allocate one report per tally and two arrays of
`tally_count * region_count * group_count` doubles. The neutron groups
precede the photon groups. Supply physical clipped volumes for the potential
emission regions, including portions outside the aperture view. Zero volume
excludes a source column. Passive regions still participate in transport.

```c
alea_error_t status = alea_detector_response_many(
    sys, model, ALEA_RR_ADJOINT, detectors, tally_count, NULL, &options,
    direct, scattered, NULL, reports, NULL);
```

Check for ALEA_OK and convergence of every requested solve. An iteration
limit returns ALEA_OK with an unconverged report. A runtime failure or
iteration limit clears all rates and row and map data for the batch.
Discard outputs on any input validation error. A skipped direction has
no iterations. The adjoint call has no rate until a source
is specified. For tally t, region r and group g, use the index
`i = (t * region_count + r) * group_count + g`. Multiply
`direct[i] + scattered[i]` in counts per emitted particle by the source
density in particles/(cm³ s) and the region volume in cm³, then sum over
regions and groups. For region-integrated emission, multiply by that
emission directly. Reuse these coefficients while the geometry, material
data, detector response and source basis remain fixed.

To score detector rates from a given source density, request only the
forward solve.

```c
status = alea_detector_response_many(
    sys, model, ALEA_RR_FORWARD, detectors, tally_count, source, &options,
    NULL, NULL, NULL, reports, NULL);
```

For an absorption sensitivity map, use combined mode with a third array
of the same size. A NULL contribution array skips the paired product.
Each map depends on the specified source. A source attribution obtained
by folding a Green row has a different meaning.

```c
status = alea_detector_response_many(
    sys, model, ALEA_RR_COMBINED, detectors, tally_count, source, &options,
    direct, scattered, contribution, reports, &multiplication);
```

The tallies share the same sampled chords and therefore can have correlated
errors. For uncertainty in a sum or difference, form that quantity within
each independent chord set before estimating its standard error.

### Verification on the synthetic camera

The [camera regression](../tests/integration/test_tokamak_camera.c) obtains
four source-free rows on focused tracks, then folds the same rows against
two different profiles. The upper half of the plasma emits 100% and 25%
of the source respectively. Each folded rate agrees with the corresponding
forward-only aperture signal within a relative tolerance of 1e-10. The
forward-only calls omit the physical volumes because the source already
specifies emission density.

A separate instrumented comparison used 32,768 chords, seed 9001 and
the original aperture quadrature in both uniform and focused sampling.
Each requested output matched its value from four individual combined
calls to the pre-D027 API, including the contribution arrays. The counters
below measure solves per independent chord set.

| Four responses | Track builds | Forward | Adjoint | Paired sweeps |
|---|---:|---:|---:|---:|
| Four individual combined calls | 4 | 4 | 4 | 4 |
| Forward only | 1 | 1 | 0 | 0 |
| Adjoint only | 1 | 0 | 4 | 0 |
| Combined without maps | 1 | 1 | 4 | 0 |
| Combined with maps | 1 | 1 | 4 | 4 |

Each tally still traces its own aperture quadrature. Sharing these aperture
paths between energy bins is a separate optimization. The C interface
returns arrays in memory. The Python workflow and persistent matrix format
remain future work.

## D028 Save Green rows for new plasma profiles

2026-12-13 · Coupled Random Ray matrix persistence

Use the [Green matrix API](../include/alea_diagnostics.h) to separate
transport from profile evaluation. Only the emission density may change.
Check the model identity, group and region order, scoring volumes and
detector responses before reusing a file. Changes to transport or detector
settings require new rows. Source-dependent contribution maps still require
a combined solve.

For each independent chord set, run D027 in adjoint mode with all tallies.
Check the return code and convergence of every adjoint before saving.
Keep one copy of the deterministic direct response and all scattered rows.
The seeds are consecutive starting at `first_seed`, modulo 2⁶⁴. Use identical
aperture quadrature, materials, geometry and sampling options throughout.
The file cannot establish convergence or independence from the arrays alone.

### File layout

All numeric fields are little endian. Arrays are contiguous in C order with
the last index varying fastest. Let G = N + P, with neutron groups first.

| Contents in file order | Encoding | Meaning |
|---|---|---|
| ALEAGRN1 | 8 ASCII bytes | Format and version |
| T, R, N, P, S, first_seed, L | Seven unsigned 64-bit integers | Tallies, regions, neutron groups, photon groups, samples, initial seed, metadata bytes |
| Metadata | L bytes without a terminating NUL | Caller-supplied provenance |
| Volumes | binary64 [T,R] | Physical scoring volumes in cm³, zero for excluded sources |
| Direct | binary64 [T,R,G] | Direct counts per emitted particle |
| Scattered | binary64 [S,T,R,G] | Collided counts per emitted particle by chord set |
| Checksum | Unsigned 64-bit integer | FNV-1a 64 of all preceding bytes |

Use UTF-8 JSON for metadata. Include the geometry and region mapping,
material and nuclear data versions, group edges and energy units for each
species, source normalization, ordered detector bins and response functions,
quadrature, ray settings and code version. The C library treats the text as
opaque. The camera fixture uses synthetic groups without physical energy
boundaries. The checksum detects accidental damage and provides no
authentication.

The writer closes a temporary file in the destination directory before
atomically replacing the destination. Storage in bytes is
`72 + L + 8*T*R*(1 + G*(1 + S))`. The reader checks the file size before
allocating the payload and defaults to a 2 GiB limit.

### Folding and uncertainty

For each profile and tally, sum density × volume × (direct + scattered)
over regions and groups separately for each chord set. The mean is in
counts/s for a density in particles/(cm³ s). Estimate the standard error
as the sample standard deviation of these rates divided by √S. This
retains correlations between columns. With one sample the error is
unavailable (NaN). The error covers sampling only. To estimate uncertainty
on differences or ratios between detector rates, form the derived quantity
within each set first.

After reading a matrix, check its metadata and dimensions before building
the density array. Pass a contiguous array in profile, region, group
order. A region with zero scoring volume for any tally requires zero
emission in all profiles. Allocate one result per profile and tally.

```c
alea_green_matrix_t *matrix = NULL;
alea_error_t status = alea_green_matrix_read(path, 0, &matrix);
if (status != ALEA_OK) return status;
/* Here the caller has matched the file to the input and output buffers. */
status = alea_green_matrix_fold(matrix, density, profile_count, rates);
alea_green_matrix_destroy(matrix);
if (status != ALEA_OK) return status;
```

The [camera test](../tests/integration/test_tokamak_camera.c) writes
four responses before specifying the source. It destroys the model and
folds two profiles from disk against the same chord sets as the forward
reference. For two sets the reference standard error is half the absolute
difference of the forward rates. This checks consistency of storage and
folding. Two sets are insufficient for a precision study.

Run the example from the repository root with a new output filename.
The [standalone reader](../tests/reference/fold_camera.py) checks this
fixture and uses integrated fast neutron emission in the two half-tori.

```sh
make bin/tests/integration/test_tokamak_camera
ALEA_CAMERA_GREEN_PATH=camera.grn bin/tests/integration/test_tokamak_camera camera_reuse_adjoint_rows
python3 tests/reference/fold_camera.py camera.grn --upper 1
python3 tests/reference/fold_camera.py camera.grn --upper 0.25 --emission 1
```

In the D028 check, a separate C process folded 101 profiles with upper
fractions from 0 to 1 in steps of 0.01 and total emission of 10¹⁴ fast
neutrons/s. Across all four responses the maximum absolute difference
between C and Python divided by the corresponding mean rate was
3.42 × 10⁻¹⁶ for rates and 1.93 × 10⁻¹⁶ for standard errors.
Both calculations used the same saved coefficients.

## D029 Score the vector contributon current

2026-12-13 · Directional product during paired replay

Use [alea_detector_response_currents](../include/alea_diagnostics.h) for a
combined forward and adjoint solve. The volume integral returned for a
detector, region and group is

$$
\mathbf{J}_{d,r,g}=\int_{V_r} dV\int_{4\pi} d\Omega\,
\Omega\,\psi_g(\mathbf x,\Omega)\psi^\dagger_{d,g}(\mathbf x,\Omega).
$$

The three Cartesian components have units of counts cm/s. Divide by the
physical volume to obtain a region average in counts/(cm² s). Green row
volumes may deliberately be zero for passive regions. Such regions still
carry response and require their actual volumes for this normalization.

Use the same [segment product](../src/transport/paired_sweep.c) as D016
and multiply by the physical forward unit vector. The direction is the
negative of the launch direction for [aperture rays](../src/transport/diagnostics.c).
This retains directional correlation along the ray even for isotropic
scattering. Independently averaging the two fluxes would lose that
correlation. Storage for the optional vector is three doubles per tally,
region and group. The D028 file remains source independent and cannot
reconstruct a current for a new profile.

## D030 Score oriented crossings of internal region interfaces

2026-12-13 · Optional surface tallies

Use one row of labels per requested surface in transport region order.
Assign −1 to the upstream side, +1 to the downstream side and 0 to
regions excluded from the tally. A surface is the union of interfaces
between opposite labels. This also works for two subregions of one CSG
cell. Align the transport mesh with a desired plane before solving.
A plane that cuts through the interior of a region cannot be selected
by a label. Track endpoints at the aperture and outer sphere do not
count as internal crossings.

For example, consider one detector, four regions in upstream to
downstream order, two neutron groups and one photon group. This call
scores the interface between the two upstream and two downstream
regions without allocating either volume map.

```c
const signed char sides[] = {-1, -1, 1, 1};
alea_contributon_crossing_t crossings[3];
alea_contributon_tallies_t tallies = {
    .surface_count = 1, .sides = sides, .crossings = crossings
};
double direct[12], scattered[12];
alea_detector_result_t results[1];
alea_error_t status = alea_detector_response_currents(
    sys, model, &detector, 1, source, &options, direct, scattered,
    NULL, results, NULL, &tallies);
```

Check `status == ALEA_OK` and both `results[0].forward.converged` and
`results[0].adjoint.converged` before using any score.

For each physical crossing, multiply the forward and adjoint angular
fluxes at that point. On a global chord use its projected area and focus
multiplier. On the final flight the aperture importance already contains
the detector response and quadrature weight. The projected measure already
accounts for the angular cosine. Applying another cosine or multiplying by
a segment length would bias the crossing score.

Store −1 to +1 and +1 to −1 in separate bins, each in counts/s. These
labels describe travel direction. Signed approximations to the fields
retain their sign. Sum the difference over neutron and photon groups.
For a converged solve with a positive rate, the following gives a net
percentage for surface s and detector d.

```c
double net = 0;
for (size_t g = 0; g < groups; ++g) {
    alea_contributon_crossing_t c =
        crossings[(d * surface_count + s) * groups + g];
    net += c.positive - c.negative;
}
double percent = 100.0 * (net / results[d].rate);
```

A complete cut with all external emission upstream and the detector
downstream should recover the rate for a consistent coupled solve. Include
all energy groups and particle species, even if the detector measures
only photons. A patch measures net flow, which can be negative. Gross
crossings can exceed the response if paths recross a surface. Neither
quantity is a count of distinct histories. Only add percentages for a
disjoint partition of the same cut. For sampling studies, preserve the
pairing between numerator and denominator for each independent ray set.

## D031 Check surface balance on the toroidal camera

2026-12-13 · Internal consistency of coupled transport

The [camera regression](../tests/integration/test_tokamak_camera.c) splits
the exterior vacuum at the seven x boundaries of the material layers.
The torus sits upstream of every plane. An upper aperture records fast
neutrons, slow neutrons and photons in separate detector bins. Each cut
must reproduce each rate to a relative tolerance of 1e-10. The closed
plasma boundary and the first plane carry the entire signal in the fast
neutron group. At the last plane the signal is in the detected group.
The x = 5 cm plane also has two disjoint masks for vacuum and metal.
Vacuum includes the bores and the space outside the block.

For direct fast neutrons in the final vacuum slab, the x component of
the integrated current equals the rate times the distance from the last
plane to the aperture. This checks vector magnitude and direction against
geometry. For nonnegative fields the vector norm cannot exceed the scalar
segment integral. These checks test the discrete transport balance.
They do not measure bias from discretization or synthetic group data.

## D032 Visualize the upper photon channel

2026-12-13 · [Camera current plot](tokamak_camera_currents.png)

Use 16 focused sets with seeds 9401 through 9416, 65,536 chords each,
and the D031 coarse mesh. For each set, normalize by that set's photon
rate before averaging. At x = 5 cm the following two partitions describe
the same net response.

| Partition | Mean fraction | Standard error in percentage points |
|---|---:|---:|
| Vacuum | 20.874% | 0.205 |
| Metal | 79.126% | 0.205 |
| Neutrons | 35.841% | 0.426 |
| Photons | 64.159% | 0.426 |

The neutron share at this plane represents neutrons whose downstream
conversion contributes to the photon detector. The largest relative
imbalance over the seven planes and 16 sets was 1.2 × 10⁻¹⁴ for this
channel. This precision is a property of the balance check alone. The
standard errors describe chord sampling on a fixed mesh. The physical
fractions also depend on spatial resolution and aperture quadrature.

For the projected vector plot, sum the integrated metal currents over
both y strips and all groups, divide by the projected x–z bin area and
normalize by the detector rate. Color shows the magnitude of the mean
projected vector. Arrows show direction where this magnitude exceeds
1% of its maximum. The coarse projection does not resolve trajectories
inside a bin. Use direct crossings for the surface percentages.

To reproduce the study and its independent balance checks, run the
following commands with NumPy and Matplotlib installed.

```sh
make bin/tests/integration/test_tokamak_camera
ALEA_CAMERA_CURRENTS=1 bin/tests/integration/test_tokamak_camera camera_contributon_balance > currents.log
python3 tests/reference/plot_camera_currents.py currents.log plan/tokamak_camera_currents.png
```

## D033 Score planes and circular patches

2026-12-13 · User-defined surfaces during combined transport

Use [alea_detector_response_planes](../include/alea_diagnostics.h) to
place a scoring plane without changing the geometry or the source mesh.
Supply a point in cm and a nonzero normal pointing toward the positive
side. Radius zero selects the full plane within the traced domain. A
positive radius in cm selects a disk centered at that point. Each tally
is independent. Overlapping disks and their parent plane will include
some of the same crossings.

For example, measure the entire x = 5 cm cut and the upper bore of the
synthetic camera on the same tracks.

```c
const alea_contributon_plane_t planes[] = {
    {{5, 0, 0},    {1, 0, 0}, 0},
    {{5, 0, 0.45}, {1, 0, 0}, 0.29}
};
alea_contributon_crossing_t crossings[2 * 3];  /* one detector, three groups */
alea_detector_result_t result;
alea_error_t status = alea_detector_response_planes(
    sys, model, &detector, 1, source, &options, direct, scattered,
    NULL, &result, NULL, planes, 2, crossings);
```

Check for success, both convergence flags and a positive detector rate
before reporting percentages. The output layout is
`[detector][plane][group]`. Sum positive minus negative over groups
and divide by the detector rate to obtain a net fraction. Dividing by
the full plane score instead measures how the current passing through
that plane is distributed.

At each intersection, advance the forward flux from the physical segment
entrance and the adjoint importance from its exit to the same point.
Use the paired product with the D030 crossing weights. Count an internal
segment boundary only once. Exclude both endpoints of the full ray
and paths parallel to the plane. Scoring includes the global chords
and the final flight to the aperture.

### Balance and spatial discretization

The [camera comparison](../tests/integration/test_tokamak_camera.c)
replaces the subdivided vacuum of D031 with one region covering both
bores and the exterior. It compares all seven planes to the interface
estimator for each direction, group and detector bin. A tilted plane
between the plasma and panel checks a cut away from any material face.
The upper aperture acceptance cone at x = 5 cm stays inside the block
and misses the lower bore. Direct fast neutron current through the upper
disk must therefore equal the earlier vacuum patch score.

The transport discretization averages the scattering source within a
region. A scoring plane can divide that region into two parts with
different local collision rates. In that case the discrete gain and loss
terms need only balance over the whole region. A plane cutting through
it can show a net current different from the detector rate even when
both iterations have converged. Do not silently rescale the score to
force closure. For quantitative attribution, compare with a mesh that
puts a region boundary at the cut and check refinement sensitivity.

### Upper photon response on two meshes

For seeds 9401 through 9408, use 65,536 focused chords per set and hold
25 parallel scoring planes fixed while doubling the resolution along each
material mesh axis. The midpoints of the six original layers become
boundaries on the refined mesh. Each entry is the mean of the per-set
net current divided by that set's detector rate. Errors are one standard
error from chord sampling in percentage points.

| Scoring surface | Original mesh | Refined mesh |
|---|---:|---:|
| Full plane at x = 4.625 cm | 98.20% ± 0.11 | 100% |
| Full plane at x = 5 cm | 100% | 100% |
| Full plane at x = 5.09375 cm | 98.84% ± 0.10 | 99.42% ± 0.07 |
| Full plane at x = 5.1875 cm | 98.77% ± 0.12 | 100% |
| Full plane at x = 5.5625 cm | 100.56% ± 0.09 | 100% |
| Upper bore disk at x = 5 cm | 20.83% ± 0.32 | 22.99% ± 0.36 |

Each aligned full cut recovered its own mesh's detector rate within a
relative tolerance of 1e-10. The bore fraction changed by about 2.16
percentage points even though the full cut at that position balanced on
both meshes. Balance alone cannot establish convergence of a patch score.

Reproduce the two-mesh study from the repository root.

```sh
make bin/tests/integration/test_tokamak_camera
ALEA_CAMERA_CURRENTS=planes bin/tests/integration/test_tokamak_camera camera_contributon_balance
```

## D034 Prioritize Python access to the coupled detector workflow

2026-12-13 · Native PyAlea diagnostics

Expose the existing detector and Green matrix APIs in Python before
adding further solver features. Use the same System geometry and the
same multigroup solver as C. Keep caller-supplied group data, cell
indices, mesh cuts, source normalization and angular order explicit.
Use the configuration dictionary convention of `transport_run`.
The [binding guide](../bindings/python/README.md#random-ray-diagnostics)
describes the inputs, result arrays and their units.

Use `detector_response` to select the forward, adjoint or combined
calculation. The combined mode can return the paired product, vector
current, region-interface scores or geometric plane and disk crossings.
Keep the existing distinction between source-independent Green rows
and source-dependent contribution maps. Use `green_matrix_write`,
`green_matrix_read` and `green_matrix_fold` with the D028 format.
One scattered sample corresponds to one independent set of rays.
Folding densities within each sample preserves the column correlations.

The [Python camera](../examples/python/03_random_ray_camera.py) builds
the D028 two-channel geometry directly from PyAlea primitives. It uses
the same two neutron groups, one photon group, 75 source regions and
four detector responses. The embedded synthetic transfer matrices
make this a quick test without a nuclear data installation. The two
seeds 9401 and 9402 are sufficient for checking the interface.
Precision studies require additional samples.

### Absorption check

At fixed group transfer and source, the derivative of the detector rate
with respect to fast neutron absorption in the collimator equals the
negative sum of the fast group contribution over the collimator regions.
The example changes the fast total by ±10⁻⁵ cm⁻¹ while keeping transfer
fixed. Both forward solves use the same seed and focus as the combined
solve. Check the derivative by central differencing, then use it to
estimate the fractional effect of adding 0.01 cm⁻¹ absorption. This
linear estimate applies to a small pure absorption perturbation. A
material substitution that changes scattering or photon production
requires the corresponding transfer changes.

### Scope

The initial Python interface constructs a coupled model for each solve.
It supports one-dimensional source mesh cuts in individual cells.
Local refinement boxes, automatic nuclear data preparation and persistent
transport states for replay remain future work. Users can already vary
plasma profiles without geometry or transport by reloading a matrix.

### Cross-checks

In the two-seed camera run, the Python build reproduced every direct
and scattered entry of the C regression file and its physical volumes
exactly. Reading and writing that file through PyAlea preserved its bytes.
The Python 3.13 and 3.14 builds produced identical example files. For 101
profiles at 10¹⁴ fast neutrons/s, the largest difference from the
standalone reference reader divided by the mean rate was below 4 × 10⁻¹⁶
for both the mean and its standard error. These are interface checks
using the same transport model.

The Python configuration snapshots the system and input arrays for a
solve. This keeps them alive through native execution at the cost of
additional memory. Nonconvergence raises an exception. Successful calls
return reports for each detector, with a missing solve direction represented
by `None`. See the [solver tests](../bindings/python/tests/test_diagnostics.py)
and [file tests](../bindings/python/tests/test_green.py).

## D035 Explore source profiles and absorption changes in Jupyter

2026-12-13 · Interactive camera study

Use the [notebook](../examples/python/04_camera_diagnostics.ipynb) and
[CameraStudy](../examples/python/camera_study.py) to exercise D034 with
the same geometry and synthetic cross sections as the command-line camera.
Keep plotting and widget dependencies optional for the Python package.

For each ray seed, solve the two unit fast-neutron sources with identical
rays. At fixed geometry, materials and detector responses, a mixture of
these sources gives the corresponding linear combination of their forward
fields. Fold the Green matrix per seed for rates and sampling errors.
Store the two source-dependent contribution maps and signed crossings
separately in memory. The Green file alone cannot reconstruct those maps.

The [dashboard](tokamak_camera_dashboard.png) sums the volume-integrated
fast contribution over the two y strips and divides by detector rate.
Each bin is in cm. For added absorption in the collimator, sum only its
bins and multiply by the negative absorption increment in inverse cm
to estimate the fractional rate change. The verification button changes
the fast total with all production terms fixed and recomputes the forward
response on the same rays. Large changes can exceed the linear regime.

The [tests](../bindings/python/tests/test_camera_study.py) compare a mixed
profile with native solves, check complete-plane balance and verify the
slope by finite difference. Two seeds suffice to exercise the interface.
These comparisons use the same solver and provide no independent physics
benchmark.

## D036 Resolve the plasma Green functions in R and Z

2026-12-13 · Spatial detector response

The two half-tori in D034 allow only two emission coefficients per group
and detector. For the [spatial maps](tokamak_camera_green.png), split
the plasma into ten Z slabs with cylindrical cuts in major radius.
Of 100 rectangles, 88 intersect the plasma with positive volume. Integrate
the toroidal volume element over each clipped bin. Use the same camera
materials, bores and apertures as D034.

Run the adjoint without prescribing a plasma profile. The array order is
detector, Z, R, emitted group. Each coefficient is the expected count per
isotropic particle emitted uniformly in that toroidal bin. Multiply by
the bin emission rate to get its contribution to the detector rate.
Toroidal averaging removes angular location around the machine. Resolving
a localized emitter would require additional spatial resolution in azimuth.

The [notebook](../examples/python/05_plasma_green.ipynb) increases aperture
quadrature from 8 × 12 to 48 × 64 polar cosine and azimuth bins. Refining
the angular quadrature reduced visible banding in the direct response.
Average scattered terms over four sets of 131072 chords. Sampling noise,
aperture discretization and volume averaging remain sources of error.

## D037 Separate geometrical visibility, penetration and sampling error

2026-12-13 · Upper neutron camera validation

Use [the validation notebook](../examples/python/06_camera_validation.ipynb)
to compare the native aperture sweep with a source-to-disk Sobol integral.
The new C function `alea_direct_green_many` and Python function
`pyalea.direct_green` trace the meshed detector rows without a random
track set. This lets small clipped source bins contribute even when no
random chord would have sampled them. Physical source volumes and the
aperture rule still determine the normalization and discretization error.

### Visibility and opacity

Scale both metal layers together so that the transparent and nearly
black limits apply to the entire assembly. Treat the fast totals as
absorption in this sweep. The [reference](../examples/python/camera_validation.py)
solves line intersections with both empty bores and applies attenuation
over the remaining lengths. At the specified acceptance all accepted
rays stay within the transverse block bounds in both slabs. Changing
the geometry or aperture requires revisiting this assumption.

For a uniform toroidal source emitting a million fast neutrons per second,
four independently scrambled sets of 2²² points gave the following
[direct responses](tokamak_camera_opacity.png). Widths are for a point
emitter at x = 3 cm, y = 0, scanned vertically beyond the plasma to bracket
both crossings. Cross-talk is the native upper detector rate for a lower
half source divided by its rate for equal emission in the upper half.

| Scale | Native counts/s | Reference counts/s | FWHM (cm) | Cross-talk |
| --- | ---: | ---: | ---: | ---: |
| 0 | 35.6940 | 35.6995 | 1.985 | 56.29% |
| 1 | 23.0441 | 23.0437 | 1.389 | 43.12% |
| 10 | 12.6527 | 12.6515 | 1.017 | 24.89% |
| 1000 | 11.3652 | 11.4183 | 0.966 | 22.66% |

Perfect visibility through both bores gives 11.4074 counts/s. The finite
1000× reference is slightly higher because grazing paths can penetrate.
At baseline, 50.50% of direct counts traversed metal in either layer,
including 29.74% that traversed the collimator metal. The earlier estimate
of about half included the upstream panel.

### Discretization and scattering

For [map convergence](tokamak_camera_validation.png), compare the
[tabulated results](tokamak_camera_validation.txt) using the
volume-weighted relative L2 error with the reference at matching resolution.
With 2 × 4 disk nodes and 48 × 64 angular directions per node the baseline
uniform-source rate differed by only 0.002% on all three grids. Spatial
errors increased from 0.78% to 2.42% to 5.15% at 10, 20 and 40 bins per
axis. Increasing angular sampling to 128 × 256 on the 40 × 40 grid reduced
the difference to 0.97%. The reference standard error in this norm was
0.49%. This comparison cannot certify sub-percent spatial accuracy.

Restore the original transfer matrices for the separate scattering test.
The scattered neutron rate was 0.519–0.524 counts/s across 32768, 131072
and 524288 rays per set with 16, 8 and 4 sets respectively. Direct response
was about 44 times the scattered rate. These runs test statistical
repeatability with a fixed metal mesh. Independent validation of multiple
scattering and realistic multigroup materials remains open.

## D037b Integrate the toroidal response over poloidal area

2026-12-13 · Axisymmetric plasma sources

Retain the per-particle Green matrix for sources specified by total
emission in each toroidal bin. For a volumetric emissivity constant in
each bin, also expose the area-averaged poloidal kernel in counts cm per
emitted particle. At a point, integrating the Green function over toroidal
angle multiplies its mean by 2π. The factor R in the volume element
changes the spatial weighting.

For a finite bin, use the actual toroidal volume divided by the clipped
poloidal area. This equals 2π times the area-weighted radius, including
bins cut by the plasma boundary. Set inactive bins to zero. The
[example helper](../examples/python/camera_study.py) computes both
measures analytically for this circular torus. No new transport solve
is needed. The conversion cannot recover a toroidally localized source.

In the [neutron comparison](tokamak_neutron_kernel.png), the upper
detector's largest per-particle response occurs between R = 2.0 and
2.2 cm. Its largest poloidal kernel occurs between R = 3.8 and 4.0 cm.
Both bins lie between Z = 0.4 and 0.6 cm. In the
[gamma comparison](tokamak_gamma_kernel.png) both maxima occur on the
outboard side. The two columns have different units and color scales.

For the Gaussian source in notebook 05, the area and volume folds agree
for all four channels. The same check passed for uniform emission density
in the 13 direct calculations of D037. The original matrix, cross-talk
and total rates are unchanged.

## D026c.1 follow-up — Preserve Random Ray replay on MinGW

2026-12-16 · Windows worker precision

The x86 MinGW build uses x87 arithmetic for extended-precision mesh
intersections. A UCRT probe under Wine measured a 64-bit significand on
the calling thread and a 53-bit significand on a new worker. With four
threads, the original runtime first diverged at ray 4096. The segment
length differed by two units in the last place.

For threaded MinGW builds with 64-bit long double significands, copy
the calling thread's x87 precision bits for each worker callback and
restore the worker's previous precision on return. Leave the other
control bits alone. This applies to both pooled and independent workers.

Keep the serial-to-parallel replay comparison bitwise exact. The separate
full-diameter reference can round a grazing sphere exit differently from
a chord-limited trace. For that comparison alone, allow the final segment
a length error of max(32 ε R, 2 ε R / μ), capped at the existing coverage
threshold of 1e-10 R. Here ε is double precision machine epsilon, R is
the sphere radius and μ is chord length divided by 2R. Interior segments
retain their original tolerance. The production coverage check is unchanged.

## D038 Use evaluated materials in the two-view camera

2026-12-17 · Phase 6 · Follows D037b

Keep the geometry, source volumes, bores and two apertures of the
[synthetic camera](../examples/python/03_random_ray_camera.py). Keep its
original coefficients and regression results available for comparisons.
The [material camera](../examples/python/07_material_camera.py) changes
the two material blocks, group grids and energy responses together.

Use a simplified steel panel at 7.9 g/cm³ with Fe-56, Cr-52 and Ni-58 in
mass fractions 0.70, 0.18 and 0.12. Use W-184 at 19.25 g/cm³ in the
collimator. A single isotope represents each element for neutron reactions.
The photoatomic tables use the same elemental number densities. These are
benchmark assumptions. Actual component compositions, isotope abundances
and detector efficiencies are required for an installation model.

Represent an isotropic 14.1 MeV D–T source by placing 10⁶ neutrons/s in
the highest neutron group, uniformly in the torus volume. The two plasma
halves have volume 3π² cm³ each. Use the same generated macroscopic
coefficients in both solve directions. Count every accepted crossing of
the selected species with unit efficiency across retained groups.

| Species | Descending energy edges in MeV |
| --- | --- |
| Neutron | 14.2, 14, 10, 5, 1, 0.1 |
| Photon | 20, 10, 5, 2, 1, 0.5, 0.1 |

Use flat weighting within each group. This first calculation uses P1.
It resolves a first angular moment but cannot establish convergence for
forward-peaked fast neutron scattering. The 100 keV lower cutoff removes
slower neutrons and therefore omits their later capture photons. The
photon cutoff also removes low-energy secondaries. A zero direct photon
rate is expected for a neutron-only source.

For each independent chord set, compare the forward rate to the integral
of direct and collided Green coefficients times source density and
physical volume. Store the coefficient samples separately. The reported
standard error measures variation across chord sets at fixed material
data, mesh and aperture quadrature. It excludes data processing,
discretization and model uncertainty.

### Data and direct-response checks

The [generated P1 blocks](tokamak_camera_materials.json) use ENDF/B-VIII.0
Lib80x and EPRDATA14. The [generator](../tests/nucdata/camera_material.c)
uses one subdivision per incident panel and one draw per quadrature node
for sampled laws. Seeds 4101, 4102 and 4103 control neutron, prompt photon
and photoatomic processing respectively. These parameters give a
reproducible starting point for D039. See the [build instructions](../tests/nucdata/README.md#camera-materials)
and [transport example](../bindings/python/README.md#camera-with-evaluated-group-data).

Independently integrate each linear interval of the neutron ACE total
by trapezoids. For the elemental photon tables integrate each nonzero
log-log interval as a power law and sum the four interaction types.
Weight by atom density, using the proxy AWR times 1.00866491595 g/mol
for the molar mass. The largest relative discrepancy across 22 totals
was below 3 × 10⁻¹⁴. The [package check](../tests/nucdata/check_camera_material.py)
retains the first-group values and checks the production budgets and
moment bounds for all groups.

| Material | Neutron total 14–14.2 MeV (cm⁻¹) | Photon total 10–20 MeV (cm⁻¹) |
| --- | ---: | ---: |
| Panel | 0.21976410 | 0.24418538 |
| Collimator | 0.33944720 | 1.03077722 |

Repeat the [D037 bore integral](../examples/python/camera_validation.py)
using the neutron totals above in the attenuation exponent. Use four
scrambled Sobol sets of 2²¹ points, seeds 3700–3703. The upper direct
rate is 31.00795 ± 0.00094 counts/s. With 2 × 4 disk nodes, changing
the angular quadrature from 8 × 12 to 48 × 64 moves the native rate
from 30.59494 to 31.00523 counts/s. The latter is 0.0088% below the
reference. This isolates geometry and attenuation. It does not validate
the secondary spectrum or multiple scattering.

### Angular truncation

For neutron scattering within the 14–14.2 MeV group, the P1 to P0
coefficient ratio is 0.955 in the panel and 0.947 in the collimator.
The linear angular approximation proportional to
`P0 + 3 μ P1` becomes negative over part of the backward hemisphere.
Keep the evaluated moments unchanged. Treat these detector rates as a
numerical benchmark and check angular convergence in D039 before using
them for a physical prediction.

### Four-channel benchmark

Use the default 48 × 64 angular grid and seeds 9401–9416. The
[per-seed forward rates](tokamak_camera_material_rates.csv) combine two
batches of 4 and 12 independent sets. Reproduce the full series with

```sh
python3 examples/python/07_material_camera.py plan/tokamak_camera_materials.json build/d038 --ray-count 32768 --sets 16
```

| View and species | Direct (counts/s) | Collided (counts/s) | Total ± sampling SE (counts/s) |
| --- | ---: | ---: | ---: |
| Upper neutron | 31.0052 | 1.4262 | 32.4315 ± 0.0178 |
| Lower neutron | 31.0052 | 1.4048 | 32.4100 ± 0.0207 |
| Upper gamma | 0 | 0.8461 | 0.8461 ± 0.0099 |
| Lower gamma | 0 | 0.8342 | 0.8342 ± 0.0112 |

All 64 forward rates agreed with their adjoint folds to within
9 × 10⁻¹² counts/s. The two views share rays, so compare paired differences.
The upper minus lower gamma rate was 0.0702 ± 0.0143 counts/s for the
first four sets and 0.0119 ± 0.0122 counts/s over all sixteen. The neutron
difference was 0.0214 ± 0.0243 counts/s over all sixteen. Both are within
one sampling standard error of symmetry. On seeds 9405–9416, refining from
16 × 32 to 48 × 64 directions changed the mean neutron rates by about
0.0332 counts/s and gamma rates by about 0.0007 counts/s.

## D039a Measure sampling uncertainty in the source-group transfer

2026-12-17 · Phase 6 · Follows D038

Vary neutron production from the 14–14.2 MeV incident group, which
contains the 14.1 MeV D–T source. Keep all five outgoing groups, the
flat energy weighting, P1 order, quadrature and material densities of
[D038](#d038-use-evaluated-materials-in-the-two-view-camera). One draw
means one sampled event per active sampled law at each incident quadrature
node. Deterministic elastic and discrete level projections are unchanged.

Use [the row generator](../tests/nucdata/camera_rows.c) with Lib80x.
Restrict the existing production routine to the first incident group of
one nuclide. The output retains the original grid and all outgoing groups.
The full collapse advances a random event counter across incident groups
and nuclides. Its first row therefore replays exactly for Fe-56, the first
panel constituent, and W-184, the only collimator constituent. This
shortcut does not in general reproduce the stream for a later constituent.

For each affected material, subtract the corresponding isotope's one-draw
seed 4101 row from the D038 neutron transfer block and add the new isotope
row in cm⁻¹. Apply this to both P0 and P1. The Cr-52 and Ni-58 terms remain
fixed. Also hold all lower incident rows, totals, excess yields, prompt
photon production and photoatomic data fixed. The resulting uncertainty
covers only the two resampled neutron rows.

Pair Fe-56 seeds 4102–4109 with W-184 seeds 5102–5109 by index. For
each pair use 1, 4, 16, 64, 256 and 1024 draws. Estimates at different
draw counts reuse the beginning of each random stream and are correlated.
Use the eight independent pairs for statistics at each draw count. Keep
the original seed 4101 result separate from these statistics.

Use common transport seeds across all material samples. Compare collided
neutron rates separately because the unchanged direct signal dominates the
neutron total. The gamma rate is entirely secondary. Average over rays
within each material sample before measuring the spread across material
seeds. The sample standard deviation estimates the variability of one
generated library at fixed transport sampling. Divide by √8 only when
reporting the standard error of the eight-library mean. Estimates across
transport seeds reuse material samples and must not be pooled as independent
observations with the material replicates.

### Transfer results

The [input rows](tokamak_camera_rows.csv) contain the two baseline
rows and 96 sampled rows, each with five outgoing groups. For each
degree, divide the Euclidean norm of the five sample standard deviations
by the mean retained P0 row sum. This describes the spread of a generated
row relative to overall production, even for signed P1 moments near zero.

| Draws per node | Fe-56 P0 | Fe-56 P1 | W-184 P0 | W-184 P1 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8.25% | 6.91% | 18.31% | 9.64% |
| 4 | 4.37% | 4.67% | 5.84% | 4.52% |
| 16 | 3.48% | 2.12% | 4.09% | 2.81% |
| 64 | 1.31% | 0.94% | 2.03% | 1.85% |
| 256 | 0.77% | 0.58% | 1.04% | 0.64% |
| 1024 | 0.28% | 0.27% | 0.48% | 0.42% |

The W-184 P0 transfer into 0.1–1 MeV changes from 0.07092 cm⁻¹ in
D038 to 0.12426 cm⁻¹ at 1024 draws, with sample SD 0.00161 cm⁻¹.
The retained row sums are 0.47112 and 0.46801 cm⁻¹. A row sum check
alone would miss the redistribution. For the same outgoing bin the
1024-draw P1 mean is 0.00048 cm⁻¹ with SD 0.00175 cm⁻¹. Its sign
remains uncertain even in the eight-seed mean.

As a separate sampling check, the pre-D039a production routine evaluated
the same two rows with 4096 draws using seeds 6201–6204 for Fe-56 and
7201–7204 for W-184. The corresponding W-184 P0 mean was 0.12431 cm⁻¹.
All 20 coefficients at 1024 draws agreed with those four-seed estimates
within two combined standard errors, allowing for floating-point roundoff.
Both calculations use the same emission laws and ACE data. Independent
validation of the processing physics remains open.

### Detector response study

The [reproduction command](../bindings/python/README.md) runs 196 forward
solves with 8192 chords per set and seeds 9401–9404. The table compares
the D038 fixture with the mean over eight material pairs at 1024 draws.
All rates are collided counts/s. Direct neutron rates remain 31.00523
counts/s in each view and direct gamma rates remain zero.

| Channel | D038 | 1024 draws | Change | Material SD / mean | Transport SD / mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| Upper neutron | 1.56856 | 1.82375 | +16.27% | 0.218% | 17.06% |
| Lower neutron | 1.35672 | 1.57061 | +15.77% | 0.189% | 13.61% |
| Upper gamma | 0.91537 | 0.88943 | −2.83% | 0.022% | 15.14% |
| Lower gamma | 0.81391 | 0.78689 | −3.32% | 0.022% | 11.67% |

Material SD measures variation across generated packages after averaging
the four shared ray sets. Transport SD measures variation across those
four sets after averaging the eight packages. Both describe sample spread.
The paired shifts have the same sign on every set. Including direct counts
reduces the neutron changes to +0.78% and +0.66% for upper and lower views.

![Sampling convergence](tokamak_camera_sampling.png)

See [coefficient statistics](tokamak_camera_coefficients.csv),
[rate statistics](tokamak_camera_sampling_rates.csv) and
[per-seed rates](tokamak_camera_sampling_raw.csv).

Use 1024 draws as a provisional comparison point for these two rows.
Keep the D038 fixture and production defaults unchanged. Prioritize more
independent ray sets for absolute camera rates. Other incident groups,
other constituents, higher angular moments and the choice of weighting
spectrum still need separate checks.

## D039b Vary the incident spectrum around 14.1 MeV

2026-12-17 · Phase 6 · Follows D039a

Separate the energy range used to average an incident row from the
boundaries used to score outgoing neutrons. The private window routine
integrates each coefficient times the spectrum over the chosen interval
and divides by the integrated spectrum there. A constant weight cancels.
Changing the shape within the interval can redistribute outgoing neutrons.

Use [the window sweep](../tests/nucdata/README.md#d039b-incident-windows)
with the eight D039a seed pairs and 1024 draws. Center each interval on
14.1 MeV. Compare flat weighting with a Gaussian of standard deviation
30 keV truncated to each interval. This illustrative width is a sensitivity
parameter. The actual plasma spectrum and the flux in the metal can differ.
Leave the five outgoing bins and the P1 transport model unchanged.

### Same-group transfer

Each entry gives the mean coefficient in cm⁻¹ for scattering into
14–14.2 MeV, computed from the [480 records](tokamak_camera_windows.csv).

| Width (keV) | Weight | Fe-56 P0 | Fe-56 P1 | W-184 P0 | W-184 P1 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 200 | Flat | 0.052441 | 0.050061 | 0.172079 | 0.162914 |
| 200 | Gaussian | 0.057747 | 0.055069 | 0.177152 | 0.167414 |
| 100 | Flat | 0.057994 | 0.055307 | 0.177586 | 0.167701 |
| 100 | Gaussian | 0.058284 | 0.055565 | 0.177310 | 0.167500 |
| 50 | Flat | 0.058664 | 0.055902 | 0.176912 | 0.167237 |
| 50 | Gaussian | 0.058680 | 0.055916 | 0.176857 | 0.167196 |

At 200 keV the Gaussian raises same-group P0 by 10.12% for Fe-56 and
2.95% for W-184. The retained P0 sums change by less than 0.03%.
At 50 keV the two weights agree within 0.04% on same-group P0. Small
differences at that scale need quadrature checks. An eight-subdivision
spot check with four draws per node changed same-group P0 by up to 0.055%.

The 200 keV flat case reproduces all 80 D039a outgoing records at 1024
draws. Independent trapezoidal integration of the piecewise linear ACE
totals on 200001 points per interval agrees within 10⁻¹⁴ relative.
Neither isotope has an interior total cross-section knot in the original
interval. The symmetric weights give the same total at every width.

### Camera sensitivity

For each case, average each isotope's eight transfer rows before transport.
Use the D039a [row replacement](../examples/python/camera_convergence.py)
with those means and the seed 4101 reference. Preserve all other terms,
including excess and prompt production. Run four forward solves per case
with 8192 chords and seeds 9401–9404. Subtract the direct rates from D039a.
The [per-seed results](tokamak_camera_window_rates.csv) are in counts/s.

| Width (keV) | Weight | Upper neutron | Upper gamma | Lower neutron | Lower gamma |
| ---: | --- | ---: | ---: | ---: | ---: |
| 200 | Flat | 1.823751 | 0.889429 | 1.570607 | 0.786890 |
| 200 | Gaussian | 1.822383 | 0.889842 | 1.569651 | 0.787277 |
| 100 | Flat | 1.823734 | 0.889724 | 1.570586 | 0.787153 |
| 100 | Gaussian | 1.823170 | 0.889727 | 1.570198 | 0.787160 |
| 50 | Flat | 1.823738 | 0.889680 | 1.570591 | 0.787113 |
| 50 | Gaussian | 1.823586 | 0.889680 | 1.570487 | 0.787114 |

The largest mean shift relative to 200 keV flat weighting is 0.0751%
or less. These detectors count all groups of each species equally.
The shifts include sampling noise and only probe two transfer rows.
They give no bound on energy-resolved responses or full-grid errors.
Keep the defaults unchanged. Next refine both incident and outgoing
groups together and score the neutron spectrum at the detector.

## D039c Refine coupled energy grids and preserve detector bins

2026-12-17 · Phase 6 · Follows D039b

Separate transport resolution from the detector response. Regenerate
both materials from Lib80x and EPRDATA14 on each grid, including all
neutron, prompt photon and photoatomic transfer blocks. Keep the D038
geometry, P1 order, flat collapse weights, cutoffs and number densities.
Inject 10⁶ isotropic monoenergetic neutrons/s at 14.1 MeV in the uniform
torus. Assign the source by energy on each grid.

| Grid | Neutron groups | Photon groups | Source index from zero | Source interval (MeV) |
| --- | ---: | ---: | ---: | --- |
| Coarse | 5 | 6 | 0 | 14–14.2 |
| Intermediate | 12 | 8 | 1 | 14.05–14.15 |
| Fine | 24 | 16 | 3 | 14.075–14.125 |

The [generator](../tests/nucdata/camera_material.c) accepts an optional
draw count for neutron production in the source group. Use 1024 draws
per sampled law per energy node there for every isotope. Use four draws
elsewhere, including the photon processing. Seeds follow D038. Changing
the draw count for a given group preserves the other rows on that grid.
Changing grids changes the quadrature panels and random streams. These
runs include residual material sampling error.

The [spectral camera](../bindings/python/README.md#d039c-spectral-camera)
scores unit efficiency in each of the five D038 neutron bins and six D038
photon bins per view. Every transport group contributes to exactly one
bin in each view. Rates integrate over each bin in counts/s. Green rows
retain the native source energy axis and the two active plasma regions.
Use an iteration tolerance of 10⁻¹³ for weak channels. Keep the existing
per-bin forward and adjoint agreement test on every chord set.

Retain the JSON material package and the existing binary Green matrix
format with JSON metadata. This work adds no library dependency. HDF5
remains undecided.

### Evaluated camera results

The [coarse](d039c/coarse.json), [intermediate](d039c/intermediate.json)
and [fine](d039c/fine.json) material packages allow replay without ACE
files. For all three cases run the following from the repository root
with the Python bindings and NumPy installed.

```sh
for grid in coarse intermediate fine
do
    ALEA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 examples/python/07_material_camera.py \
        "plan/d039c/$grid.json" "build/d039c/$grid" --spectral \
        --sets 2 --seed 9401 --ray-count 4096 --cosine-bins 16 --direction-azimuths 32
done
```

The [per-seed results](d039c/spectra.csv) retain both scattered Green
coefficients for the 14.1 MeV source in counts per emitted neutron.
Multiply each by 500000 neutrons/s and sum over the two plasma halves
to reproduce the collided rate. Add the direct column to compare with
the forward calculation. Each row represents one energy bin and view.

![Energy-resolved camera comparison](d039c/spectra.png)

Mean collided rates in counts/s follow. The direct neutron rates per
view were 30.97292, 30.97299 and 30.97302 counts/s. Only the 14–14.2 MeV
neutron bin has direct counts. Use these numbers for comparisons within
this run. The aperture quadrature differs from D039b.

| Grid | Upper neutron | Lower neutron | Upper gamma | Lower gamma |
| --- | ---: | ---: | ---: | ---: |
| Coarse | 1.82704 | 1.51084 | 0.91247 | 0.75469 |
| Intermediate | 1.82754 | 1.51154 | 0.89495 | 0.73899 |
| Fine | 1.83697 | 1.51916 | 0.92793 | 0.76350 |

The upper 10–14 MeV neutron rate falls from 0.17226 through 0.11056
to 0.10642 counts/s. The lower view falls 36.4% on the first refinement
and 4.2% on the second. Much of the change is offset by the top bin.
The upper 0.1–0.5 MeV gamma rate rises from 0.07329 to 0.11509 counts/s
on the second refinement alone. The corresponding scattered Green
coefficients increase 57.6% and 56.4% for the lower and upper source
halves. This step first splits the lowest photon interval at 0.3 MeV.

### Checks and limits

* Recombining each material's refined totals by interval width reproduced
  all D038 neutron and photon totals within 1.6 × 10⁻¹⁴ relative.
* All 132 spectral forward rates agreed with their adjoint folds within
  1.4 × 10⁻¹³ counts/s. Sums over measured bins reproduced separate
  broadband forward solves within 2.6 × 10⁻¹³ counts/s.
* A preliminary D038 one-draw run at 8 × 12 directions gave a negative
  upper 5–10 MeV neutron estimate on seed 9401. All 132 collided bin
  rates above were positive. Both material sampling and quadrature
  changed. The cause of the earlier estimate remains unresolved.

| Grid | Material generation (s) | Spectral solve (s) | Peak solve process RSS (MiB) |
| --- | ---: | ---: | ---: |
| Coarse | 372 | 25.7 | 39.0 |
| Intermediate | 402 | 44.4 | 39.3 |
| Fine | 450 | 77.8 | 40.7 |

Wall times include contention from concurrent runs on this machine.
The two shared ray sets and one generated package per grid support a
sensitivity check only. Energy convergence remains open. Next isolate
the lowest photon split with fixed neutron data, repeat with independent
material seeds and increase the number of paired ray sets. Keep the
existing production defaults.

## D039c.1 Isolate the 0.3 MeV photon boundary

2026-12-17 · Phase 6 · Follows D039c

Compare the fine 24-neutron, 16-photon package to a 24-neutron,
15-photon package obtained by removing only the 0.3 MeV edge. Keep
the unit detector response over 0.1–0.5 MeV. The incoming photon
coefficients are averages with flat energy weights, so combine the
two equal-width intervals with weights ½ and ½. Sum outgoing columns
because they already integrate over energy. Apply both operations to
each photon transfer moment and only the outgoing sum to the prompt
matrix. Keep all neutron coefficients and total prompt yields fixed.

Use [the paired comparison](../examples/python/camera_photon_split.py)
on the [fine grid](d039c/fine.json) and two additional packages with
prompt and photoatomic seeds [4202 and 4203](d039c/photon_split/fine-42.json)
and [4302 and 4303](d039c/photon_split/fine-43.json). The original seeds
were 4102 and 4103. Reprocessing the photon blocks changed photoatomic
excess and transfer coefficients. The prompt matrices and yields were
identical for these inputs. Use seeds 9401–9404 for transport, with
4096 chords per set and the same 16 × 32 directions as D039c.

### Material controls

Independently keep both photon labels in the solver and mix the labels
only in a selected material. Use the same incoming averages for both
labels and divide each merged outgoing column equally between them.
Summing the two detected rates with both materials treated this way
reproduced the 15-group solve within 7 × 10⁻¹⁶ counts/s on the original
fine package. With one material treated this way, the equal outgoing
split is an artificial diagnostic control at the interface.

![Low-energy split by material](d039c/photon_split/split.png)

The [control results](d039c/photon_split/controls.csv) name the material
where the bins were merged. The plot labels where they remain separate.
The upper rate changes from 0.06824 to 0.10961 counts/s when only the
collimator retains the split. Resolving both materials gives 0.10581.
The tungsten total is 22.94 cm⁻¹ at 0.1–0.3 MeV and 3.92 cm⁻¹ at
0.3–0.5 MeV. The steel surrogate values are 1.34 and 0.75 cm⁻¹.
A single averaged coefficient masks this strong variation in tungsten.

### Paired results

The [per-seed rates](d039c/photon_split/paired.csv) give the following
means in counts/s. Each difference is split minus merged. Its standard
error uses the four paired differences at fixed material data. The same
transport seeds recur across packages, so the twelve pairs per view
cannot be treated as independent.

| Photoatomic seed | View | Merged | Split | Difference ± SE | Increase |
| ---: | --- | ---: | ---: | ---: | ---: |
| 4103 | Upper | 0.06824 | 0.10581 | 0.03757 ± 0.00501 | 55.1% |
| 4103 | Lower | 0.06647 | 0.10098 | 0.03451 ± 0.00212 | 51.9% |
| 4203 | Upper | 0.06779 | 0.10471 | 0.03692 ± 0.00495 | 54.5% |
| 4203 | Lower | 0.06602 | 0.09991 | 0.03389 ± 0.00208 | 51.3% |
| 4303 | Upper | 0.06825 | 0.10530 | 0.03704 ± 0.00495 | 54.3% |
| 4303 | Lower | 0.06647 | 0.10048 | 0.03401 ± 0.00210 | 51.2% |

On the original two D039c ray sets, the split accounts for 99.8% of the
intermediate-to-fine change in both views. This fraction divides the
fine-minus-merged rate by the fine-minus-intermediate rate for the same
two sets. All 48 forward rates agreed with their adjoint folds within
1.3 × 10⁻¹⁴ counts/s. Direct photon counts were zero.

Keep 0.3 MeV as a boundary in future camera studies. Further subdivide
0.1–0.5 MeV at fixed neutron resolution to test convergence. The present
comparison measures sensitivity to averaging within this interval. It
does not establish the accuracy of the fine spectrum or include photons
below 0.1 MeV.

## D039c.2 Refine the photon grid below 0.5 MeV

2026-12-17 · Phase 6 · Follows D039c.1

Keep the 24 D039c neutron groups, both neutron material blocks, 14 higher
photon groups and P1 angular order fixed. The [master](d039c/photon_grid/master.json)
uses the [low16 grid](../tests/nucdata/README.md#camera-materials) with 16
photon groups at 25 keV spacing from 0.1 to 0.5 MeV. Use the same seeds
as D039c, four draws per sampled law at each quadrature node and 1024
for neutron production in the source group.

Derive the four coarser grids from this same package so that all five
calculations share the sampled data. Sum outgoing columns, then average
incident rows by interval width, for every retained moment. This matches
the flat collapse weights. Apply the same incident averages to photon
totals and excess and the outgoing sums to prompt production transfers.
The resulting two-group case differs from the original D039c fine run
because its photoatomic samples come from the new master.

The adaptive grid starts with the 0.3 MeV split. Repeatedly halve the
interval with the largest ratio of maximum to minimum tungsten total
among its constituent master groups. Keep the higher energy interval
on ties. The resulting edges are 0.5, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15,
0.125 and 0.1 MeV. A separate power-law integration of the EPRDATA14
cross sections reproduced the 32 low-energy attenuation coefficients
for the two materials within 5 × 10⁻¹⁵ relative.

### Paired camera results

Run the [Python comparison](../examples/python/camera_photon_grid.py)
from the repository root with PyAlea and NumPy installed.

```sh
python3 examples/python/camera_photon_grid.py plan/d039c/photon_grid/master.json build/d039c-grid
```

All grids use the same four seeds 9401–9404, 4096 chords per seed and
16 × 32 aperture directions. Each view records the 0.1–0.3 and 0.3–0.5 MeV
photon rates separately. Sum these two channels within each seed before
computing the [paired differences and standard errors](d039c/photon_grid/paired.json).
Each [per-seed record](d039c/photon_grid/rates.csv) includes scattered
Green coefficients in counts per emitted source neutron for each half
of the torus. Multiply their sum by 500000 neutrons/s to recover the
forward rate. Direct photon counts are zero.

![Photon grid sensitivity](d039c/photon_grid/convergence.png)

The means below integrate 0.1–0.5 MeV in counts/s. Times and peak
resident memory describe separate concurrent Python processes with one
transport thread each. The timing includes four combined solves per grid.

| Low groups | All photon groups | Upper | Lower | Solve (s) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 16 | 0.104940 | 0.100185 | 68.7 | 42.4 |
| 4 | 18 | 0.116928 | 0.111650 | 70.4 | 42.4 |
| 8 | 22 | 0.119270 | 0.113862 | 74.9 | 42.2 |
| 8 adaptive | 22 | 0.119282 | 0.113882 | 74.2 | 41.6 |
| 16 | 30 | 0.119569 | 0.114145 | 81.2 | 39.7 |

All 80 forward rates agree with their adjoint folds within 8 × 10⁻¹⁵
counts/s. At eight uniform groups the largest relative change from 16
in the mean Green coefficients is 0.82%, compared with 1.08% for the
adaptive grid. The adaptive grid's small advantage on the combined
rate arises from cancellation between the two bands.

### Additional checks and choice of grid

The [forward-only checks](d039c/photon_grid/crosscheck.csv) independently
score both sub-bands and their union. They include two sensitivity checks.

* Regenerate only photoatomic coefficients with [128 draws](d039c/photon_grid/high.json)
  and compare coarsenings of that package. The eight uniform groups differ
  from sixteen by at most 0.68% in the lower band and 0.04% in the upper
  band. The corresponding adaptive differences reach 0.96% and 0.13%.
* For a separate verification, process 32 equal intervals of 12.5 keV
  below 0.5 MeV using the same four draws and seeds. Keep all other
  boundaries fixed. Derive 16 groups from this 32-group package before
  comparing with its full resolution. The change is at most 0.055% in
  the combined rates and 0.15% in either measured band. The 32-group
  package was an independent forward check outside the main CLI.

Use **eight uniform 50 keV intervals** for exploratory calculations on
this camera and retain **sixteen 25 keV intervals** for reference studies.
The adaptive criterion prioritizes variation in the tungsten total.
It does not account for the photon spectrum or the detector response.
Keep production defaults unchanged. These differences measure energy
resolution for this P1 model and detector. They exclude angular truncation,
the 100 keV cutoff and uncertainty in the physical material model.

## D039d Compare angular orders on the fixed camera grid

2026-12-17 · Phase 6 · Follows D039c.2

Hold the 24 neutron and 30 photon reference groups fixed. Use the same
two-view camera, 14.1 MeV isotropic source at 10⁶ neutrons/s, materials,
flat collapse weights, cutoffs and seeds as D039c.2. Generate P7 once.
For order L retain planes 0 through L of every neutron, photon and
prompt transfer block. The number of real spherical harmonic components
per energy group is (L + 1)². All higher moments in transport use the
same sampled collisions as the lower moments.

Score neutrons in 14–14.2, 10–14 and 0.1–10 MeV and photons in 0.1–20
MeV in each view. Compare the collided terms separately because the
direct neutron component dominates the first channel. Preserve signs.
Use four shared sets of 4096 chords with seeds 9401–9404, aperture
quadrature of 16 × 32 directions, source iteration tolerance 10⁻¹³ and
a cap of 200 iterations. Use paired differences to P7 to measure order
sensitivity. P7 is a comparison point, with no assumption of convergence.

### A forward scattering check using W-184

For incident neutrons in 14.075–14.125 MeV, sum the tungsten transfer
moments over outgoing groups above 14 MeV. Normalize by their P0 sum
of 0.176912 cm⁻¹. For moments Mₗ the reconstructed density per unit
laboratory cosine μ at order L is

\[
f_L(\mu) = \sum_{\ell=0}^L \frac{2\ell+1}{2}
    \frac{M_\ell}{M_0} P_\ell(\mu).
\]

Integrate over μ > 0.9 and also integrate the negative part in magnitude
over the entire cosine range. These integrals measure signed reconstruction
and oscillations. A density with negative lobes cannot be sampled as a
probability law. The [single-row check](d039d/tungsten.csv) extends through
P32 for this row only. The camera solves stop at P7.

![Angular reconstruction and forward integral](d039d/angular.png)

| Order | Forward integral | Integrated negative part |
| --- | ---: | ---: |
| P1 | 0.1847 | 0.2971 |
| P3 | 0.5567 | 0.5310 |
| P5 | 0.8499 | 0.5374 |
| P7 | 0.9658 | 0.4683 |
| P15 | 0.8782 | 0.0040 |
| P31 | 0.8785 | 0.0002 |

As a separate check, integrate the Lib80x elastic angular CDFs directly
over the energy-dependent cosine cut, interpolating the adjacent
incident-energy distributions and multiplying by the elastic cross
section. Use 20001 incident energies in the source group. For target
mass ratio A, the outgoing energy cut imposes a minimum center-of-mass
cosine of 1 − (1 − 14/E)(A + 1)²/(2A). Also apply the laboratory cone
cut after the elastic velocity transformation. The retained elastic
coefficient is 0.176531 cm⁻¹, of which 0.155039 cm⁻¹ is in the cone.
Assigning the remaining nonelastic contribution entirely outside or
inside the cone gives an estimated range of 87.64–87.85% of P0.
This verifies a local angular feature independently of the Legendre
reconstruction. It does not validate the full camera response.

### Camera transport and numerical stability

The [P7 material package](d039d/p7.json) uses the D039c.2 sampling
settings. Its P1 truncation exactly reproduces the saved D039c.2 package,
including metadata. As a control, padding P1 transfer with zero moments
through P7 reproduced the P1 forward rates for seed 9401 at 4096 chords.
To regenerate the material with the [local data](../tests/nucdata/README.md#camera-materials)
and check it, run

```sh
make -C tests/nucdata camera_material
tests/nucdata/camera_material "$data_root" 7 4 low16 1024 > build/camera-p7.json
python3 tests/nucdata/check_camera_material.py build/camera-p7.json --grid low16 --source-samples 1024
```

All P1, P3 and P5 runs completed at 4096 chords. P7 failed the forward
solve for seeds 9401, 9402 and 9403. For seed 9401 the neutron stage
converged after 111 iterations. During photon iteration the flux scale
grew from 357 at iteration 11 to 275310 at iteration 200, with a final
relative residual of 0.0444. Increasing the cap alone is unlikely to
resolve this instability. Exclude the entire 4096-chord series from
the paired comparison to avoid selecting only the successful P7 seed.

Repeat every order with 8192 chords per set and a cap of 500 iterations
per stage, keeping the same tolerance, quadrature and seeds.

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_angular.py plan/d039d/p7.json build/d039d \
    --sets 4 --ray-count 8192 --seed 9401 --max-iterations 500
```

All 16 runs converged. The [128 channel scores](d039d/rates.csv)
include Green coefficients for the lower and upper source halves.
Multiplying each by 500000 neutrons/s and summing both halves and both
components recovers the forward rates within 2.3 × 10⁻¹³ counts/s.
No scattered rate or saved scattered coefficient was negative. A
separate forward-only run for P7 seed 9401 also reproduced the sum
of the three neutron bins with a single broadband response.

![Camera rates by angular order](d039d/rates.png)

Mean collided rates in counts/s follow. The direct term adds
30.9730 counts/s in the highest neutron bin of each view only.
The final column gives P5 minus P7 with one paired standard error,
computed from the four within-seed differences. The [paired data](d039d/pairs.json)
also include P1 and P3 relative to P7.

| View | Particle and MeV | P1 | P3 | P5 | P7 | P5 − P7 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Upper | n 14–14.2 | 1.0558 | 2.2455 | 2.3981 | 2.2977 | +0.1004 ± 0.0250 |
| Lower | n 14–14.2 | 0.8975 | 1.8359 | 1.8754 | 1.7688 | +0.1066 ± 0.0173 |
| Upper | n 10–14 | 0.1044 | 0.1078 | 0.1114 | 0.1128 | −0.00137 ± 0.00016 |
| Lower | n 10–14 | 0.0918 | 0.0927 | 0.0955 | 0.0965 | −0.00098 ± 0.00024 |
| Upper | n 0.1–10 | 0.6748 | 0.6755 | 0.6803 | 0.6829 | −0.00261 ± 0.00091 |
| Lower | n 0.1–10 | 0.5916 | 0.5896 | 0.5932 | 0.5948 | −0.00167 ± 0.00027 |
| Upper | γ 0.1–20 | 0.9214 | 0.9097 | 0.9157 | 0.9193 | −0.00351 ± 0.00075 |
| Lower | γ 0.1–20 | 0.8128 | 0.7994 | 0.8038 | 0.8051 | −0.00135 ± 0.00067 |

Mean elapsed seconds per single-thread set were 41, 56, 102 and 182
for P1 through P7 respectively, with peak process RSS of 43, 44, 48
and 52 MiB rounded to the nearest MiB. Up to seven runs shared the
machine. These timings describe this study only.

**Decision.** Keep P1 for low-cost checks. Avoid using it to estimate
the scattered D–T peak background. Raising P5 to P7 reduces that
component by 4.2% and 5.7% in the upper and lower views, respectively.
The change in the corresponding total rates is only about 0.3%.
The broad photon response shifts by less than 0.4% in each view.
Varying all transfer blocks together measures their combined effect.
The error bars cover only chord sampling at fixed material data.

Before choosing an angular order for quantitative predictions, check
P5 and P7 at higher chord counts and with more paired seeds. Track
failed solves as well as rate differences. The tungsten cone test and
the camera rates both leave angular convergence open.

## D039d.1 Separate chord sampling from angular order

2026-12-17 · Phase 6 · Follows D039d

Use the [same P7 master](d039d/p7.json), the same truncation to P5,
camera, source and aperture quadrature as D039d. For each of seeds
9401–9408 run both orders at 8192, 16384 and 32768 chords. Hold the
relative tolerance at 10⁻¹³ and the cap at 500 iterations per stage.
Count failures explicitly. Omit a paired estimate if any required
solve fails. The earlier 4096-chord pilot had a different cap and
fewer seeds and stays separate.

Use forward transport for this sweep. Fold the direct Green function
with the two source halves and subtract it from each channel total.
Keep signed scattered rates in counts/s. For each comparison subtract
rates within a seed first, then divide the sample standard deviation
of those differences by √8 to obtain the standard error. Comparisons
across chord counts share the random number stream. The focused sampler
changes the boundary between uniform and targeted draws with the chord
count, so the smaller set need not be a subset of the larger one.

Replay the sweep with the [stability example](../examples/python/camera_stability.py).

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_stability.py plan/d039d/p7.json build/d039d-stability \
    --rays 8192 16384 32768 --sets 8 --seed 9401
```

For the [saved rates](d039d/stability/rates.csv) the parallel verification
runs used explicit bin masks and an extra broadband neutron tally per
view. The direct term came from D039d, since neither the flight geometry
nor attenuation varies with scattering order or chord count. A separate
run of the example recomputed this term and reproduced the rates and
iteration counts at both 8192 and 16384 chords for seed 9401 at both
orders. The eight overlapping solves at 8192 chords reproduced the D039d
Green function results for all channels to relative tolerance 10⁻¹⁰
plus absolute tolerance 10⁻¹² counts/s.

The [paired comparisons](d039d/stability/summary.json) use the example's
aggregation function. The following table shows the scattered 14–14.2 MeV
neutron rate. Differences are P5 minus P7 with one paired standard error.
Iteration counts include both neutron and photon stages.

| Chords | P7 iterations | Upper P7 | Upper difference | Lower P7 | Lower difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8192 | 64–217 | 2.098 | 0.105 ± 0.030 | 1.851 | 0.079 ± 0.025 |
| 16384 | 50–68 | 1.961 | 0.108 ± 0.019 | 1.777 | 0.093 ± 0.012 |
| 32768 | 48–73 | 1.892 | 0.106 ± 0.017 | 1.857 | 0.072 ± 0.016 |

![Scattered D–T peak and paired differences](d039d/stability/stability.png)

All 48 solves converged. The three neutron channels summed to the
separate broadband neutron response in each view within 10⁻¹¹ relative
plus 10⁻¹² counts/s absolute tolerance. The slowest P7 seed at 8192
chords, 9408, took 217, 61 and 73 iterations as density increased.
The iteration count need not decrease at every refinement.

At 32768 chords, P7 reduces the mean scattered peak relative to P5 by
5.3% in the upper view and 3.7% in the lower view. The broad photon rate
changes by less than 0.1% in both views. For P7, subtracting the 32768
peak from the 16384 peak gives +0.070 ± 0.080 counts/s above and
−0.080 ± 0.065 below. The absolute P7 peak has a standard error of
0.073 and 0.098 counts/s respectively at 32768 chords. Eight seeds
therefore leave substantial uncertainty in absolute rates even though
pairing resolves an order effect.

**Decision.** Use 16384 chords as a starting point for further paired
P5/P7 studies of this camera and repeat at 32768 to check sensitivity.
Keep 8192 available for quick checks. Increasing chord density alone
does not remove the angular sensitivity. The neutron stage runs before photon
production, so the neutron peak already isolates neutron transfer.
For the photon response, next vary neutron, prompt and photon transfer
orders one at a time to separate their contributions. Retain the independent angular check before
selecting a reference order. These comparisons do not account for
material sampling uncertainty or validate the rates against a
continuous-energy calculation.

## D039d.2 Extend neutron scattering to P9 and P11

2026-12-17 · Phase 6 · Follows D039d.1

Check the scattered D–T peak at higher neutron orders before varying
the photon transfer blocks. Use the same 24 neutron groups, 14.1 MeV
source at 10⁶ neutrons/s, two views, six neutron channels, aperture
quadrature and material sampling settings as D039d.1. Pair seeds
9401–9408 at 16384 and 32768 chords. Hold the tolerance at 10⁻¹³ and
allow up to 500 iterations per stage. Preserve signed scattered rates
and omit paired estimates affected by a failed solve.

The coupled API requires a photon group. Use a single inert photon
group with zero photon source, production, transfer and response.
Neutrons cannot be produced by photons in this model. All 96 P7
neutron totals reproduced the earlier coupled runs exactly in the
local build. The iteration counts include the inert stage and should
only be compared within this sweep.

### Angular check in tungsten

The [D039d source-row check](d039d/tungsten.csv) gives the following
signed integrals for W-184, with outgoing neutron energies above
14 MeV. The elastic ACE data and the bounds on nonelastic production
give an estimated forward fraction of 87.64–87.85% for μ > 0.9.

| Order | Forward integral | Integrated magnitude of negative lobes |
| --- | ---: | ---: |
| P7 | 96.58% | 46.83% |
| P9 | 94.53% | 33.22% |
| P11 | 89.69% | 14.77% |

P11 moves closer to the cone estimate. Negative lobes remain substantial,
so the reconstructed density still cannot serve as a probability law.
A cone integral for one material and one incident group cannot establish
the accuracy of a camera rate.

### Data and replay

The [extension](d039d/neutron_p11.json) contains only neutron moment
planes 8–11 in cm⁻¹, in panel then collimator order, with the SHA-256
of the [P7 master](d039d/p7.json). The local generation ran the
neutron and photon production routines separately for each material.
Reassembling the full P11 package and truncating all three transfer
blocks reproduced the P7 master exactly, including metadata. The
tungsten moments summed above 14 MeV matched the independent single-row
calculation through P11 within relative tolerance 10⁻¹² and absolute
tolerance 10⁻¹⁵ cm⁻¹.

To regenerate the full package with the standard generator, use the
same Lib80x and EPRDATA14 files as D039d. Then follow the
[extension instructions](../bindings/python/README.md#d039d2-higher-neutron-orders).

```sh
make -C tests/nucdata camera_material
tests/nucdata/camera_material "$data_root" 11 4 low16 1024 > build/full_p11.json
python3 tests/nucdata/check_camera_material.py build/full_p11.json --grid low16 --source-samples 1024
```

Replay the transport comparison directly from the saved inputs with

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_neutron_order.py plan/d039d/p7.json \
    plan/d039d/neutron_p11.json build/d039d-neutron-order --rays 16384 32768 --sets 8 --seed 9401
```

### Detector response

All 48 forward solves converged. Each [saved neutron rate](d039d/neutron/rates.csv)
comes from a parallel verification run with explicit energy masks and
the direct term from D039d.1. In every view the three bins summed to
a separate broadband neutron tally within 10⁻¹¹ relative plus 10⁻¹²
counts/s absolute tolerance. The example independently folded the
direct term for seed 9401 at 16384 chords, reproducing all 18 rates
and the three iteration counts. The [comparison summary](d039d/neutron/summary.json)
uses the example's aggregation routine. All paired estimates and
standard errors were cross-checked from the eight seed differences.

![Scattered D–T peak for P7, P9 and P11](d039d/neutron/peak.png)

Mean scattered 14–14.2 MeV rates in counts/s follow. Differences include
one paired standard error. Each total rate also includes 30.9730 direct
counts/s.

| Chords | View | P7 | P9 | P11 | P7 − P9 | P9 − P11 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 16384 | Upper | 1.9615 | 1.9410 | 1.9373 | 0.0205 ± 0.0109 | 0.0036 ± 0.0048 |
| 16384 | Lower | 1.7767 | 1.7656 | 1.7596 | 0.0111 ± 0.0099 | 0.0060 ± 0.0042 |
| 32768 | Upper | 1.8919 | 1.8787 | 1.8763 | 0.0132 ± 0.0074 | 0.0024 ± 0.0034 |
| 32768 | Lower | 1.8570 | 1.8455 | 1.8376 | 0.0115 ± 0.0099 | 0.0079 ± 0.0032 |

At 32768 chords, seven seeds took 27 iterations at every order.
Seed 9408 took 42, 66 and 109 iterations for P7, P9 and P11. Its P11
residual decreased from 3.75 × 10⁻⁵ at neutron iteration 11 to
6.41 × 10⁻⁷ at iteration 31 in a separate trace. The production solve
reached 8.19 × 10⁻¹⁴. More chords do not guarantee faster convergence
for each seed.

**Decision.** Use P9 for exploratory neutron peak comparisons on this
camera, with P11 as a refinement check. Moving from P9 to P11 changed
the mean peak by 0.13% and 0.43% at 32768 chords. The lower-view shift
is about 2.5 paired standard errors. Absolute P11 rates still have
sampling standard errors of 3.9% and 5.4%. Neither a universal angular
order nor subpercent absolute accuracy follows from this comparison.
Keep photon orders separate. Next isolate neutron transfer, prompt
production and photon scattering effects on the gamma channels.

## D039d.3 Isolate angular effects in the gamma response

2026-12-17 · Phase 6 · Follows D039d.2

Use the [D039d P7 package](d039d/p7.json) and retain the same 64
harmonic components per energy group in every solve. This isolates the
effect of restoring angular information on the same numerical basis.
The fully coupled P7 run also provides a direct check against D039d.1.
This study does not select a gamma order for P9 neutron transport.

Hold all attenuation, production budgets, excess and P0 matrices fixed.
Start with higher moments zero in all three transfer blocks. Restore
planes 1–7 for neutron transfer alone, prompt production alone or photon
transfer alone. Finally restore all three together. The labels below
refer to the angular moments restored. Every case includes neutron
transport, prompt photon production and photon transport.

For each seed and channel let B denote the isotropic response, N, Q
and G the three separate runs, and F the full response. Report changes
in counts/s relative to B. The interaction is

\[
I = (F-B) - [(N-B) + (Q-B) + (G-B)].
\]

This measures how much the combined change differs from the sum of
the three separate changes. It includes all mixed effects. Form each
difference before averaging over the eight seeds. Standard errors
measure chord sampling at fixed material data. These are angular
sensitivities, not fractions of the photon population.

### Prompt photon check

In the local Lib80x files the ACE photon angular locators (LANDP) were
zero for all 963 channels. Reading the spectrum locators independently
gave the following energy laws.

| Proxy | Law 2 | Law 4 |
| --- | ---: | ---: |
| Fe-56 | 526 | 6 |
| Cr-52 | 57 | 8 |
| Ni-58 | 309 | 12 |
| W-184 | 35 | 10 |

The largest absolute prompt moment above P0 is 2.08 × 10⁻¹⁸ cm⁻¹.
As a separate control for seed 9401, zero both the prompt production
vector and transfer matrix with all remaining blocks at P7. All eight
gamma rates become zero. The two broadband neutron rates remain
34.0292 and 33.2251 counts/s. Isotropic emission still supplies the gamma
signal. A library with anisotropic emission could give a different result.

For a positive control on the same seed, start with both scattering
blocks isotropic. Replace the prompt first moment by ±0.25 times P0
in each group pair, setting degrees two through seven to zero. This
gives nonnegative angular densities (1 ± 0.75μ)/2 in laboratory cosine.
The forward bias increases broadband counts/s by 0.36550 and 0.26396
in the upper and lower views. Reversing the bias reverses the change.
The midpoint reproduces the isotropic result in every band within
5.6 × 10⁻¹⁵ counts/s, as expected from the linear dependence on prompt
production at fixed neutron and photon transport. These two artificial
laws only test the implementation.

### Camera study

Use 16384 chords per seed, seeds 9401–9408, aperture quadrature
16 × 32, tolerance 10⁻¹³ and at most 500 iterations per stage. Inject
10⁶ isotropic 14.1 MeV neutrons/s, half in each plasma region.
All bands have unit efficiency. To replay the five cases, run

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_gamma_order.py plan/d039d/p7.json \
    build/d039d-gamma-order --ray-count 16384 --sets 8 --seed 9401
```

All 40 runs converged. The [320 channel rates](d039d/gamma/rates.csv)
come from parallel runs with explicit group masks and a separate neutron
tally. The full P7 broadband responses matched D039d.1 exactly and
the sum of the three gamma bands matched the broadband tally within
3 × 10⁻¹⁴ counts/s. The example independently reproduced the five
cases for seed 9401, including the zero direct rates. The
[paired summary](d039d/gamma/summary.json) uses the example's aggregation
routine. All means and standard errors were checked from the individual
seed differences.

![Changes in gamma count rates by angular block](d039d/gamma/gamma.png)

Broadband results in counts/s for 0.1–20 MeV follow. Uncertainties
on the changes are one paired standard error.

| Quantity | Upper | Lower |
| --- | ---: | ---: |
| Isotropic rate | 0.91549 | 0.88419 |
| Neutron transfer change | −0.03761 ± 0.00138 | −0.03981 ± 0.00147 |
| Prompt angular change | 0 | 0 |
| Photon transfer change | −0.02487 ± 0.00309 | −0.03007 ± 0.00291 |
| Interaction | −0.00109 ± 0.00018 | −0.00099 ± 0.00020 |
| Combined change | −0.06358 ± 0.00412 | −0.07087 ± 0.00415 |
| Full P7 rate | 0.85191 | 0.81332 |

The reduction from the isotropic mean is 6.94% above and 8.02% below.
The 0.5–2 MeV band shows the largest relative change, 8.15% and 9.22%.
Neutron and photon angular effects are comparable there. Above 2 MeV
the neutron term is larger in both views. The interaction accounts for
1.7% and 1.4% of the respective broadband changes. Adding the separate
changes alone slightly understates the reduction.

**Decision.** Retain anisotropic neutron and photon transfer in camera
comparisons. For these four proxies P0 suffices for prompt emission.
Keep higher prompt moments available for other data. The P0-to-P7 change
measures sensitivity to isotropy. It does not determine the lowest
adequate photon order. Next hold neutron transfer at P9, keep prompt
production at P0 and vary photon order independently on the same seeds.

## D039d.4 Compare photon orders at fixed neutron transfer

2026-12-17 · Phase 6 · Follows D039d.3

Hold neutron transfer at P9 and prompt production at P0. Keep all P0
matrices, totals, excess and production budgets unchanged. Use the same
P9 solver basis (100 real harmonics per group) for every comparison.
For photon order L from 0 through 9 retain photon transfer planes
0 through L and zero the higher planes. This isolates truncation of
photon scattering. The fixed basis also means these runs cannot measure
a speedup from storing fewer photon harmonics.

The [photon extension](d039d/photon_p9.json) holds only planes 8 and 9
for the panel and collimator in cm⁻¹. It comes from the same full P11
package as the [neutron extension](d039d/neutron_p11.json). Both are
bound to the [P7 master](d039d/p7.json) by its SHA-256 digest.
Use 16384 chords, seeds 9401–9408, aperture quadrature 16 × 32,
tolerance 10⁻¹³ and a cap of 500 iterations per stage. The two views
score 0.1–0.5, 0.5–2, 2–20 and 0.1–20 MeV from the same 10⁶ isotropic
14.1 MeV source neutrons/s as D039d.3.

### How to read the comparison

For each channel, form the difference D = R(L) − R(9) on each seed
before averaging. Compare the mean difference and its standard error
s(D)/√8 with the positive mean P9 rate. Use P9 as a comparison point.
There is no independent reference for absolute accuracy here.

To illustrate sensitivity to the choice of tolerance, divide
|mean(D)| + 2 s(D)/√8 by the mean P9 rate. Take the maximum across
the eight channels, then require that the candidate and every higher
tested order meet the chosen tolerance. This avoids selecting an
isolated crossing when changes alternate in sign. Treat the denominator
as a fixed scale. This screen is a practical comparison for the sampled
camera. It gives no simultaneous confidence guarantee or bound on errors
in P9 itself. A missing pair prevents a conclusion for that comparison.

### Reproduce the sweep

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_photon_order.py plan/d039d/p7.json \
    plan/d039d/neutron_p11.json plan/d039d/photon_p9.json build/d039d-photon-order \
    --ray-count 16384 --sets 8 --seed 9401
```

The [example](../examples/python/camera_photon_order.py) assembles the
two extensions and checks that every retained moment obeys the P0 bound.
The independent sweep used the original full P11 data with explicit
group masks and an additional neutron tally. The assembled transfer
blocks matched the independent inputs exactly for every order. The
[Python guide](../bindings/python/README.md#d039d4-photon-scattering-orders)
describes the output columns and extension generator.

### Scope of the reference

The P9 comparison applies to the measured channels. For example, the
tungsten same-group photon transfer coefficient at 0.1–0.125 MeV is
3.42212 cm⁻¹ at degree zero. The degree 9 and 11 coefficients in the
full package are 0.77112 and 0.55916 cm⁻¹. Higher angular moments
remain appreciable even if a detector rate changes little. A different
aperture, material or energy window may need a higher order.

### Results

All 80 solves converged. Across the [640 channel scores](d039d/photon/rates.csv)
the three gamma bands summed to the broadband tally within 3 × 10⁻¹⁴
counts/s. At fixed seed the broadband neutron control agreed with the
sum of the D039d.2 P9 neutron rates within 5 × 10⁻¹³ counts/s. For seed
9402 the example reproduced the independently assembled runs at photon
P0, P4 and P9, including iteration counts. All [paired statistics](d039d/photon/summary.json)
were checked separately from the seed differences.

![Photon transfer truncation relative to P9](d039d/photon/order.png)

The minimum tested orders below P9 meeting the illustrative targets
are shown here. Each column includes both views.

| Target relative to P9 | Broadband only | All eight channels |
| ---: | ---: | ---: |
| 2% | P2 | P2 |
| 1% | P2 | P4 |
| 0.5% | P4 | P6 |
| 0.25% | P6 | P8 |

The P9 means for 0.1–20 MeV are 0.85351 and 0.81433 counts/s
in the upper and lower views. At P2 the worst broadband difference
including the uncertainty allowance is 0.954%. The upper 0.1–0.5 MeV
band reaches 1.639% at P2 and limits the choice for every order from
P2 to P8. At P4 its mean shift is −0.564% with a paired standard error
of 0.120 percentage points. The resulting 0.804% falls below 1%.
At P6 the corresponding value falls to 0.444%.

**Decision.** For exploratory studies of this camera at a 1% target
relative to P9, use P4 photon transfer when scoring the three energy
bands and P2 for broadband alone. Keep P9 neutron transfer and P0 prompt
production for these materials. Before relying on the lower orders,
repeat the selected comparisons at 32768 chords and check the P9
reference against P11 photon scattering. A separate performance study
would be needed before changing the solver to use different basis
sizes for neutrons and photons.

## D039d.5 Check the photon recommendations at 32768 chords

2026-12-17 · Phase 6 · Follows D039d.4

Retest photon P2 for broadband scoring and P4 for all eight channels
against P9 and P11. Hold neutron transfer at P9 and prompt production
at P0. Keep the same 24 neutron and 30 photon groups, two camera views,
10⁶ isotropic 14.1 MeV source neutrons/s, unit efficiency, 16 × 32
aperture directions, seeds 9401–9408, tolerance 10⁻¹³ and cap of 500
iterations per stage. Double the chord count to 32768 per seed.

Use the [P7 master](d039d/p7.json), the existing [neutron moments](d039d/neutron_p11.json)
and the [photon extension through P11](d039d/photon_p11.json).
The extension contains photon transfer degrees 8–11 in cm⁻¹ for the
panel and collimator. Its first two planes match the D039d.4 photon
extension exactly. The solver uses a common P9 basis for photon P2,
P4 and P9. For photon P11 it uses a P11 basis with zero neutron
coefficients above P9. Pad prompt transfer above degree zero in every
case. None of these choices changes the P0 production budgets.

For each candidate and reference, subtract the two count rates in
counts/s within each seed. Use the same illustrative screen as D039d.4,
dividing the absolute mean difference plus two paired standard errors
by the mean reference rate. Take the maximum across the two broadband
responses or across all eight channels. Check P2 and P4 directly
against P11 as well as against P9, retaining the covariance across
orders. These are checks of selected orders, not a new scan of all
possible cutoffs.

### Replay and basis check

```sh
ALEA_NUM_THREADS=1 python3 examples/python/camera_photon_order.py plan/d039d/p7.json \
    plan/d039d/neutron_p11.json plan/d039d/photon_p11.json build/d039d-refine --refine
```

The [refinement mode](../examples/python/camera_photon_order.py)
assembles both extensions. Its four material models matched the
independently truncated full P11 package exactly. With seed 9402,
padding P9 neutron and photon transfer with zeros to P11 left all eight
gamma rates unchanged and took 55 iterations on either basis.

The mean P11 broadband rates were 0.840149 and 0.805262 counts/s in
the upper and lower views. Relative to P11, the P9 means shifted by
−0.0231% and +0.0072% respectively. The largest P9 shift occurred
in the upper 0.1–0.5 MeV band, −0.0816% with a paired standard error
of 0.0377 percentage points. P11 took 52–134 iterations across the eight
seeds, compared with 49–109 at P9. These counts include both species.

### Results and decision

All 32 solves converged. For the [256 channel scores](d039d/refine/rates.csv)
the three gamma bands summed to the corresponding broadband rates
within 2 × 10⁻¹⁴ counts/s. The neutron control agreed with the D039d.2
P9 neutron band sum within 3.2 × 10⁻¹³ counts/s. Independent runs
used the full P11 package, explicit group masks and an extra neutron
tally. The example reproduced the gamma rates for seed 9402 at P4 and
P11. All five [paired comparisons](d039d/refine/summary.json) were
checked from the individual seed differences.

![Photon refinement at 32768 chords](d039d/refine/refine.png)

The table shows the largest absolute paired mean difference plus two
standard errors, divided by the corresponding mean reference rate.

| Candidate | Reference | Broadband only | All eight channels |
| --- | --- | ---: | ---: |
| P2 | P9 | 0.666% | 1.029% |
| P2 | P11 | 0.679% | 1.085% |
| P4 | P9 | 0.258% | 0.501% |
| P4 | P11 | 0.279% | 0.580% |
| P9 | P11 | 0.053% | 0.157% |

**Decision.** Retain P2 for broadband-only comparisons and P4 for
energy-resolved comparisons at the illustrative 1% target on this
camera. The upper 0.1–0.5 MeV band rules out P2 under this criterion.
For P4 relative to P11 the largest mean shift is −0.420% in the upper
low-energy band. The lower low-energy band has a larger standard error
and sets the 0.580% maximum after the allowance. P4 does not meet a
0.5% target for all channels in this test. The checks quantify photon
order sensitivity at fixed material data and geometry. Independent
continuous-energy validation remains open.

The next optimization can use these padded runs as regression cases.
At P9 neutron and P4 photon order, the 24 neutron groups need 2400
harmonic coefficients per region and the 30 photon groups need 750
when prompt emission is isotropic. Packing these fields would reduce
the count from 5400 to 3150 per region, or 41.7%. This is a storage
estimate for the moment arrays alone. Any implementation must also
preserve moments required by anisotropic prompt transfer in both
forward and adjoint transport.

## D040 Keep Classic and add Compact for coupled random rays

2026-12-17 · Phase 6 · Follows D039d.5

Preserve the current solver as Classic and keep it as the default.
Offer explicit Compact and Auto selection on coupled models. Auto
selects Compact only when it reduces the number of stored moments.
Leave single-species behavior and existing constructors unchanged.

Accept independent Legendre limits for neutron transfer, photon
transfer and prompt production. Each input block supplies exactly
its requested planes starting at P0. Keep the existing units, group
ordering and forward-direction convention in the adjoint. Classic
pads each block to the maximum degree with zeros. Compact uses the
same physical coefficients. For each species retain the larger of
its scattering and prompt orders, since either side of the prompt
coupling may be upstream. Pack each region in neutron then photon
group order with (L + 1)² real moments per group.

Compare both implementations on identical chords and apertures,
including reversed transport, source folding, paired contributions
and crossings. Convergence tests use each implementation's stored
moments. Residuals and iteration counts can therefore differ. Check
converged physical outputs at tight tolerances and keep explicit
nonconvergence reporting. Measure memory and runtime separately.

Implemented in C and Python. The [D040 benchmark](d040/README.md)
reproduced the 24 saved detector rates for the three seeds. Compact
reduced storage per angular field by 41.7% and median process peak
memory by 11.9% on this camera. The median paired forward speedup
was 1.42×. The combined check reproduced the pre-change Green arrays
and contribution scores. Keep Classic as the reference and default.
Auto uses the moment count alone, so it makes no speed guarantee.

## D040a Test a vertical profile reconstruction with an eleven-view camera

2026-12-18 · Phase 6 · Synthetic application

Keep the application in the Python examples. Use a scaled torus of major
radius 30 cm and minor radius 10 cm with two steel shells, an outboard
port and a tungsten collimator. Each angled bore feeds an ideal neutron
and photon channel. Reuse the D038 multigroup data and track prompt
gammas generated by a 14.1 MeV neutron source.

The [fan camera notebook](../examples/python/09_fan_camera_reconstruction.ipynb)
resolves 60 active cells of an 8 × 8 poloidal grid. A single fan does
not determine an arbitrary emissivity in 60 cells. Fit eight nonnegative
band emission rates in neutrons/s. Within each band assume Gaussian
radial emissivity and normalize using the clipped toroidal volumes.
Combine these emission fractions with the adjoint response in counts
per emitted neutron. Regularize the weighted least squares fit with a
second difference across adjacent bands.

Use fresh forward solves for synthetic measurements and keep the
calibration fixed. Compare direct neutron, total neutron and joint
neutron–gamma fits on the same neutron counts. Check the effect of
a changed radial distribution separately. Count fluctuations, chord
sampling, model assumptions and discretization can all affect the
inferred profile. Both transport directions use the same multigroup
physics. The independent continuous-energy comparison remains open.

## D041a Score surface current in forward Monte Carlo

2026-12-18 · Phase 6 · Reference transport

Keep detector scoring in the general fixed-source tally plan. Add a
surface registration function and a result accessor so existing tally
structures retain their layout. The Python interface uses the same
transport run as other tallies.

An ideal detector counts incident statistical weight once per accepted
crossing. Projected area is already represented by the sampled tracks.
Apply optional energy-dependent response in counts per crossing. Use
the transported energy, arrival time and incident material at the hit.
Form moments from the total for each complete source history, including
all descendants and repeat hits.

Use scene-facing normals for virtual planes, disks and rectangles, as
in the Random Ray aperture model. Score incoming flights on the interval
open at the start and closed at the end. A second mode counts incidence
from either side of an existing physical boundary by navigator surface ID.
Score before the boundary action. A periodic relocation has no flight
and cannot generate a virtual crossing.

Uncollided means the original source particle before its first nuclear
or photoatomic collision. Every descendant is collided from birth.
Reflection and transmission preserve this classification. For a neutron
source, a photon surface score therefore includes prompt production and
any subsequent photon scattering. This estimator does not implement
variance reduction or validate the camera by itself.

The [slab example](../examples/python/sandwich_slab_transport.py)
checks the uncollided current independently of the energy-window
track-length estimate. With FENDL-3.2c Fe-56 and Al-27, 30,000 source
histories and seed 3323, the downstream disk measured 0.538000 ± 0.002878
uncollided crossings per neutron against 0.537022 from exponential
attenuation. Collided crossings contributed 0.158667 per neutron.
The uncertainty is one source-history standard error.

## D041b Compare the two-view camera with analogue transport

2026-12-18 · Phase 6 · Follows D041a

Use the [continuous-energy driver](../examples/python/camera_continuous.py)
to establish a baseline before introducing variance reduction. Preserve
the D038 source, aperture acceptance and number densities. Select the
four neutron and four photoatomic ACE tables by identifier and verify
the header at each file address. The multigroup matrices play no role
in the continuous-energy calculation.

Add a circular torus to the prepared source API in C, Python and Lua.
For major radius R₀ and minor radius a, draw a uniform point in the
cross-section disk, accept with probability R/(R₀ + a), then draw a
uniform toroidal angle. This samples the volume element R dR dz dφ
without discretizing the plasma edge. Check the support, the mean
radius R₀ + a²/(4R₀), the second moment of z equal to a²/4, and replay
by history ID.

Use the same seed across process chunks with disjoint history ranges.
Pool first and second moments of the complete history scores. Score
total neutron current separately so its variance includes the covariance
of direct and collided scores. Keep an empty standard error for a
detector with no observed crossings. In Random Ray, fold the three
neutron bands together within each seed before estimating uncertainty.
Use the refined P9 neutron and P4 photon results from D039d.

The [100-million-history run](d041b/README.md) at seed 9401 produced
33.91 ± 0.58 and 33.57 ± 0.58 neutron counts/s. Monte Carlo exceeded
Random Ray by 0.246 and 0.219 counts/s for collided neutrons. These
differences are 1.32 and 1.09 times the quadrature sum of sampling
errors. Only 78 and 85 photon crossings were scored, giving about 11%
relative standard errors. The separate NumPy calculation of direct
neutron current gave 31.0014 ± 0.0101 counts/s per view.

Keep the analogue calculation as a check for variance reduction.
Prioritize collided neutron and photon precision before attributing
differences to group collapse or scattering order. A common geometry
library, shared evaluated data and the ability of continuous-energy
particles to leave the group grid and produce accepted descendants
limit what this comparison can establish.

## D041c Keep source bias optional and measure efficiency by signal

2026-12-18 · Phase 6 · Follows D041b

Add [sphere targeting](../docs/FIXED_SOURCE_WORKFLOW.md#biasing-an-isotropic-source-toward-a-sphere)
to isotropic sources in C, Python and Lua. Preserve the existing source
specification layout and the analogue sequence when bias is omitted or
zero. Build the target cone from each sampled emission point. Use a
mixture with a strictly positive isotropic component, and correct the
weight using the full mixture density on both branches. Directions
outside the cone can still feed the camera after scattering. Positions
inside or on the target sphere retain ordinary isotropic sampling.

Check the weighted moments, the solid angle of a disk in vacuum, narrow
cones, replay by history ID and the [coupled camera](d041c/README.md).
Compare independent seeds at fixed worker count using the variance
per history and the product of elapsed time and variance of the mean.

The 10% aperture configuration improved direct neutron efficiency by
about 26× per history and 10× per elapsed time in this benchmark.
Targeting the full assembly at 25% reduced the variance of secondary
scores per history, but histories cost more to transport. Neither
configuration gave consistent runtime gains for secondaries. Keep
analogue sampling as the default. Investigate detector-directed scoring
at collisions next, with particular attention to the angular emission
laws and attenuation on the path to the aperture.

## D041d Estimate collided disk current by conditioning on azimuth

2026-12-18 · Phase 6 · Follows D041c

Keep crossing scores as the default. Offer an additional next-event
estimator for collided disk currents in C and Python. Preserve the
sampled outgoing energy and polar angle of every scattered particle
and emitted child. The collision kernels sample azimuth uniformly
about the incoming axis. Condition that draw on the arc that can
intersect the sphere enclosing the disk, then check the actual disk.
This works for anisotropic neutron scattering and correlated photon
production without evaluating an inverse reaction law. A kernel with
azimuth-dependent physics would need a different conditional law.

Use the outgoing statistical weight, the arc fraction of a full turn,
the straight-path transmission and the detector response. Evaluate
attenuation with a separate navigator and an independent RNG domain.
Retain neutron probability-table quantiles across adjacent cells of
the same material. Preserve the actual transport trajectory. Suppress
ordinary crossing scores for this estimator until a boundary action,
then score actual crossings until the next collision. Accumulate all
contributions within each source history before squaring.

The [two-view benchmark](d041d/README.md) replayed the eight D041c
ordinary rates exactly. At 20 million histories the next-event
relative standard errors were 4.35–4.50% for collided neutrons and
4.85–5.40% for photons. The independent D041b rates agree within
one combined standard error in every view. Use next-event scores
for the next spectral comparison while retaining crossing controls.
Record both sampling uncertainty and discretization sensitivity
before interpreting spectral differences.

## D041e Compare secondary camera signals in matched energy bands

2026-12-18 · Phase 6 · Follows D041d

Use three arrival-energy bands per species and view. Exclude the
uncollided 14.1 MeV line from the neutron comparison. Keep ordinary
crossing controls, including that line, alongside the next-event
estimates. Store moments per source history and band. Retain the
broadband calculation for uncertainties on integrated totals.

In the [spectral benchmark](d041e/README.md), compare continuous-energy
Monte Carlo to D039d P9 neutrons and P4 photons. Estimate the sensitivity
to scattering order using paired chord sets. Report sampling errors
and order shifts separately. The largest initial difference, in the
lower 10–14 MeV neutron band, fell from 2.00 to 0.40 combined standard
errors in an independent 20-million-history Monte Carlo repeat. Keep
both seeds. This result gives no basis to retune the group model.
Check spatial refinement at fixed groups and angular order next.

## D041f Check spatial refinement on identical chords

2026-12-18 · Phase 6 · Follows D041e

Expose D026c refinement boxes through the Python mesh list. Preserve
CSG cell order and the native x, y, z ordering within a box. Keep the
original mesh for plasma and vacuum. For the metal, test bisection in
z, in x along the bores, and along both axes. The x-only mesh gives
the same number of regions as the z-only mesh. Leave y unchanged.

Use Compact with the D041e groups, P9 neutrons, P4 photons and P0
prompt production. Reuse 32,768 chords for each of seeds 9401–9408
across meshes. Verify the base against D039d and keep the direct
neutron signal separate. Retain both Monte Carlo references.

In the [spatial sweep](d041f/README.md), all eight base solves
converged. All three refinements reached the iteration cap on seed
9408. Withhold the eight-set shifts and their errors. Publish each
attempt and its channel rates, leaving failed scores blank. The
largest individual change was +7.78% in lower-view collided neutrons
at 14–14.2 MeV. It cannot be interpreted as a systematic mesh bias.

Keep the separate 65,536-chord check on seed 9408 out of the
32,768-chord statistics. Both 147-region meshes converged with the
larger sample, but the 291-region mesh again failed. The failures
occurred at exactly 500 iterations, before the photon stage. Record
neutron residuals per iteration and chord coverage per region next.
Check stability across
seeds before choosing a working spatial mesh or varying the energy grid.
