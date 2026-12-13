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
