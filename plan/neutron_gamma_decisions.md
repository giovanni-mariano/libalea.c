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
