# Neutron and gamma diagnostics with Random Ray in libalea

See the [decision record](neutron_gamma_decisions.md) for the reasoning behind
the plan, earlier alternatives and open questions.

## Objective

Predict what each diagnostic channel measures, where its signal originates,
and which transport paths contribute to it. Target installed tokamak diagnostics,
with ITER E-lite as a candidate full-machine benchmark. Keep the geometry and
plasma source interfaces general enough for future stellarator applications.

Use detector response accuracy, spatial resolution, spectral fidelity and
signal-to-background ratio to guide refinement. The scope covers synthetic
diagnostics, plasma emissivity reconstruction, channel cross-talk and detector
positioning studies. Nuclear heating is outside this scope.

## Response matrix

For detector channel $d$, measured energy bin $k$, plasma region $j$ and
emitted energy group $g$, compute

$$
R_{d,k} = \sum_{j,g} A_{d,k,j,g} S_{j,g}.
$$

Each column of $A$ represents a normalized source basis. For a uniform,
isotropic basis in region $j$, $S_{j,g}$ is the total emission rate in
particles/s integrated over that region and group. The coefficient is the
expected count per emitted particle. For group-integrated emission and the
corresponding group importance,

$$
A_{d,k,j,g} = \frac{1}{4\pi V_j}
\int_{V_j}\int_{4\pi}\psi^\dagger_{d,k,g}(\mathbf r,\Omega)
\,d\Omega\,dV.
$$

Convert emissivity densities to total rates once. Record the within-group
spectrum and angular distribution assumed for each basis. Use separate source
bases for primary neutrons and primary photons.

One adjoint solution per independent channel and measurement bin yields a row
of the matrix. Reuse it across plasma profiles with fixed geometry, transport
data, source bases and detector model. The product $A_{d,k,j,g}S_{j,g}$
attributes the measured rate to the emitting plasma region and group.

For axisymmetric volumetric emissivity $q$, an equivalent poloidal
representation uses $K=R\int_0^{2\pi} G\,d\phi$. In each finite bin
multiply the count per emitted particle by its toroidal volume divided
by its clipped poloidal area. Integrate $Kq$ over area. The measured
rate is unchanged. See the [neutron](tokamak_neutron_kernel.png) and
[gamma](tokamak_gamma_kernel.png) comparisons.

## Transport design

1. Reuse ALEA's [hierarchical batch ray API](../include/alea_raycast.h) and
   [characteristic tracks example](../examples/c/characteristic_tracks.c).
   Preserve ordered segments, boundary conditions and repeated-cell occurrence
   identities. Keep material cells, scattering source regions and plasma or
   diagnostic meshes independent. Split tracks at region boundaries as needed.
2. Share a multigroup characteristic integrator between forward and adjoint
   Random Ray sweeps. For constant directional source $Q$ over length $L$,
   integrate both outgoing flux and track integral. Use stable small-optical-depth
   expressions. In vacuum the outgoing flux is $\psi_{in}+QL$ and the track
   integral is $\psi_{in}L+QL^2/2$.
3. Use the forward plasma source to compute one radiation field per scenario.
   Launch the adjoint solution from each detector response. Apply the weighted
   discrete transpose of the forward production and projection operators.
   Account for group, angular and volume conventions. Start with isotropic
   scattering using [multigroup materials](../include/alea_multigroup.h), then
   extend to anisotropic moments and coupled species.
4. Compare boundary-launched random characteristics with internally launched
   rays. Incoming vacuum boundary values are known. Long plasma voids preserve
   initialization errors on internal rays. Test convergence with inactive
   length, coverage and ray density.

### Required anisotropic scattering

Fast-neutron diagnostics require anisotropic scattering in both forward and
adjoint transport. The [multigroup API](../include/alea_random_ray.h) accepts
caller-supplied Legendre transfer moments through order 32. Phase 2 includes
angular moment accumulation and directional source reconstruction. Keep the
isotropic ($P_0$) path as a regression case.

### Phase 5 nuclear data generation

ALEA must generate the multigroup data needed by the diagnostic from
continuous-energy nuclear data. Start with neutron elastic scattering using
the evaluated angular law. For each incident group, weight the joint outgoing
energy and laboratory scattering cosine distribution by the incident spectrum
and reaction cross section. Accumulate Legendre moments within each outgoing
group, normalize by incident group fluence and combine nuclides by number density.
Record library version, temperature, group edges, spectrum and angular order.

Extend coverage to inelastic scattering, neutron multiplication, photon
transport and prompt photon production. Support multiplicity-weighted
production separately from removal before admitting multiplying channels.
Report unsupported reaction laws explicitly. Validate against independent
group processing and continuous-energy responses. Refine angular order and
group structure separately and check channel spectra and scattered rates.

### Detector response and ray sampling

Begin with a finite planar aperture, angular acceptance and energy-dependent
efficiency. For an incident surface response include the projected current
factor $|\Omega\cdot n|$ once in the integration measure. Assign the collimator
to either the global geometry or the local response model. Include species,
energy redistribution and measurement thresholds when modeling real channels.

Use a dedicated detector quadrature for the direct signal. Evaluate three
ray populations for the iterative solution.

| Population | Purpose |
| --- | --- |
| Plasma-oriented | Resolve primary emission and its propagation |
| Detector-oriented | Resolve narrow acceptance and streaming paths |
| Global | Cover diffuse scattering and indirect paths |

Derive weights from the target measure and actual sampling density, including
the full mixture density when combining populations. Check coverage of small
regions and retain support for background paths. Evaluate sampling choices at
equal computational cost using detector response errors.

## Diagnostic outputs

### Direct, scattered and secondary signals

Store separate response matrices for mutually exclusive contributions. Classify
transport up to the detector response surface.

- **Direct** covers primary particles reaching the detector without collision.
- **Scattered** covers same-species primary transport with one or more
  scattering events.
- **Secondary** covers neutron-induced prompt photons, including their
  subsequent scattering. Assign these paths to the secondary component once.

Compute direct attenuation on CSG tracks. Use the uncollided field to form
the first-collision source for the collided solve. Verify that summing the
components reproduces the total response. Compare nominal field of view with
off-axis sensitivity and cross-talk between channels.

For prompt neutron-to-photon coupling with negligible photonuclear feedback,
solve neutrons first in forward mode and use their photon production as a
source. In adjoint mode solve photons first and apply the transposed production
operator to generate neutron importance. Record the production yields, spectra
and angular assumptions used.

### Contribution maps

For a selected channel and measured energy bin, evaluate the contributon flux

$$
C_d(\mathbf r) = \sum_g \int_{4\pi}
\psi_g(\mathbf r,\Omega)\psi^\dagger_{d,g}(\mathbf r,\Omega)\,d\Omega.
$$

After source convergence, replay each characteristic in reverse for the
adjoint sweep. Pair both fields at the same position and physical direction.
Integrate their product along each segment using reconstructed angular fluxes.
This allows storage of source moments between sweeps. Validate the map against
the change in detector rate caused by a small local absorption perturbation.

For response flow, also integrate the product weighted by the physical
direction to obtain the vector contributon current. Score crossings of
selected region interfaces directly during paired replay. Keep the two
directions separate and sum their signed difference over all coupled
groups before dividing by the detector rate. Check this balance against
the aperture signal on complete surfaces that separate the source and
detector. See [D029–D031](neutron_gamma_decisions.md#d029-score-the-vector-contributon-current).

Use the maps to investigate port streaming, collimator bypass, cassette
scattering and sensitivity to nearby structures. Also score two local quantities
with inner products over energy and direction.

- $\langle\psi_d^\dagger,K_s\psi\rangle$ measures importance-weighted scattering
  events. Multiple events can contribute along one detected path.
- $\langle\psi_{\gamma,d}^\dagger,P_{n\gamma}\psi_n\rangle$ attributes secondary
  gamma response to photon production locations.

## Python workflow

Start with the [two-view tokamak diagnostics notebook](../examples/python/08_tokamak_diagnostics.ipynb)
to follow a calculation from camera geometry to detector rates, plasma
profiles, spatial response and an absorption perturbation. The notebook
distinguishes the evaluated material calculation from the synthetic model
used to explore transport paths.

For a synthetic inverse problem, open the
[eleven-view fan camera](../examples/python/09_fan_camera_reconstruction.ipynb).
It uses a scaled torus with a diagnostic port, generates counts with
forward transport and reconstructs the vertical neutron emission profile
using an adjoint response matrix. The radial dependence is prescribed.

To see where the detector is sensitive to emission, open the
[spatial Green function notebook](../examples/python/05_plasma_green.ipynb)
or view the [R–Z maps](tokamak_camera_green.png). Each map assumes isotropic
emission uniform around the torus in each bin.

For interactive testing, open the [camera notebook](../examples/python/04_camera_diagnostics.ipynb)
and choose **Run All**. Move the plasma emission between the two halves
of the torus, select a detector and compare a predicted change in response
with a new forward solve. The [example plot](tokamak_camera_dashboard.png)
shows the upper photon channel at 75% upper emission.

For a script, start with the [runnable two-channel camera](../examples/python/03_random_ray_camera.py)
and the [PyAlea interface](../bindings/python/README.md#random-ray-diagnostics).
After generating the example matrix, evaluate the response to a unit
fast neutron source in the upper half of the torus in a new process.

~~~python
import numpy as np
import pyalea

matrix = pyalea.green_matrix_read("output/camera.grn")
density = np.zeros_like(matrix["direct"][:1])  # one profile
density[0, 1, 0] = 1.0 / matrix["volumes"][0, 1]
result = pyalea.green_matrix_fold(matrix, density)
print(result["mean"][0], result["standard_error"][0])
~~~

Export response components, statistical uncertainties, species, group edges,
region volumes, source normalization, detector bins, sampling settings, seeds
and code and nuclear data versions. Preserve the information needed to estimate
uncertainty in folded signals from correlated matrix entries.

## Implementation and validation sequence

| Phase | Deliverable | Acceptance check |
| --- | --- | --- |
| 1 | Shared segment kernel and forward Random Ray | Analytical vacuum and absorber cases, isotropic scattering balance and refinement |
| 2 | Multigroup forward and adjoint Random Ray with direction-aware tracks | Weighted transpose test with asymmetric transfer and forward–adjoint reciprocity |
| 3 | Finite detector and direct Green matrix | Solid angle, slab attenuation, collimator edge and refined quadrature |
| 4 | Scattered response and paired contribution sweeps | Component closure, folded response against forward runs and absorption perturbation |
| 5 | Generate anisotropic multigroup data and couple prompt neutron–gamma transport | Independent multigroup comparison and secondary production balance |
| 6 | Simplified tokamak camera, then ITER E-lite if available | Compare channel spectra, direct signal, background and cross-talk with forward continuous-energy Monte Carlo |

Track response convergence, missed regions, independent replicate variability,
wall time and peak memory. Use absolute errors for near-zero coefficients.
Separate multigroup modeling error from transport discretization error by
first comparing solutions with identical multigroup data. Set tolerances per
diagnostic and benchmark before evaluating full-machine performance.

### Next validation milestones

Start with the independent [multigroup sphere reference](../tests/reference/mg_sphere.h)
and [radial quadrature](../tests/reference/radial_check.py) in D023.
Use common group data to isolate transport error. Then proceed in this order.

1. D024 separates the coupled source mesh from material cells. Keep region
   identities stable through forward, adjoint and aperture sweeps.
2. D025 estimates uncertainty across independent chord sets, including
   correlations between Green coefficients used in the same folded rate.
3. D026 compares a [two-channel toroidal source benchmark](../tests/integration/test_tokamak_camera.c)
   against independent Monte Carlo integration of direct and single-collision
   responses. D041b extends the comparison to continuous-energy transport
   with multiple scattering and the D038 materials.
4. D026b separates [spatial averaging and sampling errors](tokamak_camera_convergence.pdf)
   in the camera. Prioritize collimator refinement and independent chord sets
   before relying on secondary rates.
5. D026c adds user-defined [local refinement boxes](../include/alea_multigroup.h)
   and tests their spatial error on the same two views. The box layout is
   fixed for a solve. Automated refinement remains open.
6. D026c.1 limits each sampled chord to its physical length and parallelizes
   chord generation and track assembly. General raycasting optimization
   (D026c.2) proceeds independently of this sequence.
7. D026d tests [optional focused sampling](../include/alea_multigroup.h).
   Mix global chords with full-length chords that intersect a selected sphere.
   Compare detector precision and elapsed time against independent uniform sets.
   Check forward–adjoint reciprocity with the same weighted tracks.
8. D027 shares tracks and the forward solution across detector channels and
   measured energy bins. Select forward, adjoint or combined mode in the
   [C detector API](../include/alea_diagnostics.h). The adjoint mode builds
   Green rows without a plasma profile.
9. D028 [saves Green matrices](neutron_gamma_decisions.md#d028-save-green-rows-for-new-plasma-profiles)
   with one scattered response per independent ray set. Reload them to
   evaluate new plasma profiles and their sampling errors without transport.
10. D029–D031 score vector currents and oriented surface crossings in a
    combined solve. Validate neutron and photon response balance on the
    camera and compare the portions crossing metal and vacuum.
11. D032 [plots the upper photon response](tokamak_camera_currents.png)
    across the camera and projects the vector current through the metal.
    Directional distributions at selected surfaces and offline replay
    of converged source moments remain open.
12. D033 [scores planes and circular patches](neutron_gamma_decisions.md#d033-score-planes-and-circular-patches)
    independently of region boundaries. Check both crossing directions
    against D030 and test sensitivity to cuts inside scattering regions.
13. D034 exposes the coupled detector solve and Green matrix operations
    in PyAlea. Compare the synthetic camera with the C regression before
    extending the solver to automatic refinement and sensitivity studies.
14. D035 adds an interactive camera study with profile mixing, detector
    rates, surface balance and absorption perturbations.
15. D036 resolves the plasma Green functions on a toroidal R–Z grid.
16. D037 checks the [direct neutron response](tokamak_camera_opacity.png)
    against an independent visibility and attenuation integral. Run the
    [validation notebook](../examples/python/06_camera_validation.ipynb)
    to compare [map and rate convergence](tokamak_camera_validation.png)
    and measure the scattered signal across independent ray sets. Refine
    angular quadrature alongside the plasma grid.
17. D037b compares equal total emission and equal volumetric emissivity
    in the [spatial Green function notebook](../examples/python/05_plasma_green.ipynb).
    Verify that area and volume integration give identical detector rates.
18. D038 uses [evaluated nuclear data](../tests/nucdata/camera_material.c)
    to generate a steel surrogate and tungsten for the
    [two-view camera](../examples/python/07_material_camera.py). Check
    attenuation against pointwise data, compare the direct neutron rate
    with the bore integral and fold each adjoint Green row against the
    same source used in the forward solve.
19. D039a varies the number of draws used to generate the Fe-56 and W-184
    neutron transfer rows for 14–14.2 MeV. Compare individual P0 and P1
    coefficients, the outgoing spectrum and the four detector rates
    across independent material seeds using common transport rays.
    Keep the flat spectrum and the energy and angular grids fixed.
20. D039b varies the [incident interval and spectrum](tokamak_camera_windows.csv)
    around 14.1 MeV while retaining the D039a outgoing groups. Compare
    same-group transfer and [collided rates](tokamak_camera_window_rates.csv).
21. D039c refines both incident and outgoing groups at P1. Regenerate
    neutron, prompt photon and photoatomic data on three nested grids.
    Compare the same 22 measured energy bins and their Green functions
    using the [spectral camera](../examples/python/07_material_camera.py).
    Keep the existing JSON and Green matrix formats. Revisit persistence
    only when library size or access patterns justify a change.
22. D039c.1 isolates the [0.3 MeV photon boundary](../examples/python/camera_photon_split.py)
    with identical neutron data, four paired chord sets and three
    photon material realizations. Check the panel and collimator
    separately before choosing the next low-energy photon grid.
23. D039c.2 compares [uniform and adaptive photon grids](d039c/photon_grid/convergence.png)
    below 0.5 MeV using the same 24 neutron groups. Use eight uniform
    intervals for exploratory camera studies and sixteen for reference
    comparisons. Keep the energy grid fixed when varying angular order.
24. D039d compares [P1 through P7](../examples/python/camera_angular.py)
    on the fixed 24-neutron, 30-photon grid. Reuse moments from one
    P7 package. Check energy-resolved rates and Green coefficients
    against the same ray sets and examine [forward scattering in
    tungsten](d039d/angular.png) separately. All four orders completed at
    8192 chords per set. The [scattered D–T peak](d039d/rates.png)
    still changes by 4–6% from P5 to P7. Check ray density and seed
    sensitivity before adopting a reference angular order.
25. D039d.1 checks [P5 and P7 stability](../examples/python/camera_stability.py)
    over eight seeds at 8192, 16384 and 32768 chords. All 48 forward
    solves converged. The [peak difference](d039d/stability/stability.png)
    persists at 32768 chords.
26. D039d.2 extends [neutron transfer to P11](../examples/python/camera_neutron_order.py).
    The [scattered peak](d039d/neutron/peak.png) changes by less than
    0.5% from P9 to P11 in this sweep. Use P9 for exploratory neutron
    comparisons and check P11.
27. D039d.3 isolates [angular effects on gamma counts](d039d/gamma/gamma.png).
    Both neutron and photon transfer matter. The four proxy nuclides
    emit prompt photons isotropically in these data.
28. D039d.4 compares [photon orders P0–P9](d039d/photon/order.png)
    at fixed P9 neutron transfer and P0 prompt production. For the
    illustrative 1% target relative to photon P9, P2 meets the broadband
    criterion and P4 covers all eight channels.
29. D039d.5 confirms [P2 broadband and P4 energy-resolved scoring](d039d/refine/refine.png)
    against photon P9 and P11 at 32768 chords for this camera.
30. D040 keeps Classic as the default and adds Compact and Auto in C and
    Python. The [paired camera benchmark](d040/README.md) compares P9
    neutron, P4 photon and P0 prompt transfer with identical chord sets.
    Compact reduces each angular field from 5400 to 3150 doubles per
    region. The forward and adjoint checks include Green functions,
    source folds, contributions, currents and surface crossings.
31. D041a adds [surface current tallies](../docs/TRANSPORT_TALLIES.md#surface-current)
    to forward Monte Carlo. Check angular acceptance, energy response,
    collision ancestry and per-history statistics before using these
    estimators for a continuous-energy camera reference.

32. D041b runs [coupled continuous-energy Monte Carlo](d041b/README.md)
    for the two-view camera and compares broadband direct neutron,
    collided neutron and photon rates with the D039d chord sets.
    A separate source-to-disk integral checks the uncollided signal.

33. D041c adds optional [directional source bias](d041c/README.md)
    while preserving the isotropic physical source. Targeting the
    apertures improved direct neutron efficiency. Neither tested setup
    gave consistent gains per second for secondary signals.

34. D041d adds [next-event estimates](d041d/README.md) for collided
    neutron and photon currents at disks. Conditional azimuth sampling
    preserves the joint energy and polar-angle law. On the two-view
    benchmark this reduced variance by about 10× for collided neutrons
    and 21–30× for photons at fixed history count.

35. D041e compares [energy-resolved secondary signals](d041e/README.md)
    in both views using two 20-million-history runs. It separates
    sampling errors from paired changes in scattering order. The
    largest initial discrepancy did not persist in the repeat.

36. D041f tests [spatial refinement](d041f/README.md) with the same
    chords across four meshes. All baseline rates replayed. Each
    refined mesh failed to converge on seed 9408 at 32,768 chords.
    The Python binding now accepts D026c boxes.

Next, investigate the sensitivity of the iteration to chord sampling
on refined meshes. Require a complete matched sweep before estimating
spatial shifts and proceeding to energy discretization, the remaining
angular approximations and full-machine geometry.
