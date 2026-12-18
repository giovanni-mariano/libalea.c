# Transport tallies

`alea_tally.h` defines an optional tally plan for a transport run. Create the
plan after geometry is built, add score specifications, and set
`alea_transport_options_t.tally_plan` before calling
`alea_transport_run_fixed_neutron()`, `alea_transport_run_fixed_source()`, or
`alea_transport_run_sampled_source()`.
The geometry and plan must remain alive
and unchanged for the run. The result owns its tally arrays, so the plan may be
freed after the run.

```c
alea_tally_plan_t* plan = alea_tally_plan_create(system);
alea_tally_spec_t spec = {
    .domain = ALEA_TALLY_CELL,
    .score = ALEA_TALLY_REACTION_EVENT,
    .particle_mask = ALEA_TALLY_NEUTRON,
    .reaction_mt = 16,
    .nuclide_zaid = 3006
};
alea_tally_plan_add(plan, &spec, NULL);
options.tally_plan = plan;
/* Run transport, then inspect result.tallies through
 * alea_tally_results_view(result.tallies, 0, &view). */
```

## Surface current

A surface tally counts statistical weight crossing a detector. Each
accepted crossing contributes the particle weight times the detector
response, which defaults to one. The sampled tracks already account for
projected area. Multiplying by another cosine or dividing by detector
area would change the observable.

For example, place a disk at x = 1 cm looking towards the origin. Score
neutrons by incident energy and direction, with efficiencies of 0.2
and 0.8 in the two energy groups. In Python, include the following
dictionary in the `tallies` list passed to `pyalea.transport_run`.

```python
disk = dict(score="surface_current", domain="surface", shape="disk",
            center=[1, 0, 0], normal=[-1, 0, 0], radius=1.0,
            particle="neutron", history="all", mu_min=0.5,
            mu_edges=[0.5, 0.9, 1.0], energy_edges=[0, 1, 20],
            response=[0.2, 0.8])
result = pyalea.transport_run(system, xsdir, dict(config, tallies=[disk]))
# The axes are energy and incidence cosine.
rates_per_source = result["tallies"][0]["mean"].reshape(2, 2)
```

In C, register the geometry and filters together on an existing plan.

```c
double energies[] = {0, 1, 20}, efficiency[] = {0.2, 0.8};
double cosines[] = {0.5, 0.9, 1};
alea_tally_spec_t filters = {
    .domain = ALEA_TALLY_SURFACE, .score = ALEA_TALLY_SURFACE_CURRENT,
    .particle_mask = ALEA_TALLY_NEUTRON,
    .energy_edges = energies, .energy_group_count = 2
};
alea_tally_surface_t disk = {
    .shape = ALEA_TALLY_DISK,
    .center = {1, 0, 0}, .normal = {-1, 0, 0}, .radius = 1,
    .mu_min = 0.5, .mu_edges = cosines, .mu_bin_count = 2,
    .response = efficiency
};
size_t index;
alea_error_t status = alea_tally_plan_add_surface(plan, &filters, &disk, &index);
```

After a successful run, use `alea_tally_results_view` for the scores and
`alea_tally_results_surface` for the geometry and angle metadata. The
plan copies the input arrays. The result owns the arrays in both views.

| Python shape | C shape | Geometry in world coordinates (cm) |
|---|---|---|
| `plane` | `ALEA_TALLY_PLANE` | Infinite plane through `center` with scene-facing `normal` |
| `disk` | `ALEA_TALLY_DISK` | Same plane with positive `radius` |
| `rectangle` | `ALEA_TALLY_RECTANGLE` | Same plane with positive `half_width` along the projected `axis_u` and `half_height` along normal × u |
| `boundary` | `ALEA_TALLY_BOUNDARY` | Positive `surface_id` reported by the geometry navigator |

Virtual planes and apertures accept incoming flights only. With unit
travel direction **d** and normalized normal **n**, the incidence cosine
is μ = −**d** · **n** and must be positive. Reverse the normal to score
the other direction. Aperture edges are included. A flight owns its end
point and excludes its starting point, so a source on the plane gives
no initial crossing.

For a physical boundary the tally uses the absolute incidence cosine.
It counts both directions, including incidence at leakage, reflection
and periodic boundaries before the action. It follows the surface ID
selected by the navigator, including repeated occurrences. It cannot
score a buried surface that produces no navigation event.

- `mu_min` is inclusive and defaults to zero. Optional increasing
  `mu_edges` in [0, 1] define bins closed on the left. The final bin
  also includes its upper edge so a normal ray can score at μ = 1.
- `energy_edges` are increasing MeV values. Each group excludes its
  upper endpoint. Optional `response` requires one finite nonnegative
  coefficient per energy group. Cosine varies fastest in the output.
  An omitted axis contributes one bin.
- `history="uncollided"` selects the original particle before its first
  collision. `"collided"` includes all descendants from birth and the
  primary after a collision. `"all"` is the default. Boundary actions
  leave the classification unchanged. The C equivalents are
  `ALEA_TALLY_UNCOLLIDED`, `ALEA_TALLY_COLLIDED` and `ALEA_TALLY_ANY_HISTORY`.
- Particle, incident material, energy and time filters apply at the hit.
  Reaction and nuclide filters are unavailable for surface scores.

Multiply the mean score by source strength in particles/s to get counts/s.
For a combined uncertainty across bins, register another tally covering
the desired range so repeated hits in one history remain correlated.
Python returns NaN for a surface standard error with only one history.

### Next-event estimation for collided disk current

Use the following pair to compare an ordinary crossing tally with a
detector-directed estimate on the same histories.

```python
crossing = dict(disk, history="collided")
directed = dict(crossing, estimator="next_event")
result = pyalea.transport_run(system, xsdir, dict(config, tallies=[crossing, directed]))
```

In C, set `disk.history = ALEA_TALLY_COLLIDED` and register the disk
with `alea_tally_plan_add_next_event_disk(plan, &filters, &disk, &index)`.
Use `alea_tally_results_is_next_event` to identify the estimator.
The default surface estimator is `"crossing"`. The next-event option
requires a disk and a collided history. It scores scattered particles
and descendants of either species. Use a separate uncollided crossing
tally for the direct signal.

At each collision, the estimator keeps each outgoing particle's sampled
energy, polar angle and weight. With the polar angle fixed, the possible
directions form a cone about the incoming direction. The sampler draws
an azimuth uniformly from the part of this cone that can reach the
sphere enclosing the disk. It tests the actual disk and its incidence
limits, then traces a separate straight path to the hit. A successful
connection contributes

```text
weight × (sampled azimuth interval / 2π) × exp(−Σᵢ Σₜ,ᵢ ℓᵢ) × response
```

Here ℓᵢ is the path in cm through material i and Σₜ,ᵢ is its macroscopic
total cross section in cm⁻¹ at the outgoing energy. The interval already
accounts for angular acceptance. No extra projected area factor is
needed. This construction uses the uniform azimuth of the current
collision kernels. It preserves energy–polar angle correlations and can
still give zero when the sampled cone misses the detector.

Ordinary transport continues along the original sampled direction.
The directed tally skips ordinary crossings on the straight flight
already estimated. A vacuum escape terminates a connection. After a
reflection or periodic transfer, the tally uses actual crossings until
the next collision. Each estimator forms its own moments from complete
source histories. They estimate the same current and are correlated,
so adding their means would count the signal twice. A standard error
for their difference requires paired history or batch statistics.

## Tracking across a narrow gap or overlap

Fixed-source and adjoint transport use sampled STRICT validation by default.
To try recovery, set `options.navigation_validation = ALEA_NAV_VALIDATE_TRANSPORT`.
In Python and Lua the fixed-source configuration field is
`navigation_validation`, with the value `"transport"`.

At a detected gap, undefined fill or overlap, this mode checks the original
surface crossings and cell occurrences on both sides. The maximum interval
width along the flight is `1e-10` cm. Both ends must transmit, the incident
and outgoing cells must be identified, and an overlap must involve exactly
those two occurrences. A definite intervening material or void cell keeps
its own track. If the ownership or boundary evidence is inconclusive,
the ordinary navigation diagnostic applies. A history starting in a defect
has no incident material to assign.

Within a recovered interval, track length, time, optical depth and collisions
use the incident material or void. Scattered and emitted particles must
verify their new direction independently. Successful runs expose
`result.recovery` (Python: `result["recovery"]`), with the number of recovered
gaps (including undefined fills), overlaps, total unweighted distance in cm
and the last entry and exit surface IDs. The navigator emits both physical
boundary events. Recovery counts describe crossings encountered by the
selected navigator. Use interval coverage to inspect a whole flight for
defects.

The volume scores are weighted track length in centimetres, weighted
collision count, weighted sampled-reaction count, a track-length
reaction-rate estimator, photon local deposition, and neutron heating. The neutron heating score adds
`weight * distance * Σ_H`, where `Σ_H` is the macroscopic ACE heating response
in MeV/cm; its sum is in MeV per source history and can be signed. The rate
score adds `weight * distance * Σ_mt`,
where `Σ_mt` is the evaluated macroscopic cross section in cm⁻¹ for the
selected reaction and target. It estimates reactions per source particle;
it is distinct from the count of sampled reaction events. For event and rate
scores, `reaction_mt == 0` includes all reactions. Each tally can filter by
particle type, incident energy, particle time, and material ID. Zero particle mask accepts
all types. Both energy bounds zero accept all energies; otherwise the interval
is `[energy_min, energy_max)`. Both time bounds zero accept all times;
otherwise the interval is `[time_min, time_max)` in seconds. Flight segments
are clipped to the time interval before spatial binning; collision events use
their arrival time. Material ID zero accepts all materials, `-1`
selects void, and a positive ID selects one material. `reaction_mt` applies
only to `ALEA_TALLY_REACTION_EVENT`, `ALEA_TALLY_REACTION_RATE`, and
`ALEA_TALLY_LOCAL_DEPOSITION`. Local deposition scores
`weight * local_energy_deposition` in MeV at photoatomic collisions, including
absorption and scattering. Collision, reaction-event, and local-deposition
tallies may filter the sampled target nuclide by
`nuclide_zaid` (`1000*Z+A`; zero accepts all targets). This distinguishes, for
example, Li-6 and Li-7 reactions in one material. Rate tallies apply the same
nuclide filter to the evaluated macroscopic cross section; they do not sample
a target. Heating tallies use the same target filter on the ACE heating
response and do not accept a reaction MT. If a selected prepared neutron
component has no heating data, a requested heating tally reports
`ALEA_ERR_NOT_FOUND` rather than silently scoring zero. The ACE heating
response is a neutron-only estimate. Its relationship to transported photon
deposition depends on how the ACE heating table was processed; do not add the
two scores as a total-heating estimate without checking that convention.

Volume scores use all terminal cells, all terminal universe IDs, or a
uniform Cartesian mesh in world coordinates. Cell bin order is geometry cell
index and `bin_ids` gives the corresponding cell IDs. Universe IDs are sorted
and repeated occurrences of a terminal universe contribute to one bin. Mesh
bins are half-open; the upper face is outside. The flat index is
`(z*ny + y)*nx + x`. Flight segments are clipped and divided at mesh faces,
including void segments. Collision, reaction, and local-deposition events
use their world position.

An optional energy axis can be set on any tally with `energy_edges` and
`energy_group_count`. Edges are strictly increasing, nonnegative MeV values;
the plan copies them when the tally is added. Group `g` accepts incident
energy in `[energy_edges[g], energy_edges[g+1])`. Values outside all groups
do not score. The result copies the edges and reports both
`spatial_bin_count` and total `bin_count`. Spatial bins are fastest:
`flat_index = energy_group * spatial_bin_count + spatial_bin`.
Without an energy axis, `energy_group_count` is zero and `bin_count` equals
`spatial_bin_count`. The ordinary `energy_min`/`energy_max` filter can also
be used as a prefilter on an energy-axis tally.

Each tally view contains `sum` and `sum_squared` for complete source-history
bin scores. All neutron and photon descendants of one source particle
contribute to the same history value before it is squared. For `N` histories,
the mean score per source particle is `sum/N`. The squared sums permit a sample variance and
standard error. Histories with no contribution to a bin contribute zero.

Photon track-length, collision, reaction-event, and local-deposition scores
are active for photon sources and neutron-induced photons. Reaction-rate and
ACE heating scores are currently neutron-only. Coupled runs need both neutron
and photon bindings; neutron-induced photon sampling also requires
`ALEA_NUC_CAP_PHOTON_PRODUCTION` in neutron preparation. A neutron-only
binding that encounters an emitted photon in material fails with
`ALEA_ERR_NOT_FOUND` at that history and position. Photon source histories
can use `alea_transport_run_fixed_source()`. The legacy per-cell path arrays
remain neutron-only; use tally plans for photon paths. Ancestor-universe
filters remain future work.
