# Effective binary-black-hole GRMHD

Build AthenaK with `-DPROBLEM=dynbbh` and run
`inputs/dyngr/effective_bbh.athinput`.  The problem generator supplies the boosted,
superposed Kerr–Schild metric of [Combi & Ressler](https://arxiv.org/abs/2403.13308)
through AthenaK's prescribed dynamic-ADM interface.  The default initializes a uniform
gas and an optional uniform magnetic field.  The optional `reference_fm_torus` initial
data maps a Fishbone--Moncrief reference torus into the instantaneous binary ADM metric;
it is useful circumbinary initial data, but is not an exact equilibrium of the
time-dependent binary spacetime.

The metric kernel is a clean implementation of the equations in the paper, not a copy of
the generated C in the public archive.  The reference trajectory workflow is the authors'
[AnalyticalBBH repository](https://gitlab.com/combi.luciano/analyticalbbh), inspected at
commit [`2ce68e3d`](https://gitlab.com/combi.luciano/analyticalbbh/-/commit/2ce68e3d49e8758b32efc8841d239354d8d619d6).
The older [Zenodo v1 archive](https://zenodo.org/records/10841021) should not be used as a
golden arbitrary-spin implementation; its generated source predates corrections present
in the current repository.

## Trajectories

`trajectory_mode=circular` is an analytic Newtonian circular orbit intended for smoke
tests.  An inspiral, merger transition, remnant spin, and kick compatible with the
reference workflow require `trajectory_mode=table`.  Generate the HDF5 trajectory with
the authors' current AnalyticalBBH/CBwaves workflow, then convert it:

```bash
python3 scripts/bbh_trajectory_h5_to_ascii.py trajectory.h5 trajectory.dat
```

The converter normalizes all dimensional columns by the initial total mass unless
`--mass-unit` is supplied.  Legacy files with missing spin datasets are rejected; use
`--assume-missing-spin-zero` only after confirming that the omitted components really are
zero.  Existing outputs are not overwritten unless `--force` is passed.  Conversion
creates `trajectory.dat.manifest.json` by default (or the path selected by
`--manifest`).  This deterministic sidecar records the input and output SHA-256 hashes,
schema, normalization, row/time coverage, endpoint masses, separation, velocities and
Kerr parameters, plus the maximum interior finite-difference velocity mismatch and its
zero-based data-row index.  One-sided endpoint differences are excluded for tables with
more than two rows and this scope is explicit in the manifest.  Use `--no-manifest` only
for a legacy workflow that cannot accept a sidecar.  Both artifacts are staged and
flushed before atomic renames; a validation or ordinary publication failure does not
leave a newly generated half-pair.

For a publication baseline, make velocity consistency and the expected equal-mass,
initially nonspinning symmetry contractual rather than advisory:

```bash
python3 scripts/bbh_trajectory_h5_to_ascii.py trajectory.h5 trajectory.dat \
  --strict-velocity-mismatch --velocity-tolerance 5e-2 \
  --validation-profile q1-nonspinning
```

The `q1-nonspinning` profile checks equal initial masses, a centered and stationary
initial center of mass, zero initial spins, and an unambiguous final remnant.  The final
row must either use two identical position/velocity/spin terms or make at least one term
massless.  `--validation-tolerance` controls these mixed absolute/relative checks in the
normalized output units.  This profile is intentionally opt-in: unequal-mass, spinning,
or kicked systems remain supported by the general converter and require their own
documented physical validation.

The ASCII schema is one row per time and 21 columns:

```text
t x1 y1 z1 x2 y2 z2 vx1 vy1 vz1 vx2 vy2 vz2
a1x a1y a1z a2x a2y a2z m1_full m2_full
```

Here `aAi=SAi/MA` has dimensions of length.  Its components are expressed in the
instantaneous moving-hole spatial axes used by the paper; this implementation chooses
those axes parallel to the global axes before each pure boost.  The table must cover the
full simulation interval plus `metric_fd_step` on both ends.  AthenaK uses cubic Hermite
interpolation for each position/velocity pair and linear interpolation for masses and
spin components once per RK substage; it never extrapolates.
`trajectory_time_offset` maps simulation time zero into the table as
`t_table=t_simulation+trajectory_time_offset`.  Individual component masses may reach
zero after merger, but their sum must remain positive.  The converter checks dimensions,
finiteness, mass signs, subluminal velocities, and consistency between reported velocity
and finite-difference `dx/dt`, but cannot certify the physical consistency of a merger
fit.  Inspect the mass split, remnant velocity, and both spin vectors, especially for
unequal-mass runs.  On input, AthenaK additionally uses the quadratic Bézier control
vectors of every Hermite interval as a conservative, rigorous subluminal-speed
certificate; a badly undersampled position/velocity pair is rejected before evolution.

The direct two-term SKS superposition is not guaranteed to retain Lorentz signature when
two distinct terms overlap strongly.  AthenaK therefore checks representative points at
every table interval used by the run, and retains exact per-cell ADM checks.  A table must
start its smooth inspiral-to-remnant transition before this check fails; a pre-merger-only
table cannot simply be evolved through close approach.  The circular mode is deliberately
rejected at unsafe small separations.  This dense host-side scan is a one-time startup
cost; expect large trajectory tables with tens of thousands of rows to take tens of
seconds to validate on one CPU rank.  A successful scan prints its interval, number of
spatial samples, minimum lapse squared, and minimum spatial-metric LDL pivot as a compact
signature certificate.

AthenaK fingerprints the trajectory's complete byte content on every MPI rank.  A fresh
checkpoint stores that fingerprint together with the trajectory time offset, metric
finite-difference step, mass scales, and regularization parameters.  Restart is allowed
from a relocated byte-identical table, but fails closed if any locked content or metric
parameter changes.  Legacy checkpoints without this contract must be restarted with the
older executable and rewritten by the current code; they are not silently accepted.

The generated reference C hides a negative lapse squared with an absolute value.  This
implementation does not do that, because it would no longer be the ADM decomposition of
the supplied four-metric.  Instead, each subextremal term is smoothly tapered only inside
its Kerr `r_+` surface and geometrically excised; the exact paper metric is unchanged in
the causal exterior.  `spin_buffer1/2` and `singularity_floor` provide an auxiliary ring
cutoff for superextremal half-mass terms during the canonical remnant interpolation.
`singularity_floor` is dimensionless and relative to each component mass (the legacy
`cutoff_floor` alias has the same revised meaning), and each
`spin_buffer+singularity_floor` sum must not exceed one.

## Required integration settings

- Use `<adm> dynamic=true` and an `<mhd>` block.  AthenaK does not support `<adm>+<hydro>`.
- Excision is required; use `<coord> excise=true` and `excision_scheme=lapse`.
- Only RK1, RK2, and RK3 are enabled for this time-dependent prescribed metric.
- With AMR, use `nghost=4` (or another supported even value) and
  `<mesh_refinement> prolong_primitives=false`.  The example keeps `nghost=3` because AMR
  is disabled by default.
- Radiation and Kerr-specific derived outputs such as `mhd_jcon` are not supported by
  this setup because those paths still assume a single stationary Kerr metric.

## Reference circumbinary torus initial data

Set `initial_data=reference_fm_torus` to construct a constant-angular-momentum
Fishbone--Moncrief torus using a stationary reference potential and then normalize its
four-velocity in the actual effective-BBH ADM fields at simulation time zero.  The
construction is therefore a controlled, reproducible initial condition, not a claim of
hydrostatic equilibrium in a nonstationary, nonaxisymmetric spacetime.  Its initial
transient and dependence on the reference potential must be included in a scientific
error budget.

The compact reference setup uses:

```text
initial_data           = reference_fm_torus
torus_reference_mass   = 1
torus_reference_center1 = 0
torus_reference_center2 = 0
torus_reference_center3 = 0
torus_reference_velocity1 = 0
torus_reference_velocity2 = 0
torus_reference_velocity3 = 0
torus_r_edge           = 18
torus_r_peak           = 29
torus_rho_max          = 1
torus_rho_min          = 1e-5
torus_rho_pow          = -1.5
torus_pgas_min         = 3.333333333333e-8
torus_pgas_pow         = -2.5
torus_rho_atm          = 1e-10
torus_temp_atm         = 3.333333333333e-13
torus_pert_amp         = 0.02
torus_seed             = 1
torus_magnetic_field   = single_loop
torus_potential_cutoff = 0.2
torus_mag_norm         = density_weighted_beta
torus_mag_target       = 100
torus_min_grid_peak_fraction = 0.9
torus_min_magnetic_cells = 64
torus_require_full_domain = true
```

The binary, `r_edge=18M`, `r_peak=29M`, single-loop field, and density-weighted
`beta=100` follow the compact disk experiment in
[Combi & Ressler (2024), section V](https://arxiv.org/pdf/2403.13308#page=11).
That paper does not specify the atmosphere or perturbation for this experiment.  The
power-law background, vector-potential cutoff, and two-percent pressure perturbation used
here instead follow the independently documented
[AthenaK magnetized-disk test](https://arxiv.org/html/2409.10384#S4.SS6); this mixed
provenance must be stated rather than described as an exact reproduction.  For the
Valencia solver, set both `torus_temp_atm` and
`mhd/tfloor=3.333333333333e-13`; these are temperature floors, not the HARM-like pressure
floor.  The atmosphere pressure is
`max(torus_pgas_min*(r/M_ref)^torus_pgas_pow, rho_background*torus_temp_atm)`.

`torus_rho_min*(r/M_ref)^torus_rho_pow` and
`torus_pgas_min*(r/M_ref)^torus_pgas_pow` define the radial atmosphere profile.
`torus_rho_atm` is the absolute density lower bound and `torus_temp_atm` is the absolute
temperature lower bound.  The
EOS floors must not exceed them.  Only `mhd/eos=ideal` and `mhd/dyn_eos=ideal` are
currently accepted, so the Gamma-law thermodynamics and internal-energy normalization
cannot be silently applied to another EOS.  `torus_seed` makes the pressure perturbation
reproducible across restarts and MPI layouts.

`torus_reference_mass`, `torus_reference_center{1,2,3}`, and
`torus_reference_velocity{1,2,3}` define the stationary Schwarzschild reference potential
and its initial coordinate frame.  If omitted, they are inferred from the mass-scaled,
mass-weighted trajectory state at the run's initial time.  The translational velocity is
added before normalizing the four-velocity in the actual BBH ADM metric; this is a useful
general initial frame, not an exact Lorentz-boosted equilibrium.  `torus_r_edge` and
`torus_r_peak` are absolute code-coordinate lengths.  If omitted they default to
`18*M_ref` and `29*M_ref`; explicitly supplied values must be scaled by the user when
changing the reference mass.  Keep the approximate reference translation small; input is
rejected unless its Euclidean coordinate speed is below one, and every torus cell must
still pass the actual-metric timelike check.

`torus_magnetic_field=none` gives a hydrodynamic reference case.  `single_loop` constructs
a cell-edge vector potential from density above `torus_potential_cutoff`, then takes its
discrete constrained-transport curl.  This is the supported path for preserving
divergence at static- and adaptive-refinement interfaces; do not initialize cell-centered
magnetic components independently.

The magnetic normalization choices are:

- `density_weighted_beta`: ratio
  `sum(rho*P*sqrt(det(gamma_ij))*dV)/sum(rho*b^2/2*sqrt(det(gamma_ij))*dV)` over
  the analytic torus;
- `peak_beta`: ratio based on the separately measured pressure and magnetic-pressure
  extrema;
- `integrated_pressure`: volume-integrated gas pressure divided by volume-integrated
  magnetic pressure;
- `integrated_internal_energy`: volume-integrated internal energy divided by
  volume-integrated magnetic pressure.

The three sum-based choices form compensated double-precision sums within each
MeshBlock, gather the block contributions in global-GID order, and compute and broadcast
one field scale from rank zero.  This keeps fresh initial data invariant when the same
mesh and homogeneous platform are repartitioned across MPI ranks.  It is not a promise of
bitwise identity across different CPU/GPU architectures or compiler math modes.

The paper says density-averaged beta but does not publish its exact averaging formula.
`density_weighted_beta` above is therefore AthenaK's explicit reproducible convention,
not a claim that the private paper implementation is algebraically identical.  The
meaning of `torus_mag_target` follows the selected normalization.  Values from different
choices are not interchangeable, so record the choice, unnormalized ratio, target, and
applied field scale printed at full `Real` precision during initialization in run metadata.

Initialization fails if the resolved density peak is below
`torus_min_grid_peak_fraction*torus_rho_max`, or if fewer than
`torus_min_magnetic_cells` active cells support the magnetic loop.  With
`torus_require_full_domain=true`, the analytic outer equatorial radius must fit inside
every domain direction; setting it false is an explicit opt-out for deliberately
truncated software tests, not a production recommendation.

Two inputs deliberately separate software coverage from production planning:

- `effective_bbh_torus_smoke.athinput` uses a `160M`-wide root domain with one static
  refinement box.  Its `dx=1.25M` inner spacing only makes the `r_edge=18M`, `r_peak=29M`
  torus visible; it is not adequate for MRI, horizon, flux, turbulence, or accretion
  measurements.
- `effective_bbh_torus_production_template.athinput` records the equal-mass, zero-spin,
  separation-`20M`, Gamma-`4/3`, RK2/CFL-`0.3`, HLLE/WENO-Z reference setup on a
  `[-1000M,1000M]^3` domain.  It intentionally contains a missing trajectory, a `32^3`
  unrefined resource guard, and a two-cycle limit, so it is not directly runnable as a
  production calculation.

The executable campaign assets are `effective_bbh_4pn_campaign.json` and
`generate_effective_bbh_4pn_campaign.py`.  They define a common
`[-1024M,1024M]^3`, `128^3` root mesh and the three exact dyadic targets `M/32`,
`M/64`, and `M/128`.  The generator validates the trajectory and provenance, pre-seeds
the complete initial hierarchy, and refuses GPU-memory or scratch-storage declarations
below the audited gate.  Generated files remain qualification candidates until their
short-run topology, memory, restart, and diagnostic gates pass.

## Moving local binary output

Binary mesh output can follow problem-defined BBH centers while global three-dimensional
dumps remain sparse.  `dynbbh` provides `bh1`, `bh2`, and the instantaneous mass-weighted
`bbh_com`.  For example, this writes an equatorial `80M`-wide COM window at every
synchronized root cycle:

```text
<output7>
file_type = bin
variable = mhd_w_bcc
id = bbh_local_w
dcycle = 1
region_center = bbh_com
region_half_width = 40
region_slice_axis = 3
region_slice_offset = 0
ghost_zones = false
```

`region_half_width{1,2,3}` can override the scalar width.  `region_slice_axis=1,2,3`
writes the cell plane through the moving center plus `region_slice_offset`; zero retains
the three-dimensional local cube.  A moving region cannot be combined with fixed
`slice_x*` parameters.  Selection is at whole-MeshBlock granularity, so the physical box
is padded by at most one block per side.  The binary header retains the static selection
contract, while each record contains its actual AMR logical location and coordinates;
pair it with `.user.hst` or the certified trajectory for the exact center at each time.

Moving-hole shells can be specified independently with
`refinement_radius_level_1` through the configured finest physical level.  If any one is
present, every level must be listed, values must be positive and non-increasing, and
adding a finer convergence level no longer enlarges the outer shells.  The legacy
`refinement_radius*refinement_radius_ratio^n` construction is used only when none are
listed.  `refinement_horizon_factor` imposes a physical lower bound from the instantaneous
boosted Kerr horizon at every level; it is not geometrically amplified toward the root.
After the two terms become one canonical remnant, the guard follows its combined mass and
spin.  `refinement_floor_radius` and `refinement_floor_level` union a persistent central
disk/cavity sphere with the moving-hole criterion.

For `amr_condition=track`, set `<problem>/refinement_lookahead_samples` to 3
(the default) or 5. Both modes include the endpoints of the reachable next root
step. For a lookahead of duration H, the tracker adds half the interval between
samples to each refinement and retention radius. Five samples over 4.8 M give
times 0, 1.2, 2.4, 3.6 and 4.8 M relative to the current time and a 0.6 M
margin. This setting only controls moving-mesh tracking. The metric continues
to use the trajectory at each RK substage. Recheck the initial mesh with
`scripts/audit_bbh_amr_preseed.py` when changing this setting or the root step.

The four-rank benchmark `effective_bbh_4pn_128_five_sample.athinput` uses a
128³ root grid on each axis from −1024 M to 1024 M, with a 31 M tracking
radius at L6 (M/4 cells) and M/32 cells at L9. Supply the external table
listed in its header. To audit the initial mesh produced by `athena -m`, use
`--window-start 0 --ranks 4`. The first regrid at 4.8 M prepares the second
window. This two-step timing input writes histories and event counts only.

Adaptive refinement can add at most one level per root regrid.  A scientific run must
therefore include `<refined_region...>` seeds at the initial hole positions and for the
central floor so the torus and constrained-transport field are initialized on the final
hierarchy.  Allowing the tree to grow during the first several coarse steps changes the
initial-value problem and invalidates a clean L/M/H convergence comparison.  Merely
resolving the horizons still does not resolve the MRI or justify a magnetic-structure
claim.

Before a paper run, replace the placeholder with a provenance-recorded PN-to-remnant
trajectory, test `metric_fd_step`, add validated moving-hole accretion and magnetic-flux
diagnostics, address horizon-following fluid/magnetic forcing, and demonstrate spatial,
temporal, floor/excision, trajectory, and initial-transient convergence.

### BBH history diagnostics

Set `<problem> user_hist=true` to write a separate `.user.hst` at every enabled history
output.  `history_inner_radius` defines a coordinate sphere about the instantaneous
mass-weighted binary center.  The 20 columns are the two three-dimensional positions,
separation, orbital angular-frequency magnitude, the two trajectory mass terms,
outside-excision `baryon_m`, proper-volume `rho_prp`, `pgas_prp`, and `emag_prp`, the
numerators `lor_D` and `sigma_D` for conserved-rest-mass-weighted means, coordinate
`angmom_z`, `inner_D`, and the outside-excision maxima `rho_max` and `sigma_max`.
The magnetic invariant uses the ADM spatial metric and undensitizes AthenaK's stored
`bcc=sqrt(det(gamma)) B^i` before contraction.

All of these are evaluated only at synchronized root endpoints.  With strict level
subcycling, a history block configured by physical `dt` cannot write during a fine-level
half step.  Production inputs therefore use `dcycle=1` explicitly.  The campaign also
writes `file_type=log` every root cycle; this is the authoritative interval record for
density/energy/temperature floors, velocity ceilings, C2P failures and iteration maxima,
and FOFC events.
DynGRMHD event totals use physical active zones of leaf MeshBlocks only.  Ghost-zone C2P
and FOFC work still runs but is not counted, making the log independent of ghost width,
MeshBlock/MPI decomposition, and restart cache hydration; excision-floor cells that skip
the normal solver are also absent from `c2p_calls`.  Restart event format v2 carries this
definition.  Legacy v1 pending totals included ghost zones and require an explicit
one-time `allow_legacy_ghost_event_counters=true` migration, which discards the
incompatible accumulator rather than mixing definitions.

### Strict 2:1 level subcycling

Set `<time> subcycling=level` to advance every physical refinement level with exactly
twice as many steps as its parent.  The recursive driver time-interpolates coarse boundary
data, accumulates conserved-variable flux registers, and applies a constrained-transport
EMF reflux-curl whenever a child catches its parent.  Regridding, diagnostics, output, and
restart are permitted only at synchronized root-level endpoints.

Level subcycling shares the MHD stage workspace across levels by default. Each rank
allocates one row per block on its largest local level for the face fluxes, electric
fields and FOFC trial states. After each synchronized regrid the rank rebuilds its row
map and grows the workspace if necessary. The allocation retains its high-water mark.
The rank-zero log reports its row count at allocation and growth. Other ranks may have
different counts.

The RK state, boundary buffers, time-integrated flux and EMF registers and diagnostics
keep their original block IDs. The restart layout and the hard limit
`mesh_refinement/max_nmb_per_rank` are unchanged. For an allocation comparison, add
`level_scratch = false` to the `<time>` input block. As with other AthenaK parameters,
command-line overrides require the key to exist in the input or restart header.
Older level-subcycling checkpoints without the key use the compact workspace.
To test full storage on such a checkpoint, pass both `-r checkpoint.rst` and
`-i override.athinput`, with the following contents in the override file, and
use a separate output directory for each run.

```ini
<time>
level_scratch = false
<par_end>
```

Use a single executable for paired allocation tests. CUDA builds of different
source revisions can differ numerically even when the option is off. Compare
restart topology and binary payloads separately from the parameter text.
The global-timestep path always uses full storage.

With `time/subcycling = level`, MHD also enables `time/sparse_buffers` by
default, independently of `time/level_scratch`. Ghost and flux messages use
the size required by each actual neighbor. Local transfers write directly to
the receiving block. Separate pools retain integrated fluxes and EMFs across
child steps, with outbound registers only for remote coarse neighbors.
Synchronized regrids rebuild the message offsets after the new neighbors are
known. Each pool keeps its largest allocation so far. Memory use therefore
depends on the mesh topology and rank partition as well as the block count.

When a pool grows, rank 0 prints the allocated and dense reference byte counts
as `allocated/dense` for variables, transient flux messages and registers.
Add the separate device offset bytes to the allocated counts. Use the latest
line for each of CC and FC. These figures exclude other solver allocations and
the CUDA context.

For a comparison using the original boundary layout with compact level scratch,
pass the following override file with `-i` alongside `-r checkpoint.rst`.

```ini
<time>
level_scratch = true
sparse_buffers = false
<par_end>
```

The validated path supports multilevel static SMR and synchronized moving AMR, including
weighted load balancing over multiple MPI ranks.  Shared restart files may be resumed with
a different rank count.  Per-rank restart files record their writer partition, AMR
derefinement counters, and a 128-bit checkpoint identity, and therefore require the same
rank layout.  `inputs/dyngr/effective_bbh_smr3_smoke.athinput` exercises three physical
levels; `inputs/dyngr/effective_bbh_amr_subcycle_smoke.athinput` creates, moves, and removes
three-level refinement regions around the holes.

The regression suite also moves and fully de-refines a 3D magnetic octet on cells with a
`1:2:2` aspect ratio.  It checks divergence- and curl-preserving Toth-Roe face-flux
prolongation, same-rank and MPI de-refinement, and a three-to-two-rank restart at every
synchronized root cycle.

The implementation remains deliberately fail-fast outside its validated physics envelope:
one MeshBlockPack per MPI rank, RK2, single-fluid MHD+CT with a prescribed dynamic ADM
metric whose callback honors the pack's published active-MeshBlock list,
conserved-variable prolongation, and no radiation, particles, Z4c, diffusion, built-in
source terms, turbulence, shearing-box, orbital-advection, or full-mesh user
boundary/source modules.  `mhd_jcon` output is also unavailable because it is not
time-consistent on intermediate levels and assumes a single Kerr metric.  Use
`subcycling=none` for the historical global-timestep path.

Reducing the number of MeshBlock updates does not guarantee a GPU wall-clock speedup on a
small mesh: level-local kernel launches and synchronization can dominate when individual
levels underfill the device.  Benchmark with the intended block count and MPI layout.  The
smoke inputs are far too coarse for scientific horizon or magnetic-structure measurements.

The implementation uses second-order centered spacetime derivatives to construct
`K_ij`.  Test `metric_fd_step` at `h/2`, `h`, and `2h`; making it arbitrarily small can
increase floating-point and table-interpolation error.  The metric is an approximation
suitable for low-self-gravity gas dynamics, not a replacement for numerical relativity or
an accurate gravitational-wave model.

The example's `48^3` root grid has `dx=1` and does not resolve either horizon for
scientific work.  It is a CPU integration test.  Enabling the included tracking criterion
requires changing `refinement=adaptive`, switching to an even ghost-zone count, and then
performing resolution convergence.

The excision path combines AthenaK's lapse mask with a conservative geometric mask around
the compact metric-regularization regions and uses atmosphere recovery.  It does not yet
implement the horizon-following fluid forcing used to suppress magnetic leakage in long,
strongly magnetized production runs; see the time-dependent GRMHD treatment of
[Ressler et al.](https://arxiv.org/abs/2404.02193).  Such runs need resolution and
excision-convergence tests before scientific use.

## Related applications

The published applications motivating this setup are
[Ressler et al. 2025](https://arxiv.org/abs/2410.10944) (inspiral-only Athena++),
[Fedrigo et al. 2026](https://arxiv.org/abs/2603.00224) (GIZMO GRHD, without magnetic
fields), and [Jiang et al. 2026](https://arxiv.org/abs/2603.10792) (AthenaK with a separate
PN setup).  They establish useful physical and numerical targets, but do not provide a
drop-in AthenaK production input and implementation for this repository.  Reproducing
their scientific runs therefore also requires their initial conditions, refinement
strategy, diagnostics, and a large-resource convergence campaign.
