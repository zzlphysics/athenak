# B2 circular binary in a magnetized wind

Use a double precision MPI build with `-DPROBLEM=dynbbh`. The binary follows a
prescribed circular orbit in the superposed black hole metric. The gas does not
modify the orbit. The runs measure the response to an imposed wind at fixed
separation. There is no radiation reaction, inspiral, merger or horizon finder.

## Generate the initial mesh

Run from the repository root. The template contains placeholders. Generate a
new input for each binary separation and resolution so that its initial AMR
tree covers the moving targets from the first substep.

```sh
python3 scripts/generate_bbh_wind.py --separation 25 --steps 3 a25.athinput
python3 scripts/generate_bbh_wind.py --separation 100 --steps 3 a100.athinput
python3 scripts/generate_bbh_wind.py --separation 25 --finest 8 --steps 3 --no-checkpoints pilot.athinput
```

The default is a three-root-step test. For an evolution to a specified physical
time, override both `time/nlim=-1` and `time/tlim=10000` on the solver command
line. For segmented production, use an absolute cycle limit and a common final
time. Restart with `-r` and increase the absolute cycle limit. Keep the initial
input and the program revision with the run. The trajectory restart contract
also checks the BHL wind state. A torus checkpoint cannot initialize this wind.

On cn01 use four MPI ranks and set `KOKKOS_DEVICE_ID` from
`OMPI_COMM_WORLD_LOCAL_RANK` in a per-rank wrapper. The tested build disables
`Kokkos_ENABLE_IMPL_CUDA_MALLOC_ASYNC`. Use CUDA-aware Open MPI 4.1.8,
`UCX_TLS=sm,self,cuda_copy,cuda_ipc` and `mpirun --mca pml ucx` on this single
node. Put the MPI temporary directory under a private job directory on
`/scratch`. Use a separate absolute project directory for each case.
Run `-m -i INPUT` on the same four ranks first.

| Separation | Finest spacing | Initial leaves | Per rank | First root step, block updates |
|---|---|---:|---:|---:|
| 25 M | M/32 | 15,632 | 3,908 | 1,931,072 |
| 100 M | M/32 | 17,228 | 4,307 | 1,902,272 |
| 25 M | M/16 | 13,952 | 3,488 | 1,009,472 |

The cube extends from −1024 M to +1024 M along each axis. A 128³ root mesh,
16³ cells per block and four ghost cells give spacing 16 M at L0. L1 to L9
track each component with radii 210, 210, 210, 32, 32, 24, 8, 4 and 1.6 M.
A central sphere of radius 64 M always reaches at least L5. Five samples
span a root step of at most 4.8 M, with up to 0.6 M of extra causal padding.
The nominal L9 step is 0.009375 M. The pilot stops at L8, giving 0.01875 M.
The logical limit of 6144 leaves per rank does not guarantee that many leaves
fit in memory. Field capacity grows as needed. Track the high water mark
along with the largest active level and communication buffers.

## Physical conventions

Set total mass, G and c to one. Both components have mass 0.5 and zero spin.
At phase zero the first is on +x and moves toward +y. The orbit is in xy
with angular frequency a^(-3/2). The periods are 785.398 M and 6283.185 M.
The initial state fills the domain. At the low x face, the fine state and
restricted donor each receive an inflow on the active level. CT evolves the
normal field at the physical face. The other five faces use outflow.

For upstream density 1, speed 0.10 along +x, sound speed 0.05, gamma 5/3
and comoving beta 100 the asymptotic state is

```text
p/rho = cs^2 / (gamma * (1 - cs^2/(gamma-1))) = 0.00150564617
W vx = 0.100503782
sqrt(det spatial metric) B^z at infinity = W sqrt(2 p/beta) = 0.00551517
```

The input uses `wind_speed`, `wind_sound_speed`, `wind_beta` and `rho0`.
These determine pressure, velocity and magnetic field in BHL mode. The
uniform quantities are the stored primitive components and densitized field.
The local beta in the curved interior varies. The initial gas is out of
equilibrium. The nominal capture scale 2/(v²+cs²) is 160 M and its advection
time is 1600 M. A parcel injected at the boundary takes about 10240 M to
reach the center at the unperturbed speed. Inspect successive orbital means
and repeat the fit with later start times before identifying a stationary
response. A fixed separation of 25 M has component orbital speed 0.1 and
a/160 = 0.15625. At 100 M these numbers are 0.05 and 0.625.

## Output and restart policy

All output samples are synchronized after regridding. The cycle intervals
below are exact. Physical intervals assume the root step stays at 4.8 M.
A fresh run also writes an initial snapshot. Finalization can add off-cadence
outputs. A restart skips the initial output.

| File | 25 M cycles | 100 M cycles | Nominal spacing in M for 25 / 100 |
|---|---:|---:|---:|
| `*.user.hst`, `*.mhd.hst`, event `*.log` | 1 | 1 | 4.8 / 4.8 |
| xy at z=0 | 4 | 16 | 19.2 / 76.8 |
| xz at y=0 | 8 | 32 | 38.4 / 153.6 |
| 3D volume | 40 | 160 | 192 / 768 |
| FP64 restart | 160 | 160 | 768 / 768 |

The plane files select the layer containing zero, with half-open block
ownership. The binary files contain FP32 rest density, three Wv components,
pressure, three densitized cell-centered magnetic components and temperature.
A leaf record takes 147544 bytes for a volume or 9304 bytes for a plane, plus
one parameter header per file. The restart includes ghost cells, conserved
state, staggered CT fields, ADM arrays and AMR metadata. One block uses
2778624 bytes of field data. The full precision history and restart serve
different purposes. Output volumes alone cannot resume the solver.

For a single 10000 M segment, 2084 steps including a clipped final step give
522 xy, 262 xz and 54 full volumes at 25 M, or 132, 67 and 15 at 100 M.
Both cases would generate 15 checkpoints. Geometric forecasts at M/32 give
about 129 GiB and 40 GiB respectively for the plane and volume archives,
and roughly 760 and 750 GiB including all restarts. Budget about 260 and
185 GiB respectively for the complete science snapshots and three concurrent
checkpoints, plus margin for additional segment boundaries, logs and
postprocessing. Retain two verified checkpoints and allow room for a new
one while it writes. The solver keeps all files. There is no automatic
pruning. Verify a new checkpoint and its restart before archiving older
ones. End segments on multiples of 160 whenever wall time permits.

## Diagnostics

Each component has 128 by 256 equal-solid-angle quadrature samples on its
boosted coordinate surface r_KS = 2 m_i. Its world tube moves and changes
orientation. These surfaces approximate individual horizons in a prescribed
metric. The sampling resolution is set by the even integer `wind_nmu`, with
twice as many azimuths. Compare resolutions and quadrature counts when
using the results quantitatively.

| History field with suffix 1 or 2 | Definition |
|---|---|
| `mdot` | Inward rest-mass flux through the moving surface |
| `flux` | Half the integral of the absolute normal magnetic flux |
| `net`, `north` | Signed outward flux through the full surface and its +z hemisphere |
| `pem` | Outward electromagnetic energy flux using coordinate time |
| `edot` | Inward total energy flux including rest mass |
| `ldot` | Inward z angular momentum flux about the instantaneous component center |
| `phi` | sqrt(4 pi) flux / (m_i sqrt(abs(mdot))), set to zero when mdot is zero |

Interpret phi jointly with the sign and magnitude of mdot. Coordinate energy
and angular momentum depend on the prescribed time-dependent metric.
The remaining columns are unwrapped orbital phase in radians, separation,
maximum absolute cell divergence of the densitized CT field, and the maximum
relative inlet ghost error in density, pressure, Wvx and densitized Bz.
Review the event log for recovery failures, floors, corrections and FOFC.

```sh
python3 vis/python/analyze_bbh_wind.py bhl_a25.user.hst folded --start 3200 --bins 32
python3 vis/python/analyze_bbh_wind.py bin/bhl_a25.volume.00001.bin field --seeds 16 --cells 256
```

The history command requires a monotonic series and produces JSON with bin
counts, means, sums and component asymmetries. It fits the fundamental and
second harmonic together only when the selected interval spans at least
two periods and covers every phase bin. Compare disjoint orbit ranges.
The example start time is a sensitivity test.

The volume command memory maps a complete unsliced cube and writes JSON and
NPZ. It traces field lines out from each component, interpolates locally on
each leaf and stops after twice the separation or when a surface is hit.
Repeat with `--step-fraction 0.225` and more seeds. A connection is a
candidate in one snapshot. Test persistence and resolution dependence before
attributing changes to reconnection. The equatorial compression, curl and
in-plane coherence length are coordinate proxies. The sparse 3D cadence
cannot resolve short-lived reconnection events. Use the history for phase
timing and rerun selected windows with faster output when needed.

## Matching B2 and H0 at a = 25 M

Use the same DynGRMHD binary for both initial states. The optional
`problem/wind_zero_field = true` sets the initial field and the fine and coarse
inlet fields to zero. It ignores `wind_beta`. The gas pressure, density, velocity
and orbital motion are unchanged. The restart contract includes the actual
field. Start H0 from its initial data. Changing a B2 checkpoint to H0 is
rejected. For H0 the inlet field error is absolute and each root history checks
all six CT faces of every active cell for exact zero.

```sh
python3 scripts/generate_bbh_wind.py --separation 25 --finest 8 --steps 4 --transport b2.in
python3 scripts/generate_bbh_wind.py --separation 25 --finest 8 --steps 4 --transport --zero-field h0.in
```

The generated examples retain the generator's normal numbered output blocks.
To continue the original pilot with its existing eight field/history blocks
and ninth restart block, use the overlay on the first restart. It sets
`wind_transport=true` and adds the L5 histories, without extra volume output. Retain
`output1/dcycle=1`. Use a separate directory per segment. The following are
arguments for the solver launched through the site's normal MPI wrapper.

```sh
-r /path/to/bhl_a25.00005.rst -i inputs/dyngr/bbh_bhl_transport.athinput -d /path/to/new_segment time/nlim=804 time/tlim=4608
```

For a short quadrature check add `problem/wind_double_order=true`. This
repeats *all* surfaces at twice the linear quadrature resolution at each root
sample. The AMR hierarchy stays fixed between these two measurements.
The default is one order. The overlay shares output10 with the other
substep example, so combine the desired output blocks only once.

## Synchronized transport data

The three TSV files use one header each. The two root tables include the
cycle, physical time in total mass units, and unwrapped phase from +x. Sampling follows the
root history after regridding. The separate `.bh.hst` measures the two inner
surfaces at every L5 endpoint (32 per root step).

| File | Contents at each synchronized time |
|---|---|
| `*.bhl.tsv` | For each order, seven comoving spheres per hole at 1, 1.25, 1.5, 2, 4, 8 and 10 M, two fixed barycentric spheres at 32 and 64 M, and planes x = 80, 120, 160 M with y and z in [−20,20] M |
| `*.inner.tsv` | Six rows per L5 time, one per hole and exterior radius 1.25, 1.5, 2 M, sampled at the base angular order. Includes every root endpoint. |
| `*.wake.tsv` | Maximum absolute densitized CT face field on the whole active mesh, covered coordinate volume and cell-volume-weighted moments in 80 ≤ x ≤ 160 M, −20 ≤ y,z ≤ 20 M |

* In the surface file `r` is the rest-frame radius or the plane's x coordinate.
  Spheres use `nmu` by `2*nmu` equal solid-angle samples. Planes use
  `nmu` by `nmu` midpoint samples. `nq` must equal the expected number.
  Each point belongs to one half-open leaf. Interpolation uses its synchronized
  ghost cells. `area` is coordinate area.
* The directed element is N = (−v_surface · dS, dS). The moving ellipsoid
  includes the rotation of the Lorentz contraction axis. On a sphere
  `mdot` = −∫α√γ ρ u^μ N_μ. On a plane the positive direction is +x.
  `positive` and `negative` are both nonnegative, and their difference
  equals `mdot`. Negative plane flow only measures gas crossing toward −x.
* The flux, net, north, pem, edot and ldot conventions follow the history
  table with dS outward or +x, north denoting z > 0. On a plane use half
  the unsigned magnetic flux for consistency with spheres. `em_n` and
  `em_y` integrate α√γ N_μ T_EM^μ_j projected along the coordinate unit
  normal and +y. They measure momentum transport through a chosen surface.
  A net force on the binary would require other terms.
* Surface `pb` = b²/2, `lnK` = ln(p) − Γ ln(ρ), and `rho` are coordinate
  area means. Suffixes `_y` and `_z` denote signed half differences integrated
  with sign(y) or sign(z) and divided by the full area or volume. These moments
  apply only to planes and the wake box. Divide by the unsigned
  mean to obtain (plus − minus)/(plus + minus) only for nonzero denominators.
  In the wake file `y_pb` is the first moment ⟨y b²/2⟩.
* For spheres `mask_weight` is the area mean of the interpolation weights
  assigned to cells in `excision_floor`. `mask_area` is the area fraction
  with any positive weight there. The `buffer_*` columns give the corresponding
  numbers for `excision_flux`, the low-order flux buffer. These columns are zero
  placeholders for planes. The 1 M legacy series samples the geometric excision
  boundary. Report its mask fractions with the flux. An angular convergence
  check cannot remove interpolation bias at that boundary.
* `shell_mass` is the rest mass between the current sphere and the previous
  smaller one. The 32 M row excludes both moving 10 M interiors. The 64 M
  row excludes the 32 M interior. The 1 M and plane rows use zero as a
  placeholder. Each active leaf cell contributes its conserved D = √γ ρ W
  times its intersected coordinate volume. Cut cells use 8 × 8 midpoint
  samples in x,y and exact clipping of each z column. Wake cells use exact
  box overlap. No covered parent or ghost cell contributes to a volume.

## Acceptance and phase analysis

```sh
python3 scripts/check_bbh_transport.py B2_segment1 B2_segment2 --intervals budget.csv > b2.json
python3 scripts/check_bbh_transport.py H0_segment1 H0_segment2 --zero-field > h0.json
python3 scripts/check_bbh_transport.py B2_segment1 B2_segment2 --compare-h0 H0_segment1 H0_segment2 > pair.json
python3 vis/python/check_bbh_wind_volumes.py --eager --output archived.csv /path/to/bin/bhl_a25.volume.*.bin
python3 vis/python/check_bbh_wind_volumes.py --eager --inner-only --output exterior.csv /path/to/bin/bhl_a25.volume.*.bin
```

The checker expects consecutive root cycles, the +0.008 orbit with zero
phase offset, and the same sampling orders in each submitted segment. It
checks shapes, ownership counts, timestamps, the inherited component history
and, when present, the L5 history. It rejects overlapping restarts. Use the
old pilot as a separate reference. The independent archive calculation
reconstructs the analytic metric on the surface from the circular orbit,
interpolates float32 values using neighboring active leaves where needed,
and reads at most one complete snapshot into memory with `--eager`.

For each shell the CSV gives dM/dt, F_outer − ΣF_inner, their signed
difference, and the mean gross crossing rate of the two boundaries.
Actual output timestamps enter the trapezoidal integral. The four innermost surfaces per hole
use the full L5 series if available. The first budget interval requires
two root samples. The residual includes finite-volume transport and
regridding errors, floors or other state adjustments, surface interpolation,
cut-cell approximation and finite time sampling. Event counts in the log
do not give a signed injected mass. Keep those effects in the residual.

A and B cover [5P,9P) and [9P,13P) with P = 2π/0.008. Partial windows
are omitted. Fit a constant, linear drift, cosine and sine at Ω and 2Ω.
For C = cosine coefficient + i sine coefficient, report the individual
coefficients, |ΣC|/Σ|C|, the peak modulo the harmonic period and
S168 = Re[ΣC₂ exp(−2i × 168°)] / mean total accretion. Compare B2 − H0
only on matching windows. Inspect the per-orbit phases, the higher-harmonic
and L8 grid fits, and the 2Ω residual relative to mean 2 M inflow.
The comparison uses 2 M as the independently sampled exterior reference.
Retain the legacy 1 M result and check agreement between 1.25, 1.5 and 2 M.
If the 2 M surface overlaps either mask, `unmasked_2M` is false and the
checker withholds the windows. The paired comparison also retains the
projection difference at each available radius. The sum of exterior shell residuals runs from
2 M to 64 M. Inner shells have their own residuals.
A positive lag in the residual curves means the listed quantity leads
the 2 M inflow. The code uses raw magnetic flux for this test.
A maximum in a lag scan is exploratory. Assess persistence on an independent
window and repeat a matched phase interval at another spatial resolution
before interpreting a magnetic effect.

For a local regression build set `ATHENA_SERIAL_TEST_EXE` to the absolute
path of a serial dynbbh executable. Run the two transport suites and the
existing wind postprocessor tests from the repository root.

```sh
python3 -m pytest -q tst/test_suite/dyngrmhd/test_dyngrmhd_bhl_mpicpu.py \
    tst/test_suite/dyngrmhd/test_bbh_wind_transport.py tst/test_suite/test_bbh_wind_analysis.py
```

## Component horizon scale and BHL comparison

For fresh a=25 runs, `scripts/generate_bbh_wind.py --horizon` enables
`wind_transport`, `wind_horizon` and L5 history. For the B2 pilot
checkpoint with outputs 1 through 9, the production overlay also sets the
snapshot cadence. Start in an empty segment directory.

```sh
athena -r "$checkpoint" -i "$src/inputs/dyngr/bbh_bhl_production.athinput" \
       -d "$segment" time/nlim=1600 time/tlim=7680
python3 scripts/check_bbh_horizon.py "$segment" --output "$analysis"
python3 scripts/check_bbh_horizon_dump.py "$segment"/bhl_a25.horizon.tsv \
        "$segment"/bin/bhl_a25.bh[12].00000.bin
```

The overlay assumes the pilot's output IDs, the L8 or L9 mesh and a 4.8 M
root step. The time and cycle limits in this example are absolute. Pass
`--zero-field` to the history checker for H0. A control starts from H0
initial data. Never turn a magnetic restart into H0 by editing its input.

| Production output | Interval (M) | Samples in 800 full root steps |
|---|---:|---:|
| Local history, inner transport, horizon table | 0.15 | 25,600 times per component |
| Uniform COM cube with half-widths (16,16,8), dx = 0.25 M | 0.6 | 6,400 |
| Two native moving cubes, each with half-width 2 M | 2.4 | 1,600 per component |
| Root, gravity, wake, shell budgets, xy and GR xy | 4.8 | 800 per stream |
| xz and GR xz | 9.6 | 400 per stream |
| Native COM cube with half-widths (24,24,12) | 19.2 | 200 |
| Full primitive and GR volumes | 48 | 80 pairs |
| Restart | 384 | 10 |

Actual timestamps govern analysis, including clipped steps and final
outputs. A substep cube contains the complete intersecting leaf blocks.
Use the 0.6 M uniform cube for context, the native cubes for the two inner
flows and the full volumes for outer budgets. Only a restart holds the
staggered state needed to replay an event.

### Measurement and conventions

In the prescribed superposed metric the component Kerr–Schild surface
r = 2 m_i = 1 M is an isolated-hole reference. This setup does not locate
a binary event horizon or solve for a marginally trapped surface. At 1 M
the original interpolation samples the excision atmosphere. Keep both
legacy histories unchanged for direct replay comparisons.

With `wind_horizon = true`, the new `.horizon.tsv` records ten rows per
sample. Each component has five radii in total M units, 1, 1.25, 1.5,
1.75 and 2. With no substep history it follows the root history. At 1 M
each angular point uses the analytic metric and a one-sided fluid estimate.
Discard cells flagged by `excision_floor` before sampling the primitives
and renormalize the remaining trilinear weights. This bounded estimate
is first order at the cut. The four exterior probes use the original
trilinear interpolation. All use the moving, Lorentz-contracted surface,
including its rotating axis, at the actual sample time.

* `valid` requires complete exterior support at 1 M and zero excision
  weight at each exterior radius. `missing` counts directions with no
  usable stencil. Discard an invalid integral. `nq` counts all angular
  samples, including any missing ones. Ownership is checked globally.
* `mask_before` averages the geometric/excision weights before removal.
  `buffer_used` averages the remaining weight in the solver's low-order
  flux buffer. Both are equal-solid-angle means. An unmasked trace can
  still be sensitive to low-order evolution.
* `mdot` is inward. `mdotHL_total` and `mdotHL_i` divide it by
  π (2 m / v_inf²)² ρ_inf v_inf for m = 1 and 0.5 respectively.
  This uses the legacy single-hole Hoyle–Lyttleton normalization.
* `flux`, `net` and `north` follow the original magnetic convention.
  `varphi_bhl` = flux / sqrt(mdot), `varphi_m` = varphi_bhl / m_i
  and `phi_gauss` = sqrt(4π) varphi_m. These are formed after MPI
  reduction. Zero is a placeholder for invalid or nonpositive-mdot
  rows in normalized fields. Exclude those rows from normalized fits.
* `edot` = `edot_gas` + `edot_em` is inward including rest mass.
  Outward EM power `pem` = −edot_em. The outward power excluding
  rest mass is `p_no_rest` = mdot − edot.
* `ldot_x,y,z` are inward angular momentum currents about each moving
  center in the original coordinate axes. `ldot_gas_z` + `ldot_em_z`
  = ldot_z. The single-hole BHL convention is `jdot_out_z` = −ldot_z.
  These coordinate fluxes are not a direct measurement of spin evolution.
* `fmom_x,y,z` are outward covariant momenta from the full stress tensor.
  `fm_adv_x,y,z` retain advection and magnetic tension and omit the
  isotropic gas and magnetic pressures, following the single-hole output.

The synchronized `.gravity.tsv` contains the Newtonian near-wake proxy
Σ m_i ρ Δx / |Δx|³ ΔV over nonexcised active leaves, with coordinate
volume, Cartesian separation vector Δx, and boosted radial cuts
1–10 M and 2–10 M. The two holes have disjoint outer spheres.
`drag.csv` matches these to same-time momenta at the inner radius and
provides fg − fm_adv and fg − fmom. The outer wake, relativistic
gravitational stresses, background subtraction and gas back reaction are
absent. Use this as a cutoff-sensitive diagnostic only.

### Quality checks

The history checker compares common radii against the inner transport
series, checks normalization, energy and angular sums, cadence and masks.
`horizon.csv` retains the old mass estimate, direct trace, two exterior
continuations and the independent 2 M reference. For an integral F, the
linear continuation uses 2 F(1.25) − F(1.5), the quadratic uses
3 F(1.25) − 3 F(1.5) + F(1.75). Apply these to integrated quantities,
including the unsigned magnetic integral, without clipping. The spread
measures method sensitivity alongside real radial variation. It does
not establish a confidence interval. Use the clean 2 M measurement
for the preregistered exterior analysis and check its phase against
the inner probes.

The dump checker reads native moving cubes at their own times. It
reconstructs the geometric cut at the central and two finite-difference
times, builds the four-vectors and mixed stress tensor independently,
and compares to the direct 1 M records. It requires same-level
coverage there and the pilot geometry. The float32 tolerance is
2e−5 + 2e−6 times the absolute reference value, with an absolute 1e−10
for the mean cut weight. A lapse mask reaching further out, a missing
stencil or a time mismatch warrants investigation. Agreement checks
implementation and data retention. Physical convergence still needs a
spatial resolution comparison.

A failed strict cube comparison needs a separate stencil audit. The solver
takes a stencil in the block owning the point, including its ghost cells.
Native cubes store only active cells. Replacing ghost donors with active
neighbors can affect cancellation in a signed integral. The dump checker
fails on the first incompatible cube by default. Add `--report-only` to
list every mismatch and its bound, including the failed status.

```sh
python3 scripts/check_bbh_horizon_ct.py "$restart" --history "$segment"/bhl_a25.horizon.tsv
python3 scripts/check_bbh_horizon_ct.py "$restart" --history "$segment"/bhl_a25.inner.tsv \
        --radii 1.25 1.5 2
```

Use a closed, single-file FP64 checkpoint from a matching time. The
checker averages the stored staggered face fields to centers and compares
two interpolation choices in double precision. `ghost_flux` uses the
solver stencil. `active_flux` substitutes the corresponding active cells.
It also checks both copies of each same-level normal face for face
centers in 1 < r_KS ≤ 2 M. The reported RMS jump is divided by the RMS
of both copies together. This is distinct from cellwise divergence.
It does not measure the error of an integrated accretion rate or prove
its cause. Use only radii fully covered by the finest level, including
the stencil halo. Omit `--history` to audit older pilot checkpoints.
