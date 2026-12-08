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
