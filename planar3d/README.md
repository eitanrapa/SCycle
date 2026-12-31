# planar3d

Earthquake cycles in 3D on faults of any strike and dip: flat ones, bent ones, and ones that join or branch; slip along strike, or in any direction. SCycle solves the antiplane problem, in which nothing
varies along strike and all faults share one strike; this program is for faults at an angle. It takes over SCycle's friction, the
creep law of its weak roots and its fabric and cohesion laws. The rock around the faults is elastic, or, in coarse blocks, flows by SCycle's creep law
as well (`--flow`).

Each fault is a surface that reaches down through the ductile crust. Its cells slide by rate-and-state friction and creep by a power
law at the same shear stress, so the lower part of it is the fault's root. Slip on one fault changes the shear and the normal
stress on all of them.

## Build and test

```bash
make -C planar3d            # planar3d/bin/planar3d: C++17 and a BLAS (Accelerate on macOS; elsewhere e.g. LIBS="-lopenblas -lpthread")
planar3d/run_tests.sh       # two to three minutes on eight cores; needs Python with numpy (PYTHON=...)
```

The tests cover the half-space dislocation solution, the fast stress operators against direct sums, the 2D limit against an
independent program (`test_2d.cpp`) for three sets of laws, for four faults and with flowing rock, the SCEC benchmarks BP5-QD and BP3-QD against their published results, restarts, bent and dipping faults, two different sides, and the
stress that an earthquake puts on the other fault. `run_tests.sh` begins with the full list. `test_surface_motion.py` needs slipsolve and is run by itself.

## Run

```bash
python3 planar3d/make_input.py two --angle 15 --law k5 --years 4000 --out data/planar3d/k5_a15
planar3d/bin/planar3d data/planar3d/k5_a15/run.in
```

`make_input.py --help` lists the options. For more than two faults, `several` takes the place of each across the plate motion (km) and its strike:

```bash
python3 planar3d/make_input.py several --offsets -30 -10 10 30 --strikes 0 5 5 0 --law k5 --exterior 1 --years 4000 --out data/planar3d/four
```

The time per step grows about in proportion to the number of faults.

A bent fault is given by points, a junction by the ends that meet there:

```bash
python3 planar3d/make_input.py several --offsets 0 0 --trace A -60 0 0 0 60 -20 --trace B 2 0.3 50 30 --joined B:left --law k5 --exterior 1 --flow --out data/planar3d/branch
```

**How deep a fault is locked.** With SCycle's laws friction strengthens below 12 km, so earthquakes slip little deeper than 14 km. `--lock-scale 1.35` puts these laws, the healing and the top of the root 1.35 times deeper (16 km).

**Stretches that creep.** `--creep A 30 60 3` makes the fault A strengthen with slip rate (a - b = 0.005, or a fifth number) and keeps it from healing between 30 and 60 km from its left end and above 3 km depth, so that this patch creeps between earthquakes and slips little in them. The option can be given more than once.

**Two different sides.** `--left-viscosity 3 A B` (with `--flow`) gives the rock on the left of the faults A and B (y > 0 for a strike of 0) three times the viscosity of that on the right at the same strain rate; the faults have to follow one another and make one boundary. The steady flow under them then lies almost
all on the weaker side (n = 3: 1 part in 28 on the stronger).
`--left-stiffness 1.2 A B` gives the rock on their left 1.2 times the rigidity. Of what that does, only the change of clamping is computed: slip that varies along strike then loads the normal stress in proportion to its gradient (0.21 MPa for a metre of slip that varies
over 40 km between rocks of 37.5 and 25 GPa), so that a rupture that runs the way the softer side moves unclamps the fault ahead of it, and one that runs the other way clamps it. The formula is that of two half-planes, exact for a straight vertical fault that slips evenly with depth;
the small change of the shear stress is left out, and so is the part that grows with the speed of a rupture, which needs waves.

**Motion of the surface.** `--snapshots 0.1 0.5 1 2 5` writes all slip and the flow of the rock at these times (yr) to `snapshots.bin`. `surface_motion.py` turns them into the motion of points at the surface with the Green's functions of [slipsolve](https://github.com/eitanrapa/SlipSolve-Python), for a half-space or
for the layered crust of a set of its tables, apart for the faults and for the rock: `PYTHONPATH=SLIPSOLVE python3 planar3d/surface_motion.py RUN --points FILE --out OUT.npz [--tables TABLES.npz] [--turned]`. The stresses inside the run stay those of a uniform half-space.

**Starting from a slip model.** `planar3d run.in stress SLIP` turns a slip of every cell (m, doubles, in the order of the other fields) into the change of shear and normal stress on all of them, `stress.f64`, and, with flowing rock, into the six stresses of its blocks, `stress_rock.f64` (in the order of `pattern_<fault>.f64`; a start with that slip has to add them to the rock's stress in the checkpoint).
`--normal-stress` (50 MPa) sets the stress drop of the earthquakes and `--healing` (5 MPa) what the cohesion of law k5 heals to, so that both can be fitted to slip models and to the dates of earthquakes.
`--b-scale F` multiplies b by F and lowers a by as much, so that a - b and the stress drop stay but it takes less energy to tear the fault (with `--Dc` times F as well, F squared of it, at the same number of cells per length over which strength drops): without it a rupture cannot run on at the stress that slip models release.

`--round` (10 km) is the length over which a corner turns; `--through A B` rounds the corner where B goes on from A as well, without which the stress there has no limit. Slip on a bend pushes across it, more with every metre, so that the normal stress there grows until the crust yields (`relaxNormal`). Even slip on a bent fault also holds the fault itself back, by a little more shear stress with every metre (0.05 MPa per metre for a bend of 28 degrees, against 0.15 that the plates add per metre), without end in elastic rock: such a fault would never keep up with the plates. Real crust deforms around a bend; here that part of the shear stress relaxes with `--relax-bends` (100 yr). `--goes-on C B` says that beyond the end where C is joined to B its slip goes on along B (`--through` says so too): then the even slip is that of both. A run writes a checkpoint every 5000 steps and when it is stopped with Ctrl-C or SIGTERM;
starting it again goes on from there, bit for bit. To start afresh, delete `checkpoint.bin`.

| output | content |
|---|---|
| `events.csv` | one line per earthquake: fault, onset, duration, where it started, moment, area, slip, change of shear and normal stress |
| `event_slip.f32` | the slip of each event, cell by cell (32-bit floats, rows from the surface down), in the order of `events.csv` |
| `series.csv` | through time, per fault: largest slip rate, potency rate, slip at 10 km, root rate at 25 km, mean shear and normal stress from 2 to 18 km, exterior slip |

## What an earthquake does to the other faults

```bash
planar3d/bin/planar3d data/planar3d/k5_a15/run.in transfer      # after or during a run; optional last argument: friction (f0)
```

writes `transfer.csv`: for each earthquake, the static change of shear, normal and Coulomb stress on the locked part of every other fault, and at the
place where the next earthquake there starts; `transfer.f32` has the changes cell by cell. `bin/coulomb` does the same for any rectangles that slip and any
points and planes (`coulomb.cpp`). For the two earthquakes of 6 February 2023 in Türkiye and Syria, with the slip models of the USGS, it gives what Toda & Stein (2024)
published: the first unclamped the part of the Çardak fault where the second began, and took stress off the part parallel to the East Anatolian Fault.

## Input

`run.in` has one `key = value` per line; `#` starts a comment, and an unknown key stops the run. A key can be given for one fault as
`<fault>_key`. Per-cell fields are raw 64-bit floats in the directory `fields`, as `<fault>_<field>.f64`, rows from the surface down.

| key | meaning (default) |
|---|---|
| `faults`, `nx`, `nz`, `dx` | names; cells along strike and down dip; cell length (km) |
| `x0`, `y0`, `top`, `strike`, `dip` | middle of the top edge (km); degrees counterclockwise from the plate motion; degrees, down to the right of strike (0, 0, 0, 0, 90) |
| `<fault>_joined` | `left`, `right` or `both`: another fault takes over at that end (x < 0 along strike: left), so nothing goes on beyond it |
| `mu`, `nu`, `rho`, `f0`, `v0` | GPa, -, g/cm^3, -, m/s (30, 0.25, 3, 0.6, 1e-6) |
| `loading` | `plates`: see below; `backslip`: one fault that slides at `plateRate` everywhere outside the rectangle; `rates`: every fault has its own long-term rate, see below |
| `imposed` | with `loading = rates`: a file with earthquakes to put in at their dates, see below |
| `plateRate`, `plateWidth`, `exteriorTime` | m/s, km, years (1e-9, 200, 100) |
| `exteriorByDepth` | 1: beyond its ends a fault goes on at each depth's own rate; 0: at one rate for all depths, as in runs before 2026-12-28 (1) |
| `exteriorBySide` | 1: beyond each end a fault goes on after its nearer half; 0: on both sides after its whole length (1) |
| `relaxNormal` | time constant with which the normal stress returns to its initial value, and with which the stress across the plates relaxes (years, 1000; 0: never) |
| `leastNormalStress` | a fault does not open: friction has at least this share of its normal stress at the start (0.05) |
| `relaxBends` | time constant with which the shear stress from the even slip of bent and joined faults relaxes (years, 0: never; `make_input.py` sets 100 for them). `A_goesOn = B`: the slip of A goes on along B where they are joined. Not with oblique slip |
| `stiffnessRatio` | rigidity of the rock on the left of the faults named in `rock_boundary` over that on their right: only what it does to the clamping (1) |
| `crustStrength` | the crust yields, with that time constant, only for what these stresses exceed (MPa, 0) |
| `creepN`, `bandWidth`, `bandTaper`, `bandFactor`, `bandPoints` | the root: exponent, width and edge (km), weakening of the prefactor, points across half of it (3, 2, 0.5, 1000, 30) |
| `fabric_beta`, `fabric_gammaF`, `fabric_tauC`, `fabric_averageWidth` | the fabric law of SCycle (off; seconds, km) |
| `cohesion_tauHeal`, `cohesion_Dheal` | cohesion that heals to the field `Cmax` (off; seconds, m) |
| `rock_background` | with `loading = rates`: shear rate of the whole region along the plate motion (1/s, engineering strain) that comes on top of the steady flow under the faults, for faults that are not in the run. It keeps the rock away from them from being too stiff (0) |
| `cache` | a directory in which the stress operators are kept for other runs with the same geometry, grid of blocks and flow law (none). They are named by a hash of what they are made from, and the directory can be deleted at any time |
| `tolerance`, `maxTime`, `maxSteps`, `seriesEvery`, `eventStart`, `eventEnd`, `threads`, `strideCheckpoint` | (1e-4, years, -, 0.5 yr, 1e-2 and 1e-3 m/s, 1, 5000) |

Fields: `ze` (edges of the rows, km down dip, nz + 1 values), `a`, `b`, `Dc`, `sN`, `tau`, `psi`; optional `creepA` (prefactor of the creep law at
the cell's temperature), `band` (0 to 1: how much of the weakening applies), `creep` (coefficient of further creep, m/s/MPa^n), `Cmax`, `cohesion`; `trace` for a bent fault:
x, y (km) and strike (degrees) of the middle of each of its nx columns; `dip` is then to the right of the strike of each.

## Every fault at its own rate

`loading = rates` takes the long-term rate of every fault as given, as a block model has it: `<fault>_rate.f64` holds one value for each of the nx columns (m/s, left-lateral below 0; the shear stress of such a fault is below 0 too). Slip at these rates
strains nothing, around bends and junctions either, and the rock that flows does so steadily with it; only what the slip and the flow depart from it loads anything. Faults may be bent and joined, but slip along strike only. `plateWidth`,
`exteriorTime` and `relaxBends` do not apply (`make_input.py --relax-bends 0`), and nothing goes on beyond the ends of a fault or below it. The ground moves as the given rates say, plus what the departures add.

`planar3d run.in steady` works out the state late in a cycle in which the stress changes no more where the faults creep and in the rock, while all cells with a < b hold. `steady.f64` in `outputDir` gets the slip rate of every cell (m/s), the rates of
its shear and normal stress (MPa/s) and the flow of the blocks (1/s). Creep near a locked part is then far slower than the long-term rate (0.38 of it at 20 km under an endless fault that holds above 12 km), slower than real faults are before their
next earthquake: those still relax from the last one.

`imposed = FILE` puts earthquakes in at their dates: lines of `YEAR slip PATH [FACTOR]`, where PATH has the slip of every cell (m, doubles, faults in order, as for `planar3d run.in stress`), or `YEAR stress PATH [FACTOR]` for an earthquake on a fault
that is not in the run: its change of the shear stress of all cells, then of their normal stress, then the six stresses of the blocks (MPa). They are not in `events.csv`. Checked in `test_rates.py`.

## Slip up and down dip

`<fault>_slip = oblique` (make_input.py several `--oblique`, `--dips`) lets a fault slip in any direction: friction acts on the size of the shear stress and slips along it. Up-dip slip of a dipping fault changes its own normal stress, and the
plates that a fault at an angle squeezes drive thrusts. The stress operators are in `oblique.hpp`. Checked against the SCEC benchmark BP3-QD (dipping faults, plane strain; `make_input.py bp3`), whose earthquakes come in turns of unlike size.

With oblique slip `events.csv` has the rake as its last column (degrees; 0 right-lateral, 90 thrust), `event_updip.f32` the up-dip slip of each event beside `event_slip.f32`, and `series.csv` two more columns per such fault at the end of its
lines: up-dip slip at 10 km and mean shear stress along dip. Moment, slip and stress drop are sizes.

| key | meaning (default) |
|---|---|
| `<fault>_slip` | `strike` or `oblique` (`strike`) |
| `rake` | direction of the loading with `loading = backslip` (degrees, 0) |

Field: `tau2`, the shear stress along dip at the start (> 0 drives thrusting; 0).

## Rock that flows

```bash
python3 planar3d/make_input.py two --law fab10 --exterior 1 --flow --years 4000 --out data/planar3d/flow
```

With `rock_nx` > 0 the rock beside and below the roots creeps by the power law, under all six stresses, in blocks of some 12 x 6 km from 21 to 100 km depth (`rock.hpp`); the faults end with their roots.
Uniform strains in blocks cannot follow a flow that changes within a block, and after some thousand years their misfit would hold it in one column. So each fault has a steady flow of its own, computed at the start: that of the
rock below a fault that slips at a steady rate. It causes no stress, wherever it is in the grid or beyond it, and the blocks have only what departs from it. In 2D this gives what SCycle gives, with null's laws (the other fault breaks after 334 and 343 yr), and with fab10's, which elastic rock keeps on one fault: 30 earthquakes on A, 19 on B, 5 on A (SCycle 18, 25, 9).
A run with flowing rock takes about twice as long per step.

| key | meaning (default) |
|---|---|
| `rock_nx`, `rock_ny`, `rock_dx`, `rock_dy`, `rock_x0`, `rock_y0` | blocks along and across the plate motion, their size and the middle of the grid (km; 0: elastic rock) |
| `rock_n`, `rock_patch`, `rock_tolerance` | exponent of the creep law (3); size of the patches of a fault that act on the blocks (1.5 km); error allowed in that (0.1 of the typical value) |
| `rock_leftViscosity`, `rock_boundary` | the rock on the left of the faults named in `rock_boundary` has this many times the viscosity at the same strain rate (1) |

Fields: `rock_ze` (depths between the rows), and at the depths `rock_z`: `rock_A` (strain rate = A stress^n, engineering shear strain, MPa) and `rock_tau` (shear stress at the start). `pattern_<fault>.f64` in the run's
directory has the steady flow of each fault, per m of slip: components xx, yy, zz, xy, xz, yz (z up; shear doubled) of all blocks.

## The loading of several faults

Nothing should fix how the faults share the plate motion, since that is the question. Beyond its ends and below, each fault goes on sliding
after its own slip with the time constant `exteriorTime`: beyond each end every depth follows the mean slip at that depth of the nearer half, and
all below follows the mean of the whole fault. So the ends of a quiet fault stay locked where the fault is locked. With one rate for all depths they are
driven at the average of locked and creeping parts, which makes a quiet fault break from its ends; with one rate for both sides, the ground beyond one half of a fault
moves when the other half breaks, and sets it off. In a network each fault counts for the stretch of the boundary that it covers. What the exteriors do not
take up of the plate motion strains the two plates, `plateWidth` across together. A fault that takes all of the motion therefore loads the
other one no further, as in SCycle's plate. A fault at an angle to the plate motion also moves the plates together or apart. That loads the
normal stress, holds the fault back and drives one turned the other way. It would grow without limit in elastic rock; `relaxNormal` stands for the crust yielding, at any stress or, with `crustStrength`, beyond a certain one.

## Limits

- Without `--flow` the rock is elastic: no flow around the roots and no mantle. In SCycle's runs the motion that spreads out in a weak mantle loads the quiet fault;
  here it cannot, which favours one fault keeping all the slip. With `--flow` no fabric or heat in the blocks, and the crust above 21 km is elastic.
- Bent faults are chains of flat strips. Where such a fault dips, its surface runs parallel to the trace, farther to the right of it with depth, and its cells get longer or shorter around the bend so that they join: the stress is within 2 % of that of finer strips on the same surface for a bend
  of 29 degrees over 24 km, and within 1 % of that of triangles on a fault that turns by 40 degrees over some 30 km. The tighter the bend against the cells, the larger the error. The first cells of a branch should be at least half a cell from the fault it leaves.
- Quasi-dynamic; no heat, no pore pressure. No gravity, so nothing holds back the uplift by a thrust.
- With flowing rock the steady flow under a fault is that of its slip along strike; the up-dip part goes on below it as a plane, as in elastic rock.
- The cells must resolve the rupture front: compare a run with one of half the cell size before trusting it.
