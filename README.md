# open-pic

open-pic is a 3D hybrid [particle-in-cell](https://en.wikipedia.org/wiki/Particle-in-cell)
code for collisionless plasma. Ions are particles; electrons are a massless
fluid that keeps the plasma quasi-neutral. The magnetic field follows
Faraday's law and the electric field follows Ohm's law, so the code resolves
ion scales (the ion inertial length and gyroradius) and not electron ones.

The engine is written in C++ with OpenMP. A simulation is described by a Lua
script: the grid, the fields, the particles, the boundaries and the output.

## Requirements

- CMake 3.18 or newer
- a C++ compiler with OpenMP: Visual Studio 2022 or newer on Windows, GCC or
  Clang on Linux
- an internet connection for the first configure: CMake downloads Lua 5.4.8,
  sol2 3.3.0 and fmt 10.2.1

Build on the machine that will run the code. GCC and Clang use every
instruction the local CPU has (`-march=native`), so the executable may fail
with "Illegal instruction" on another computer. The Visual Studio build needs
a CPU with AVX2 (most since 2013-2015).

## Build

Get the sources:

```
git clone https://github.com/dozzes/open-pic.git
cd open-pic
```

Windows, from the repository root:

```
cmake -S . -B build
cmake --build build --config Release
```

The executable is `build/bin/Release/open-pic.exe`.

Linux, from the repository root:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The executable is `build/bin/open-pic`. `build.sh` runs the same commands, but
deletes an existing `build` directory first.

## First run

Output files go to the current directory, so start each run in its own one.
From the repository root on Windows, in PowerShell:

```
mkdir run
cd run
../build/bin/Release/open-pic.exe ../sim/tasks/01_BASELINE/CLOUD_EXPANSION/main.lua
```

On Linux the executable is `../build/bin/open-pic`.

This case expands a dense plasma cloud into a magnetised background: 42^3
nodes, about 522,000 particles, 1000 steps. It takes about two minutes on a desktop
computer and writes about 50 MB. The run is complete when it prints
`Finished!`.

The code uses all processor threads. Set `OMP_NUM_THREADS` to use fewer. After
an error the program waits for a key; set `OPIC_NO_PAUSE=1` for batch runs.

## Output

| file | contents |
|------|----------|
| `<group>_<axis>_<level>_grd_<step>.dat` | one grid plane, for example `all_z_21_grd_1000.dat`: plane 21 along z, step 1000 |
| `<group>_xyz_grd_<step>.dat` | the whole grid, with `save_whole_grid` |
| `<group>_parts_<step>.dat` | particles, for groups with `Diagnostics.save_positions` (no header line) |
| `monitor.txt` | time series of the extreme field, density and velocity values |
| `lua_params.txt` | the run parameters written by the script |
| `opic_config.txt` | all engine parameters |
| `opic_trace.log` | the engine log |

`<group>` is the name of a particle group, or `all` for all ions together.

Grid files are tab-separated text with a header line:

| columns | contents | unit |
|---------|----------|------|
| `X Y Z` | position | `L_scale` |
| `NP` | ion charge density divided by e (the ion density when Z = 1) | `N_scale` |
| `B Bx By Bz` | magnetic field | `B_scale` |
| `E Ex Ey Ez`, `div(E)` | electric field and its divergence | `E_scale`, `E_scale/L_scale` |
| `UP UPx UPy UPz` | mean ion velocity | `U_scale` |
| `Ma` | ion speed over the local Alfven speed (proton mass) | |
| `UE UEx UEy UEz` | electron velocity | `U_scale` |
| `Te` | electron temperature | `Spitzer_Te_ref`, else `Te_isothermal`, else K |
| `c_Wpi` | local ion inertial length (protons) | cm |

A column without a component letter (`B`, `E`, `UP`, `UE`) is the magnitude. In
the file of one group, `NP`, `UP` and `c_Wpi` are those of the group; `B`, `E`,
`UE`, `Te` and the Alfven speed in `Ma` are those of the whole plasma.

The scales are engine parameters. `plasma.set_scales` sets them to the ion
inertial length di, the Alfven speed VA, the density n0 and the field B0 of a
reference plasma, and E to VA B0 / c.

To plot the density in the plane z = 21 at the last step of the first run
(needs Python with numpy and matplotlib):

```python
import numpy as np
import matplotlib.pyplot as plt

d = np.genfromtxt("all_z_21_grd_1000.dat", names=True)
plt.tripcolor(d["X"], d["Y"], d["NP"])
plt.gca().set_aspect("equal")
plt.colorbar(label="n / n0")
plt.xlabel("x / di")
plt.ylabel("y / di")
plt.savefig("density.png")
```

## Write your own simulation

The easiest start is to copy the closest case from `sim/tasks`. The script
below is a small complete one: a plasma ball expanding across a uniform
magnetic field. Save it as `sim/tasks/01_BASELINE/MY_CASE/main.lua` and run it
in the same way as the first case.

```lua
-- Find sim/lib relative to this script.
local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")

-- Background plasma (CGS units): density in cm^-3, field in G.
local n0, B0 = 1.0e14, 100.0
local sp = plasma.species{ dens = n0, B = B0 }   -- sp.di, sp.VA, sp.Wci, ...

-- Grid: 25^3 cells of one ion inertial length, B along z.
local h, N = sp.di, 25
pic_grid.step = h
pic_grid:resize(N, N, N)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

-- Particle groups: name, charge (e), mass (proton masses), output.
pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)

-- A ball of radius R expanding at up to V; the background fills the rest.
local c, R, V = 0.5*pic_grid:length_x(), 4.0*h, 2.0*sp.VA
local inside = loading.ball(R, c, c, c)
loading.lattice{ group = "backgr", dens = n0, d = h/2,
                 keep = function(x, y, z) return not inside(x, y, z) end }
loading.lattice{ group = "cloud", dens = 5.0*n0, d = h/3, keep = inside,
                 v = loading.radial_velocity(V, R, c, c, c) }

-- Time step and number of steps.
pic_parameters.tau = monitor.time_step{ sp = sp, h = h, V = V, B_max = 2.0*B0 }
pic_parameters.time_steps = plasma.steps(100)

-- Solver: resistivity damps grid-scale waves, the floor protects vacuum cells.
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)

-- Output: the central planes every 20 steps, in units of di, VA, n0 and B0.
plasma.save_planes{ every = 20 }
plasma.set_scales(sp)

-- Boundary conditions (zero gradient) and the time series in monitor.txt.
callbacks.install()
monitor.install{ sp = sp, every = 10 }
```

Things to know when you change it:

- All input is in CGS units.
- Outer boundaries are open by default: particles that reach them are removed.
  `pic_parameters.periodic_x` makes an axis periodic, and
  `pic_parameters.reflect_x_low` or `reflect_x_high` puts a wall on one side;
  `y` and `z` work the same way.
- Electrons are cold by default. `pic_parameters.Te_isothermal` gives them a
  constant temperature (K).
- A run stops with an error when a field value is no longer finite, or, with
  `CFLSeverity.Stop`, when a particle would move more than half a cell in
  half a time step. `monitor.txt` usually shows the field or density growing
  before that. Try a smaller `tau`, a higher `resistivity` or a higher `dens_cutoff`.
- Without `plasma.save_planes`, turning on a plane output writes every plane of
  that direction, which quickly takes gigabytes.

[sim/README.md](sim/README.md) describes the cases in more detail, lists the
engine parameters and the Lua modules, and gives advice on the time step and
resistivity. All parameters are in [src/config/config.h](src/config/config.h),
and each module in `sim/lib` starts with a description of its functions.

## Cases

Simulations, in [sim/tasks](sim/tasks):

| case | what it simulates |
|------|-------------------|
| `01_BASELINE/CLOUD_EXPANSION` | a dense plasma cloud expanding into a magnetised background |
| `01_BASELINE/TWO_SPECIES_EXPANSION` | the same with a cloud of protons and C4+ ions |
| `02_BG_FLOW/CLOUD_IN_FLOW` | a cloud expanding into a moving magnetised plasma |
| `02_BG_FLOW/CLOUD_ALONG_FLOW` | a cloud exploding in a plasma that streams along the magnetic field |
| `02_BG_FLOW/ARTIFICIAL_COMET` | a barium cloud ionised in a plasma flow |
| `03_DIPOLE/FLOW_ON_DIPOLE` | a plasma flow on a planet with a dipole field |
| `03_DIPOLE/OPEN_MAGNETOSPHERE` | the same dipole in a southward ambient field |
| `03_DIPOLE/MAGNETOSPHERE_FORMATION` | a wind front with a southward or northward field reaches a dipole at rest |
| `03_DIPOLE/MOON_IN_WIND` | the wake of an absorbing body without a field of its own |
| `05_COLLIDING_BEAMS/HEADON` | two dense plasma balls colliding across the field |
| `06_MAGNETIZED_FLOWS/JET_ACROSS_B` | a dense jet injected across the field |
| `06_MAGNETIZED_FLOWS/MAGNETIC_NOZZLE` | a plasma ball exploding next to a current loop |
| `07_SHOCKS/PERPENDICULAR_SHOCK` | a flow driven into a wall, with a shock running back from it |
| `08_PERIODIC/KELVIN_HELMHOLTZ` | the Kelvin-Helmholtz instability of a shear layer |

Verification cases, in [sim/tasks/04_VERIFICATION](sim/tasks/04_VERIFICATION).
Each one checks its own result against theory or a reference solution:

| case | what it checks |
|------|----------------|
| `UNIFORM_EQUILIBRIUM` | a uniform plasma at rest stays at rest |
| `FLOW_ACROSS_B` | a uniform flow across the field stays uniform |
| `RESISTIVE_DECAY` | resistivity damps the field at the right rate and does not push the ions |
| `GYRATION_EXB` | gyration and E x B drift of single ions |
| `FIELD_LOOP_DIVB` | div B stays zero |
| `ISOTHERMAL_CURL_FREE` | electron pressure creates no magnetic field |
| `PARALLEL_WAVES` | frequencies of waves along the field |
| `WAVE_DISPERSION` | the same from long to short wavelengths |
| `OBLIQUE_WAVES` | fast, Alfvén and slow waves at an angle to the field |
| `TWO_ION_WAVES` | waves along the field in a plasma of protons and alpha particles |
| `GRID_ANISOTROPY` | waves along the grid diagonal match those along an axis |
| `CP_ALFVEN_NONLINEAR` | a large-amplitude circularly polarised Alfvén wave |
| `PARAMETRIC_DECAY` | decay of a large-amplitude Alfvén wave |
| `ION_ACOUSTIC` | the ion-acoustic wave speed |
| `ION_LANDAU_DAMPING` | Landau damping of an ion-acoustic wave |
| `ION_BEAM_INSTABILITY` | the resonant ion beam instability |
| `ION_BEAM_NONRESONANT` | the non-resonant ion beam instability |
| `EMIC_INSTABILITY` | the ion-cyclotron instability |
| `FIREHOSE_INSTABILITY` | the parallel firehose instability |
| `MIRROR_INSTABILITY` | the mirror instability |
| `KELVIN_HELMHOLTZ_HALL` | Kelvin-Helmholtz growth and its Hall asymmetry |
| `KELVIN_HELMHOLTZ_PAIRING` | merging of two Kelvin-Helmholtz vortices |
| `SHOCK_QUASI_PERPENDICULAR` | a quasi-perpendicular shock with reflected ions |
| `SHOCK_1D_REFERENCE` | the same shock in one dimension against an independent 1D code |
| `SHOCK_QUASI_PARALLEL` | a quasi-parallel shock and its upstream waves |
| `SHOCK_WHISTLER_PRECURSOR` | the whistler wave standing ahead of an oblique shock |
| `GEM_RECONNECTION` | the GEM magnetic reconnection challenge |
| `FORCE_FREE_RECONNECTION` | reconnection of a force-free current sheet |
| `ORSZAG_TANG` | the Orszag-Tang vortex |
| `DECAYING_TURBULENCE` | decaying Alfvénic turbulence |
| `DIAMAGNETIC_CAVITY_3D` | the size of the magnetic cavity made by an expanding cloud |
| `MIRROR_SYMMETRY` | an expanding cloud keeps its symmetries to rounding |
| `DIPOLE_IN_FLOW` | a body with a dipole field in a plasma flow |
| `WHISTLER_SUBSTEPS` | the stability limit of the field substeps |
| `LOW_DENSITY_REGION` | field solver stability in rarefied plasma |

Checks marked `[regression]` compare with an earlier run of this engine, where
no theory or independent result exists: they show that a result has not
changed, not that it is right.

Known limitation: waves two cells long are not damped by the scheme and can
grow until the run stops, mostly in thin plasma, at walls and in current
sheets. Add resistivity (`resistivity`, `wall_resistivity`,
`hyper_resistivity`), see [sim/README.md](sim/README.md).

## Tests

From the `build` directory:

```
ctest -C Release -L smoke            # every simulation for 5 steps
ctest -C Release -L verification     # comparison with theory, tens of minutes
```

To run one verification case, or all cases of a directory, use the script from
the repository root (Python 3.9 or newer):

```
python tools/run_verification.py ION_ACOUSTIC
python tools/run_verification.py sim/tasks/04_VERIFICATION
```

It prints the verdict of each case and exits with 0 when all of them passed.
`--list` shows the selected cases without running them, `--help` the other
options.

The verification results are shown in `docs/verification.html`, which opens in
a browser.

## Repository layout

| path | contents |
|------|----------|
| `src/` | the C++ engine |
| `sim/tasks/` | simulation and verification cases, one `main.lua` each |
| `sim/lib/` | Lua modules shared by the cases |
| `docs/` | the verification page |
| `tools/` | scripts that run the verification cases, compute their reference solutions and build the verification page |

## License

MIT, see [LICENSE](LICENSE).
