# sim — simulation cases

```
sim/
  lib/      shared Lua modules (put on package.path by each case)
  tasks/
    01_BASELINE/         CLOUD_EXPANSION, TWO_SPECIES_EXPANSION
    02_BG_FLOW/          CLOUD_IN_FLOW, CLOUD_ALONG_FLOW, ARTIFICIAL_COMET
    03_DIPOLE/           FLOW_ON_DIPOLE, MOON_IN_WIND, OPEN_MAGNETOSPHERE,
                         MAGNETOSPHERE_FORMATION
    04_VERIFICATION/     self-checking tests (CTest label "verification")
    05_COLLIDING_BEAMS/  HEADON
    06_MAGNETIZED_FLOWS/ JET_ACROSS_B, MAGNETIC_NOZZLE
    07_SHOCKS/           PERPENDICULAR_SHOCK
    08_PERIODIC/         KELVIN_HELMHOLTZ
```

Each case is one `main.lua`. Its header says what is simulated, the
parameters, the reference values and the output. A case finds `sim/lib`
relative to its own path, so it can be run from any directory; the output
goes to the current one.

## Cases

| case | what it shows |
|------|---------------|
| 01 CLOUD_EXPANSION | dense plasma cloud expanding into a magnetised background; diamagnetic cavity |
| 01 TWO_SPECIES_EXPANSION | H+ / C+ cloud: the species separate across B by their gyroradii |
| 02 CLOUD_IN_FLOW | cloud expanding into a flowing magnetised background |
| 02 CLOUD_ALONG_FLOW | cloud exploding in a background that streams along B at 2 VA: vortex electric field around the axis |
| 02 ARTIFICIAL_COMET | ions born in a flow (photo-ionised barium release): pickup, deflection, tail |
| 03 FLOW_ON_DIPOLE | super-Alfvénic flow on a planetary dipole: bow shock, magnetopause |
| 03 MOON_IN_WIND | unmagnetised absorbing body: wake, refilling along B (isothermal electrons) |
| 03 OPEN_MAGNETOSPHERE | dipole with southward IMF: dayside null, open field lines, cusps |
| 03 MAGNETOSPHERE_FORMATION | a wind front arrives at a dipole in tenuous plasma: compression, bow shock, tail; `OPIC_IMF=-1` (southward, default) or `+1` |
| 05 HEADON | two dense plasmoids colliding head-on across B |
| 06 JET_ACROSS_B | high-beta jet crossing B: polarisation, E x B drift, erosion |
| 06 MAGNETIC_NOZZLE | plasma leaving a coil field: detachment, thrust efficiency eta |
| 07 PERPENDICULAR_SHOCK | flow driven into a wall: shock speed and jump vs Rankine-Hugoniot, momentum and energy balance |
| 08 KELVIN_HELMHOLTZ | shear layer across B (U = VA/2, M = 0.41): growth 0.022 Wci = 0.69 of the incompressible tanh layer (compressibility), roll-up, mixing |

Verification (04, each prints `VERIFICATION PASSED/FAILED: <name>`):

| case | checks |
|------|--------|
| UNIFORM_EQUILIBRIUM | a uniform plasma at rest stays at rest |
| FLOW_ACROSS_B | a uniform flow across B with inflow keeps E = -V x B / c |
| GYRATION_EXB | test-particle gyration and E x B drift |
| FIELD_LOOP_DIVB | div B stays at round-off |
| PARALLEL_WAVES | L / R wave frequencies vs the scheme dispersion |
| WAVE_DISPERSION | L and R wave frequencies from k di << 1 to k di > 1 vs the hybrid dispersion |
| ION_ACOUSTIC | ion-acoustic speed with isothermal electrons |
| RESISTIVE_DECAY | a force-free field in ions at rest decays as exp(-eta c^2 k^2 t/4 pi); eta J is electron-ion friction and must not push the ions |
| ION_LANDAU_DAMPING | ion acoustic wave with warm ions (Te = Ti): A(t) vs the exact linear Vlasov solution, frequency and damping rate vs the least-damped pole (`tools/ion_landau_theory.py`) |
| ISOTHERMAL_CURL_FREE | the electron pressure field makes no B |
| ION_BEAM_INSTABILITY | growth rate and frequency of the right-hand resonant ion beam instability vs linear theory |
| ION_BEAM_NONRESONANT | growth rate and frequency of the non-resonant ion beam instability vs linear theory, momentum along B0 |
| EMIC_INSTABILITY | growth rate and frequency of the ion-cyclotron instability (T_perp > T_par) vs linear theory, end state near marginal stability |
| FIREHOSE_INSTABILITY | growth rate and frequency of the parallel firehose instability (T_par > T_perp) vs linear theory, end state near marginal stability |
| GRID_ANISOTROPY | L and R waves along the grid diagonal: frequencies vs the same \|k\| along an axis (anisotropy within 3 %), no damping |
| OBLIQUE_WAVES | oblique fast, Alfvén and slow eigenmodes in a periodic plane: frequencies vs the scheme dispersion and the Hall-MHD continuum, constant amplitudes |
| TWO_ION_WAVES | cold protons and alpha particles with half of the charge each: frequencies of both L branches and the R branch vs the scheme dispersion, constant amplitudes, charge-weighted density |
| CP_ALFVEN_NONLINEAR | a circularly polarised wave with dB = B0 (exact nonlinear solution): frequency, amplitude, uniform \|B\| and density, no harmonics, energy |
| PARAMETRIC_DECAY | decay of a large-amplitude Alfvén pump into an ion acoustic and a backward Alfvén wave: growth rates and frequencies of the density modes vs the dispersion relation (`tools/parametric_decay_theory.py`), pump depletion |
| MIRROR_INSTABILITY | growth rates of mirror modes at 63° to B0 (beta_par = 5, T_perp/T_par = 1.7; the parallel EMIC mode cannot grow in the box) vs hybrid kinetic linear theory (`tools/mirror_theory.py`; quiet start on a uniform v_par grid, which resolves the transit resonance v_par = 0), non-propagating, dB_par anticorrelated with n, anisotropy falls |
| GEM_RECONNECTION | GEM challenge (Harris sheet, Birn et al. 2001): peak dpsi/dt, rate with upstream B and V_A, saturated flux and Hall quadrupole vs published Vlasov, PIC and hybrid runs; localized eta at the X line (massless electrons give no other non-ideal E), calibrated to the kinetic onset time, hyper-resistivity against the 2h mode along B |
| FORCE_FREE_RECONNECTION | force-free sheet (Bx = B0 tanh, Bz = B0 sech, uniform n): the equilibrium holds away from the X line, reconnection with the guide field B0 vs an earlier run (regression only) |
| SHOCK_QUASI_PERPENDICULAR | supercritical shock (theta_Bn = 85°, M_A ~ 5): jumps vs Rankine-Hugoniot, overshoot, reflected ions |
| SHOCK_1D_REFERENCE | the same shock made one-dimensional: speed, downstream field, overshoot, ramp and reflected ions vs an independent 1D hybrid code (`tools/hybrid_shock_1d.py`) |
| SHOCK_QUASI_PARALLEL | theta_Bn = 30°, M_A ~ 3.9: jumps, upstream waves driven by the backstreaming ions |
| SHOCK_WHISTLER_PRECURSOR | theta_Bn = 45°, M_A ~ 1.9: phase-standing whistler precursor, its wavelength vs the dispersion relation |
| KELVIN_HELMHOLTZ_HALL | linear KH growth vs the compressible linear theory (Wronskian shooting), both signs of B0 . (curl U): the Hall asymmetry |
| KELVIN_HELMHOLTZ_PAIRING | two vortices merge (subharmonic): the growth of the k/2 mode and the pairing time |
| DIAMAGNETIC_CAVITY_3D | a dense cloud expanding at 0.8 VA into a magnetised background in 3D: the cavity across B stays within the energy bound (2/3)^(1/3) R_B, stretches along B and closes |
| MIRROR_SYMMETRY | a cloud exploding across B0 in 3D: mirror z, inversion and the 90° turn about B0 hold to rounding over the whole box, walls included; x -> -x alone does not (Hall term) |
| DIPOLE_IN_FLOW | a conducting body with a dipole field in a flow at M_A = 2: div B, held field and no ions inside the body, injected ions, north-south symmetry, momentum flux up to the magnetopause, stand-off distance within 40 % of the pressure balance |
| ORSZAG_TANG | the Orszag-Tang vortex: K and W vs a Hall-MHD reference (`tools/hall_mhd_reference.py --problem ot`), energy budget with Ohmic heat |
| DECAYING_TURBULENCE | decaying 2.5D Alfvénic turbulence: K, W, the high-k share of the magnetic power and the shell spectrum vs a Hall-MHD reference (`--problem turb`) |
| WHISTLER_SUBSTEPS | growth of every grid whistler per RK4 sub-step vs n ln\|R(iy)\|^2; the discrete w_max is 4/h^2 (B0 along an axis), not the continuum 12/h^2; `Local_CFL` and the substep rule use 4/h^2 |
| LOW_DENSITY_REGION | a rarefied slab: `GridThreshold.Local_CFL` raises the solver density and keeps it stable; with `Min_Density` the grid whistler runs away there |

## Running

```
mkdir run && cd run
open-pic ../sim/tasks/03_DIPOLE/FLOW_ON_DIPOLE/main.lua
```

Environment variables:

| variable              | effect                                                          |
|-----------------------|-----------------------------------------------------------------|
| `OPIC_NO_PAUSE=1`     | do not wait for a key at exit (batch runs, CTest)               |
| `OPIC_MAX_STEPS=N`    | cap the number of time steps (smoke runs)                       |
| `OPIC_RAW_GRID_STEPS=N` | dump the whole raw grid (`gridz_*.dat`) for the first N steps |

Tests, from the build directory (a new case directory needs a CMake
reconfigure to be picked up):

```
ctest -C Release -L verification     # the 04_VERIFICATION cases
ctest -C Release -L smoke            # every other case for 5 steps
```

One verification case, several, or all cases of a directory, from the
repository root (no reconfigure needed for new cases):

```
python tools/run_verification.py ION_ACOUSTIC                  # by name
python tools/run_verification.py "SHOCK_*" GYRATION_EXB        # patterns, several cases
python tools/run_verification.py sim/tasks/04_VERIFICATION     # every case below a directory
```

The results go to `build/tests/verification/<CASE>`, as with CTest. In a
directory, scripts that give no verdict through `verify` are skipped.
`-j N` sets how many cases run at the same time, `--exe` the executable,
`--list` only shows the selection.

A verification case writes `verification_result.txt` as well, plus
`series_*.csv` curves (`verify.series`). `docs/verification.html` shows
them next to the exact answers; rebuild it from the repository root after
the tests:

```
python tools/make_verification_page.py --runs <build>/tests/verification
python tools/make_verification_page.py --exe <path to open-pic executable>   # runs the cases itself
```

## Engine parameters used by the cases

Set on `pic_parameters` (see `src/config/config.h` for all of them).

| parameter | meaning |
|-----------|---------|
| `resistivity`, `Spitzer_Te_ref` | uniform (or Spitzer-scaled) resistivity; `plasma.cell_resistivity` gives a value per cell Reynolds number |
| `body_resistivity` | lower bound of eta in solid cells and two layers round them |
| `wall_resistivity` | lower bound of eta in the three layers of cells next to a reflecting wall: with little eta a grid mode grows from a zero-gradient wall (a warm plasma at rest runs away in ~20/Wci, faster where n is low; stable with periodic boundaries) |
| `open_resistivity` | the same lower bound of eta in the three layers of cells next to an open face (not periodic, not reflecting): the zero-gradient copy there feeds a grid-scale Hall mode where the field leaves the box in thin plasma (OPEN_MAGNETOSPHERE: alpha = 2) |
| `hyper_resistivity` | eta_h (s cm^2): E += -eta_h lap(J), so dB/dt = -(c^2 eta_h/4 pi) lap^2 B; damps grid-scale modes as k^4 and leaves k di ~ 1 almost untouched (`reconnection.resistivity` sets it from `alpha_h`, D = alpha_h VA h^3); 0 = off |
| `Te_isothermal` | isothermal electrons at this Te (K): E gets -k Te grad(ln n)/e; `plasma.isothermal_electrons` |
| `outflow_x_high` | set it to true when a flow leaves the box through the high x side: the zero-gradient copy there takes one layer more, without which the field that the flow carries out feeds back (FLOW_ACROSS_B: round-off grows at ~0.15 Wci). Default false: all open faces are mirror images |
| `periodic_x/y/z` | periodic axis: period (n-2) h, ghost layers copy the opposite interior layer, particles wrap |
| `reflect_x_low` ... `reflect_z_high` | reflecting (specular) wall on that side; the deposit is folded back at the wall, and the field nodes on the wall plane copy the first node inside (on both sides alike) |
| `momentum_conserving_E` | off by default. The ion push also takes off the deposited mean <(v - U) x B> of the ions round each face, so the ions feel no net force from their own convection field (exact y-momentum in a 1D perpendicular shock). It is noisier; use it for planar problems where the momentum balance is the point (PERPENDICULAR_SHOCK) |
| `time_centered_push` | on by default. Ions are pushed with B and E at step n (ion moments extrapolated to n), then B advances to n+1 with the moments of n+1/2. Off: the legacy loop, first order in tau, which damps L waves and drives R waves |
| `field_substeps` | n > 0: n RK4 substeps of Faraday's law per half step, E recomputed from B at every stage with the ion moments held; stable for w tau/(2n) < 2.8 without resistivity, so a small eta (or none) will do. 0 (default): one RK4 step, with a higher density floor of `Local_CFL`; keep it for a strong field in thin plasma next to a body (OPEN_MAGNETOSPHERE runs away with the floor of n > 0) |
| `grid_threshold`, `cfl_severity`, `dens_cutoff` | vacuum threshold of the field solver (`Local_CFL` raises the density used in rarefied, strongly magnetised cells) |

The electron energy equation is off: Te is zero unless `Te_isothermal` is
set, and the Ohmic heat eta J^2 leaves the model (see the energy balance in
PERPENDICULAR_SHOCK).

## lib

| module        | contents                                                                      |
|---------------|-------------------------------------------------------------------------------|
| `plasma`      | species and scales (`species`, `set_scales`), `steps`, `log`, `write_params`, `save_planes` (one x/y/z plane per save), `cell_resistivity`, `Te_of_beta`, `sound_speed`, `isothermal_electrons` |
| `loading`     | `domain`, quiet `lattice` loading (constant or per-position velocity), `ball`/`ellipsoid` masks, `radial_velocity`, `inflow_x` injector, `quiet_maxwellian` (the same stratified velocity set in every cell; optional flux tubes and weighting toward v_x = 0), `gridded_maxwellian` (the same with v_x on a uniform grid, for resonances), `gaussian` and `maxwellian` (private generator, reproducible) |
| `em_field`    | uniform fields, dipoles, `planet_dipole_imf` (divergence-free dipole + IMF, solid absorbing body), `from_potential`, `coil_potential`, `in_body` |
| `callbacks`   | `install` (zero-gradient boundaries by default), `on_begin`, `on_end`, `on_moved` |
| `monitor`     | `install` (max\|B\|, max/min NP, max\|UP\| to `monitor.txt`), `group_moments`, `time_step` (advection, sound, gyration and whistler limits) |
| `verify`      | `start`, `check`, `check_close`, `check_previous` (regression against an earlier run), `info`, `at_last_step`, `finish`, `fit_slope` and field helpers |
| `linear`      | complex arithmetic, plasma dispersion function `Z`, parallel kinetic dispersion `parallel_D`, root finders (`solve`, `parallel_root`, `fastest`), `shear_mode` (compressible KH eigenvalue) |
| `parallel_instability` | `run`: a kinetic instability along B0 in a periodic 1D box, growth and frequency vs `linear` |
| `shock`       | `rankine_hugoniot`, `precursor_k` (standing whistler), `run`: a quasi-1D piston-driven shock, Rankine-Hugoniot checks from the measured fluxes |
| `reconnection`| `box` (2.5D sheet box), `set_B` from Az, `resistivity` (static cell eta: background, gaussian at the X line, walls; optional hyper-resistivity), `flux`, `quadrupole`, `upstream`, `track` (flux, rate and Hall-field series, standard checks) |
| `bound_cond`, `cgs`, `print_mpi` | helpers of the other modules: zero-gradient boundaries, CGS constants, printing |

## Notes for new cases

* Time step: `monitor.time_step{sp, h, V, B_max, Te}`. The default
  field step is one RK4 step, stable for w tau/2 < 2.8. A cell resistivity
  damps the grid-scale noise and sets the density floor of `Local_CFL`: set `pic_parameters.resistivity =
  plasma.cell_resistivity(sp, h, 0.25)` (cell magnetic Reynolds number 4)
  in any case with strong compressions, and keep tau under the damped
  whistler limit, tau Wci < alpha/(2 (di/h)^3) for a warm plasma at rest
  (max w^2/s^2 = 4 (di/h)^2 of the discrete scheme, the bound Local_CFL
  uses; KELVIN_HELMHOLTZ keeps the older 0.8 alpha/(6 (di/h)^3)).
* Where that eta is too large for the physics (a current sheet diffuses in
  ~lambda^2/D), use `field_substeps` instead: tau from the particles alone,
  n from the fastest grid whistler, n >= 1.5 w_max tau/(2 * 2.8) with
  w_max = 4 (di/h)^2 (n0/n_min) (B_max/B0) Wci: the fastest whistler of the
  discrete scheme, reached for B along a grid axis at k = (pi/h, 0, 0)
  (4 cos(phi) (di/h)^2 for B tilted by phi < 37 deg in a grid plane,
  3 (di/h)^2 for B along a diagonal; measured in
  04_VERIFICATION/WHISTLER_SUBSTEPS, where n = 5 is the smallest stable n
  for an axis and n = 4 already lets that mode grow, as the bound
  without the margin 1.5 predicts; `GridThreshold.Local_CFL` uses the
  same bound). The continuum estimate 12 (di/h)^2 (k_par k at the grid
  corner) is three times larger and asks for about four times the needed
  n. Add a small cell resistivity
  (alpha ~ 0.01) and, with reflecting walls, `wall_resistivity` (alpha
  0.25); where a flow carries a strong field out through open faces,
  `open_resistivity` (alpha 2). Even so a grid-scale mode grows at a field null
  (the centre of a current sheet) after some 40/Wci at alpha = 0.01, and
  sooner with less eta.
* A 2h mode along B has zero whistler frequency in the discrete Hall term
  (the face averages of J vanish at k h = pi), so neither the substeps nor
  a moderate eta stop it; it grows where reconnection outflows pile up the
  field (GEM_RECONNECTION, at any h). `hyper_resistivity` (D = 0.1 VA h^3)
  damps it at ~5 Wci and leaves the ion scale alone.
* `GridThreshold.Local_CFL` raises the density used by the field solver in
  rarefied, strongly magnetised cells (cavities, near a dipole) so that the
  Alfvén and the whistler limits (the RK4 bound with
  `field_substeps`, the higher resistively damped one without) hold there.
* A body (`em_field.planet_dipole_imf` marks its cells solid) needs a
  resistive layer round it: `pic_parameters.body_resistivity =
  plasma.cell_resistivity(sp, h, 2.0)` (see 03_DIPOLE/FLOW_ON_DIPOLE).
* The ion push takes v x B and the convection field -(U x B)/c from the same
  nodes (cell centres) with the same weights, U being the mean velocity
  deposited there, smoothed between neighbours as in Ohm's law. The force does not depend on the drift of the plasma and
  does no work: a cold plasma may drift across B for any time
  (04_VERIFICATION/FLOW_ACROSS_B).
* The ion push uses E - eta J: the resistive field is a friction between
  the electrons and the ions and does not accelerate the plasma as a whole.
* Use `plasma.save_planes` rather than whole-grid saves: a 3D grid dump every
  step quickly reaches gigabytes.
