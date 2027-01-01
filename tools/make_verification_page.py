#!/usr/bin/env python3
"""Build docs/verification.html from the outputs of the verification cases and the simulations.

Every case under sim/tasks/04_VERIFICATION writes, in its working directory,
  verification_result.txt   the checks (ok / FAIL / info lines and the verdict)
  lua_params.txt            the run parameters
  series_<name>.csv         the curves for the plots (verify.series)
CTest runs each case in <build>/tests/verification/<CASE>, so after
  ctest -C Release -L verification
the page is made by
  python tools/make_verification_page.py --runs <build>/tests/verification
With --exe the cases are run first (into --runs), e.g.
  python tools/make_verification_page.py --exe build/bin/Release/open-pic.exe --runs build/verification

The simulations (every other folder of sim/tasks) have no verdict; the page shows
their diagnostics (monitor.txt and the case's own tables) and their grid planes.
They are read from --sims/<CASE>, one working directory per case named after the
case folder (default build/sim_runs). With --exe --run-sims they are run there
first; full runs take from one to several tens of minutes each:
  python tools/make_verification_page.py --exe build/bin/Release/open-pic.exe --run-sims

The page is self-contained (inline data, CSS and JS, no network access).
"""

import argparse
import concurrent.futures
import csv
import datetime
import html
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CASES_DIR = ROOT / "sim" / "tasks" / "04_VERIFICATION"

# ---------------------------------------------------------------------------
# What each case shows. Descriptions stay free of measured numbers: those come
# from the run (the checks table and the info lines).
#
# series: file (series_<file>.csv), x / y columns, name, slot (categorical
# colour 1..4, the same hue for a quantity and its theory), style:
# line | dash | points. mode: "x" (crosshair) or "nearest" (parametric curves).
# Optional per series: "missing" (a y value that means no sample), "where"
# ((column, value): only the rows with that value, e.g. one phase of a run).

CASES = {
    "UNIFORM_EQUILIBRIUM": {
        "title": "Uniform equilibrium",
        "text": "A uniform plasma at rest in a uniform field B tilted to all grid axes, with uniform Te and "
                "η. This is an exact equilibrium of the hybrid model: curl B = 0, ∇Pe = 0, U = 0, hence E = "
                "0. Lattice loading of the particles makes the discrete state exact too, so any deviation "
                "must stay at round-off level.",
        "charts": [{
            "title": "Deviation from equilibrium",
            "ylabel": "max over interior cells, relative", "xlabel": "t·Ωci", "ylog": True,
            "series": [
                {"file": "deviation", "x": "t_Wci", "y": "dB_B0", "name": "|B − B0| / B0", "slot": 1},
                {"file": "deviation", "x": "t_Wci", "y": "dE_E", "name": "|E| / (VA·B0/c)", "slot": 2},
                {"file": "deviation", "x": "t_Wci", "y": "dUP_VA", "name": "|UP| / VA", "slot": 3},
                {"file": "deviation", "x": "t_Wci", "y": "dNP_n0", "name": "|NP − n0| / n0", "slot": 4},
            ],
            "refs": [{"y": 1e-10, "label": "tolerance for B and n: 10⁻¹⁰"}],
            "note": "Exact zeros have no place on a log axis: the line breaks there. They are in the data table.",
        }],
    },
    "FIELD_LOOP_DIVB": {
        "title": "Magnetic loop: div B = 0",
        "text": "A Gaussian magnetic loop in the x–y plane on top of B0 along z. The loop is set through Az "
                "at the Ez nodes, so its discrete divergence is exactly zero. The loop is not in equilibrium:"
                " the J×B force accelerates the plasma and the field changes. The Yee update B −= cτ·curl E "
                "keeps div B for any E, so div B must stay at round-off level while the field evolves "
                "noticeably.",
        "charts": [{
            "title": "div B and field change",
            "ylabel": "max over interior cells, in units of B0", "xlabel": "t·Ωci", "ylog": True,
            "series": [
                {"file": "divb", "x": "t_Wci", "y": "divB_h_B0", "name": "|div B|·h / B0", "slot": 1},
                {"file": "divb", "x": "t_Wci", "y": "dB_B0", "name": "|B − B(0)| / B0", "slot": 2},
            ],
            "refs": [{"y": 1e-12, "label": "div B tolerance: 10⁻¹²"}],
            "note": "The field changes by percents of B0, while div B stays 10–13 orders of magnitude smaller.",
        }],
    },
    "GYRATION_EXB": {
        "title": "Gyration and E×B drift",
        "text": "Two test ions (a proton, q/m = 1, and an alpha particle, q/m = 1/2) in uniform B along z and"
                " E along y. Their density is below the threshold, so they create no fields. In the drift "
                "frame vd = cE×B/B² the Boris scheme rotates the velocity by exactly 2·atan(Ωc τ/2) per step "
                "and keeps its magnitude, so the position after K steps is known exactly. The trajectories "
                "are cycloids drifting along x.",
        "charts": [
            {
                "title": "Trajectories in the x–y plane",
                "ylabel": "y / h", "xlabel": "x / h", "mode": "nearest", "equal": True,
                "series": [
                    {"file": "traj_proton", "x": "x_h", "y": "y_h", "t": "t_Wci", "name": "proton, run", "slot": 1},
                    {"file": "traj_proton", "x": "x_exact_h", "y": "y_exact_h", "t": "t_Wci", "name": "proton, exact",
                     "slot": 1, "style": "points", "every": 25},
                    {"file": "traj_alpha", "x": "x_h", "y": "y_h", "t": "t_Wci", "name": "alpha, run", "slot": 2},
                    {"file": "traj_alpha", "x": "x_exact_h", "y": "y_exact_h", "t": "t_Wci", "name": "alpha, exact",
                     "slot": 2, "style": "points", "every": 25},
                ],
                "note": "The origin is the initial gyration center. Dots are the exact solution of the Boris scheme "
                        "every 25 steps.",
            },
            {
                "title": "Position error against the exact solution",
                "ylabel": "max(|Δx|, |Δy|) / h", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "traj_proton", "x": "t_Wci", "y": "err_h", "name": "proton", "slot": 1},
                    {"file": "traj_alpha", "x": "t_Wci", "y": "err_h", "name": "alpha", "slot": 2},
                ],
                "refs": [{"y": 1e-9, "label": "tolerance 10⁻⁹"}],
                "note": "The error is accumulated round-off. Exact zeros are not drawn; they are in the data table.",
            },
        ],
    },
    "FLOW_ACROSS_B": {
        "title": "Flow across B, open boundaries",
        "text": "A cold uniform plasma moves at V = 4 VA across B. The exact state is the uniform field E = "
                "−V×B/c, in which the ions move straight. The plasma leaves through x_max (particles are "
                "retired) and enters through x_min (lattice layers are injected behind the front), so the "
                "initial load is replaced more than ten times during the run. The test covers open-boundary "
                "bookkeeping (retiring, slot reuse, injection) and that a cold plasma drifting across B "
                "stays stable: the deviations must remain at round-off for 100/Ωci.",
        "charts": [{
            "title": "Deviation from the exact drift state",
            "ylabel": "max over interior cells, relative", "xlabel": "t·Ωci", "ylog": True,
            "series": [
                {"file": "deviation", "x": "t_Wci", "y": "dB_B0", "name": "|B − B0| / B0", "slot": 1},
                {"file": "deviation", "x": "t_Wci", "y": "dE_E0", "name": "|E − E0| / E0", "slot": 2},
                {"file": "deviation", "x": "t_Wci", "y": "dUP_V", "name": "|UP − V| / V", "slot": 3},
                {"file": "deviation", "x": "t_Wci", "y": "dNP_n0", "name": "|NP − n0| / n0", "slot": 4},
            ],
            "refs": [{"y": 1e-7, "label": "tolerance 10⁻⁷"}],
            "note": "A cold lattice drifting across B is grid-unstable: round-off noise grows exponentially, but "
                    "by the end of the run it is still orders of magnitude below the tolerance.",
        }],
    },
    "RESISTIVE_DECAY": {
        "title": "Resistive decay of a force-free field",
        "text": "A force-free field B = b(0, sin kx, cos kx) in cold ions at rest. J is parallel to B, so there is "
                "no force, and the only electric field is η·J. The field decays as exp(−ηc²k²t/4π). η·J is the "
                "friction between electrons and ions, internal to the plasma: it must not accelerate the ions, "
                "which would otherwise reach 0.9 VA.",
        "charts": [{
            "title": "Field amplitude",
            "ylabel": "b / B0", "xlabel": "t·Ωci",
            "series": [
                {"file": "decay", "x": "t_Wci", "y": "b_B0", "name": "run", "slot": 1},
                {"file": "decay", "x": "t_Wci", "y": "b_theory", "name": "exact solution", "slot": 1, "style": "dash"},
            ],
        }],
    },
    "ISOTHERMAL_CURL_FREE": {
        "title": "Isothermal electrons: curl E = 0",
        "text": "A density bump n = n0·(1 + 2·exp(−r²/2s²)) at rest, Te = 10 eV, uniform B. The pressure term"
                " of Ohm's law E = −(kTe/e)·∇ln n is taken as the difference of ln n between neighbouring "
                "cells, that is, as a discrete potential gradient. So curl E vanishes to round-off and no "
                "spurious \"battery\" field B appears. The check runs after the first step.",
        "charts": [{
            "title": "E_x along a line through the bump center",
            "ylabel": "E_x / max continuum |E|", "xlabel": "(x − x_c) / h",
            "series": [
                {"file": "profile", "x": "x_h", "y": "Ex_over_Emax", "name": "run (cell faces)", "slot": 1, "style": "linepoints"},
                {"file": "profile", "x": "x_h", "y": "Ex_continuum_over_Emax", "name": "continuum −(kTe/e)·∂x ln n", "slot": 2, "style": "dash"},
            ],
            "note": "The line passes h/2 off the center in y and z. CIC smooths the density on the grid, so the "
                    "profile differs slightly from the continuum one.",
        }],
    },
    "ION_ACOUSTIC": {
        "title": "Ion acoustic wave",
        "text": "A small-amplitude standing density wave along B, cold ions, isothermal electrons, periodic "
                "boundaries on all axes. The wave oscillates as cos(ωt) with ω = k·c_s, c_s = √(ZkTe/mi). The"
                " scheme (difference gradient and CIC smoothing) lowers the frequency slightly, so the run is"
                " compared with the scheme dispersion. The frequency is measured from the zeros of the "
                "projection A(t) of the density perturbation on cos(kx).",
        "charts": [{
            "title": "Mode amplitude",
            "ylabel": "A(t) / A(0)", "xlabel": "t·Ωci",
            "series": [
                {"file": "mode", "x": "t_Wci", "y": "A_over_A0", "name": "run", "slot": 1},
                {"file": "mode", "x": "t_Wci", "y": "cos_scheme", "name": "cos(ωt), scheme dispersion", "slot": 2, "style": "dash"},
            ],
            "note": "Cold ions: no Landau damping, the amplitude is kept.",
        }],
    },
    "PARALLEL_WAVES": {
        "title": "Parallel waves: ion cyclotron (L) and whistler (R)",
        "text": "Both transverse modes with k ∥ B0 are loaded in one Gaussian packet. In units of Ωci, VA, di"
                " the hybrid model gives ω² = k²(1 − ω) for L and ω² = k²(1 + ω) for R. The frequency is the "
                "phase slope of the projection Z_s(t) = Σ(By + i·s·Bz)·e^(−ikx). The ion current goes through"
                " CIC scatter and gather, so the Hall splitting ω_R − ω_L is smaller on the grid than in the "
                "continuum. The run is compared with the scheme dispersion; the continuum curves are for "
                "reference.",
        "charts": [
            {
                "title": "Dispersion ω(k)",
                "ylabel": "ω / Ωci", "xlabel": "k·di",
                "series": [
                    {"file": "dispersion", "x": "k_di", "y": "wL_scheme", "name": "L, scheme", "slot": 1},
                    {"file": "dispersion", "x": "k_di", "y": "wL_continuum", "name": "L, continuum", "slot": 1, "style": "dash"},
                    {"file": "dispersion", "x": "k_di", "y": "wR_scheme", "name": "R, scheme", "slot": 2},
                    {"file": "dispersion", "x": "k_di", "y": "wR_continuum", "name": "R, continuum", "slot": 2, "style": "dash"},
                    {"file": "measured", "x": "k_di", "y": "wL", "name": "L, measured", "slot": 1, "style": "points"},
                    {"file": "measured", "x": "k_di", "y": "wR", "name": "R, measured", "slot": 2, "style": "points"},
                ],
                "note": "Dots are the frequencies measured in the run at k·di = 2π/16.",
            },
            {
                "title": "Phase advance",
                "ylabel": "−(φ(t) − φ(0)), rad", "xlabel": "t·Ωci",
                "series": [
                    {"file": "phase", "x": "t_Wci", "y": "phiL", "name": "L, run", "slot": 1},
                    {"file": "phase", "x": "t_Wci", "y": "phiL_scheme", "name": "L, scheme ω · t", "slot": 1, "style": "dash"},
                    {"file": "phase", "x": "t_Wci", "y": "phiR", "name": "R, run", "slot": 2},
                    {"file": "phase", "x": "t_Wci", "y": "phiR_scheme", "name": "R, scheme ω · t", "slot": 2, "style": "dash"},
                ],
            },
            {
                "title": "Mode amplitudes",
                "ylabel": "|Z(t)| / |Z(0)|", "xlabel": "t·Ωci",
                "series": [
                    {"file": "phase", "x": "t_Wci", "y": "ampL", "name": "L", "slot": 1},
                    {"file": "phase", "x": "t_Wci", "y": "ampR", "name": "R", "slot": 2},
                ],
                "refs": [{"y": 1.15, "label": "tolerance +15 %"}, {"y": 0.85, "label": "tolerance −15 %"}],
                "note": "Beats with period 2π/(ω_L + ω_R) come from a few percent of the other mode: the loaded "
                        "eigenvector is the continuum one, not the scheme one.",
            },
        ],
    },
    "ION_BEAM_INSTABILITY": {
        "title": "Resonant ion-ion beam instability",
        "text": "A cold core and a cold ion beam (1.5 % of the density, 10 VA) along B0 in a periodic box 128"
                " di long. Electrons cancel the beam current. The right-hand mode m = 2 is unstable: the beam"
                " ions see its frequency Doppler-shifted to −Ωci. The growth rate and the frequency come from"
                " the cubic dispersion relation (roots by the Durand–Kerner method). In the run γ is the "
                "slope of ln|Z_R| in the linear window and ω_r is the phase slope.",
        "charts": [{
            "title": "Growth of the m = 2 mode",
            "ylabel": "|δB| / B0", "xlabel": "t·Ωci", "ylog": True,
            "series": [
                {"file": "mode", "x": "t_Wci", "y": "ZR_B0", "name": "R polarization", "slot": 1},
                {"file": "mode", "x": "t_Wci", "y": "ZL_B0", "name": "L polarization", "slot": 2},
                {"file": "growth", "x": "t_Wci", "y": "theory_B0", "name": "linear theory, exp(γt)", "slot": 1, "style": "dash"},
            ],
            "band": {"file": "growth", "x": "t_Wci", "label": "fit window"},
            "note": "The theory line passes through the center of the fit window. The seed is a linearly "
                    "polarized field (equal R and L parts). The L mode does not grow.",
        }],
    },
    "WAVE_DISPERSION": {
        "title": "Alfvén / ion-cyclotron and whistler dispersion with polarization",
        "text": "Twelve eigenmodes along B0, k·di from 0.1 to 2.4, both polarizations, are loaded at once in "
                "a periodic box. Each mode is followed by its projection Z_s = Σ(By + i·s·Bz)·e^(−ikx), which "
                "selects one polarization and one direction. The frequency is the phase slope. The run is "
                "compared with the dispersion of the scheme (staggered differences and CIC weights) and with "
                "the continuum ω² = k²(1 ∓ ω).",
        "charts": [{
            "title": "Dispersion ω(k)",
            "ylabel": "ω / Ωci", "xlabel": "k·di",
            "series": [
                {"file": "dispersion", "x": "k_di", "y": "wL_scheme", "name": "L, scheme", "slot": 1},
                {"file": "dispersion", "x": "k_di", "y": "wL_continuum", "name": "L, continuum", "slot": 1, "style": "dash"},
                {"file": "dispersion", "x": "k_di", "y": "wR_scheme", "name": "R, scheme", "slot": 2},
                {"file": "dispersion", "x": "k_di", "y": "wR_continuum", "name": "R, continuum", "slot": 2, "style": "dash"},
                {"file": "measured", "x": "k_di", "y": "w", "name": "L, measured", "slot": 1, "style": "points", "where": ("polarisation", 1.0)},
                {"file": "measured", "x": "k_di", "y": "w", "name": "R, measured", "slot": 2, "style": "points", "where": ("polarisation", -1.0)},
            ],
        }],
    },
    "GRID_ANISOTROPY": {
        "title": "Grid anisotropy of the Alfvén / whistler dispersion",
        "text": "The parallel L and R waves of the dispersion test, now with B0 and k along the diagonal of the "
                "grid. The continuum is isotropic, so any difference from the frequencies along an axis at the "
                "same |k| comes from the grid. The measured frequencies are compared with the scheme dispersion "
                "along the diagonal and along an axis.",
        "charts": [{
            "title": "Frequencies along the diagonal",
            "ylabel": "ω / Ωci", "xlabel": "k·di",
            "series": [
                {"file": "measured", "x": "k_di", "y": "w_diagonal", "name": "measured (L and R)", "slot": 1, "style": "points"},
                {"file": "measured", "x": "k_di", "y": "w_diagonal_scheme", "name": "scheme, diagonal", "slot": 1},
                {"file": "measured", "x": "k_di", "y": "w_axis_scheme", "name": "scheme, along an axis", "slot": 2, "style": "dash"},
                {"file": "measured", "x": "k_di", "y": "w_continuum", "name": "continuum", "slot": 3, "style": "dash"},
            ],
            "mode": "nearest",
            "note": "The upper points are the R (whistler) branch, the lower ones the L (ion-cyclotron) branch.",
        }],
    },
    "EMIC_INSTABILITY": {
        "title": "Electromagnetic ion-cyclotron (EMIC) instability",
        "text": "Bi-Maxwellian protons with T⊥/T∥ = 3 and β∥ = 1 in a periodic box along B0. Left-hand "
                "ion-cyclotron waves grow through the cyclotron resonance of the hot perpendicular ions. The "
                "growth rate and frequency of the box mode are compared with the kinetic dispersion relation "
                "(plasma dispersion function). The waves scatter the ions in pitch angle until the plasma is "
                "near marginal stability; the field energy gained equals the ion energy lost.",
        "charts": [
            {
                "title": "Growth of the box mode",
                "ylabel": "|δB| / B0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "mode", "x": "t_Wci", "y": "Z_B0", "name": "mode along +k", "slot": 1},
                    {"file": "mode", "x": "t_Wci", "y": "Zopp_B0", "name": "mode along −k", "slot": 2},
                    {"file": "growth", "x": "t_Wci", "y": "theory_B0", "name": "linear theory", "slot": 1, "style": "dash"},
                ],
                "band": {"file": "growth", "x": "t_Wci", "label": "fit window"},
            },
            {
                "title": "Proton temperatures",
                "ylabel": "T / (m VA²)", "xlabel": "t·Ωci",
                "series": [
                    {"file": "moments", "x": "t_Wci", "y": "protons_Tperp", "name": "T⊥", "slot": 1},
                    {"file": "moments", "x": "t_Wci", "y": "protons_Tpar", "name": "T∥", "slot": 2},
                ],
            },
        ],
    },
    "FIREHOSE_INSTABILITY": {
        "title": "Parallel (proton) firehose instability",
        "text": "Protons with β∥ = 4 and T⊥/T∥ = 0.3, so β∥ − β⊥ is above the fluid firehose threshold 2, in a "
                "periodic box along B0. Right-hand waves along B0 grow; their growth rate and frequency are "
                "compared with the kinetic dispersion relation. The waves isotropize the protons until the "
                "plasma is near marginal stability.",
        "charts": [
            {
                "title": "Growth of the box mode",
                "ylabel": "|δB| / B0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "mode", "x": "t_Wci", "y": "Z_B0", "name": "mode along +k", "slot": 1},
                    {"file": "mode", "x": "t_Wci", "y": "Zopp_B0", "name": "mode along −k", "slot": 2},
                    {"file": "growth", "x": "t_Wci", "y": "theory_B0", "name": "linear theory", "slot": 1, "style": "dash"},
                ],
                "band": {"file": "growth", "x": "t_Wci", "label": "fit window"},
            },
            {
                "title": "Proton temperatures",
                "ylabel": "T / (m VA²)", "xlabel": "t·Ωci",
                "series": [
                    {"file": "moments", "x": "t_Wci", "y": "protons_Tpar", "name": "T∥", "slot": 1},
                    {"file": "moments", "x": "t_Wci", "y": "protons_Tperp", "name": "T⊥", "slot": 2},
                ],
            },
        ],
    },
    "ION_BEAM_NONRESONANT": {
        "title": "Non-resonant ion-ion beam instability",
        "text": "A warm proton core and a dense fast proton beam along B0; the electrons carry the return "
                "current. The left-hand branch turns unstable at short wavelengths: the beam ions are far from "
                "the cyclotron resonance, and the instability is driven by the return current. The growth rate "
                "and frequency of the fastest box mode are compared with the kinetic dispersion relation; the "
                "total ion momentum along B0 is conserved.",
        "charts": [
            {
                "title": "Growth of the box mode",
                "ylabel": "|δB| / B0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "mode", "x": "t_Wci", "y": "Z_B0", "name": "unstable polarization", "slot": 1},
                    {"file": "mode", "x": "t_Wci", "y": "Zopp_B0", "name": "opposite polarization", "slot": 2},
                    {"file": "growth", "x": "t_Wci", "y": "theory_B0", "name": "linear theory", "slot": 1, "style": "dash"},
                ],
                "band": {"file": "growth", "x": "t_Wci", "label": "fit window"},
            },
            {
                "title": "Beam slowing down",
                "ylabel": "u∥ / VA", "xlabel": "t·Ωci",
                "series": [
                    {"file": "moments", "x": "t_Wci", "y": "beam_u", "name": "beam", "slot": 1},
                    {"file": "moments", "x": "t_Wci", "y": "core_u", "name": "core", "slot": 2},
                ],
            },
        ],
    },
    "SHOCK_QUASI_PERPENDICULAR": {
        "title": "Supercritical quasi-perpendicular shock",
        "text": "A flow driven into a reflecting wall forms a shock with θBn = 85° above the first critical "
                "Mach number. A part of the incoming ions is reflected at the ramp. Checked: the Rankine–Hugoniot "
                "relations from the measured fluxes, the overshoot, the reflected ions and a thin ramp.",
        "charts": [
            {
                "title": "Shock profile",
                "ylabel": "n / n0, |B| / B0", "xlabel": "x / di",
                "series": [
                    {"file": "shock_profile", "x": "x_di", "y": "n", "name": "n", "slot": 1},
                    {"file": "shock_profile", "x": "x_di", "y": "B", "name": "|B|", "slot": 2},
                    {"file": "shock_profile", "x": "x_di", "y": "n_reflected", "name": "reflected ions", "slot": 3},
                ],
            },
            {
                "title": "Shock position",
                "ylabel": "distance from the wall / di", "xlabel": "t·Ωci",
                "series": [{"file": "shock_track", "x": "t_Wci", "y": "distance_di", "name": "shock", "slot": 1}],
            },
        ],
    },
    "SHOCK_1D_REFERENCE": {
        "title": "The same shock against an independent 1D code",
        "text": "The shock with θBn = 85° made strictly one-dimensional and compared with an independent 1D "
                "hybrid code (tools/hybrid_shock_1d.py) on the same grid: the shock speed, the downstream field, "
                "the overshoot, the ramp width and the reflected ions. In both codes the ions leave the ramp "
                "mostly along y, not specularly, and there is no extended foot.",
        "charts": [
            {
                "title": "Shock profile",
                "ylabel": "n / n0, |B| / B0", "xlabel": "x / di",
                "series": [
                    {"file": "shock_profile", "x": "x_di", "y": "n", "name": "n", "slot": 1},
                    {"file": "shock_profile", "x": "x_di", "y": "B", "name": "|B|", "slot": 2},
                    {"file": "shock_profile", "x": "x_di", "y": "n_reflected", "name": "reflected ions", "slot": 3},
                ],
            },
            {
                "title": "Shock position",
                "ylabel": "distance from the wall / di", "xlabel": "t·Ωci",
                "series": [{"file": "shock_track", "x": "t_Wci", "y": "distance_di", "name": "shock", "slot": 1}],
            },
        ],
    },
    "SHOCK_QUASI_PARALLEL": {
        "title": "Quasi-parallel shock",
        "text": "A flow driven into a reflecting wall forms a shock with θBn = 30°. Ions reflected or leaking "
                "from the ramp escape upstream along B and drive right-hand beam waves that steepen and convect "
                "back into the shock: a broad, unsteady transition with an extended upstream. Checked: the "
                "time-averaged Rankine–Hugoniot relations, upstream-moving ions in front of the shock and "
                "transverse waves there.",
        "charts": [
            {
                "title": "Shock profile",
                "ylabel": "n / n0, |B| / B0", "xlabel": "x / di",
                "series": [
                    {"file": "shock_profile", "x": "x_di", "y": "n", "name": "n", "slot": 1},
                    {"file": "shock_profile", "x": "x_di", "y": "B", "name": "|B|", "slot": 2},
                    {"file": "shock_profile", "x": "x_di", "y": "n_reflected", "name": "upstream-moving ions", "slot": 3},
                ],
            },
            {
                "title": "Shock position",
                "ylabel": "distance from the wall / di", "xlabel": "t·Ωci",
                "series": [{"file": "shock_track", "x": "t_Wci", "y": "distance_di", "name": "shock", "slot": 1}],
            },
        ],
    },
    "SHOCK_WHISTLER_PRECURSOR": {
        "title": "Oblique shock with a whistler precursor",
        "text": "A low-Mach shock with θBn = 45°. The fast mode is dispersive, so a whistler train stands in "
                "front of the ramp; in the shock frame its phase speed against the upstream flow equals u1, "
                "which fixes its wavenumber (cold Hall MHD). Checked: the Rankine–Hugoniot relations and the "
                "wavenumber of the precursor.",
        "charts": [
            {
                "title": "Shock profile",
                "ylabel": "n / n0, B / B0", "xlabel": "x / di",
                "series": [
                    {"file": "shock_profile", "x": "x_di", "y": "n", "name": "n", "slot": 1},
                    {"file": "shock_profile", "x": "x_di", "y": "B", "name": "|B|", "slot": 2},
                    {"file": "shock_profile", "x": "x_di", "y": "By", "name": "By", "slot": 3},
                ],
            },
            {
                "title": "Precursor spectrum in front of the ramp",
                "ylabel": "power of b_y", "xlabel": "k·di",
                "series": [{"file": "precursor_spectrum", "x": "k_di", "y": "power", "name": "power", "slot": 1}],
            },
        ],
    },
    "KELVIN_HELMHOLTZ_HALL": {
        "title": "Kelvin–Helmholtz: linear growth and Hall (FLR) asymmetry",
        "text": "Two shear layers of opposite vorticity in one run, B0 out of the flow plane. In ideal MHD the "
                "layers are mirror images; the ion kinetic response (finite Larmor radius) makes the layer "
                "with ω·B < 0 grow faster. The growth rates are compared with the compressible shear-layer "
                "eigenproblem, and the layer with ω·B < 0 must grow faster; the ratio of the two rates is only "
                "compared with an earlier run (a regression check).",
        "charts": [{
            "title": "Mode amplitudes of the two layers",
            "ylabel": "amplitude / seed", "xlabel": "t·Ωci", "ylog": True,
            "series": [
                {"file": "kh_layers", "x": "t_Wci", "y": "A_lower", "name": "lower layer (ω·B < 0)", "slot": 1},
                {"file": "kh_layers", "x": "t_Wci", "y": "A_upper", "name": "upper layer (ω·B > 0)", "slot": 2},
            ],
        }],
    },
    "KELVIN_HELMHOLTZ_PAIRING": {
        "title": "Kelvin–Helmholtz: vortex pairing",
        "text": "One shear layer in a box two fastest wavelengths long. The m = 2 mode rolls up into two "
                "vortices; the weaker subharmonic m = 1 then displaces them, and they merge into one vortex. "
                "Checked: the linear rates of both modes against the eigenproblem, the energy passing from m = 2 "
                "to m = 1, and the growth of the layer thickness after the merger.",
        "charts": [
            {
                "title": "Mode amplitudes",
                "ylabel": "amplitude / seed", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "kh_pairing", "x": "t_Wci", "y": "A2", "name": "m = 2 (two vortices)", "slot": 1},
                    {"file": "kh_pairing", "x": "t_Wci", "y": "A1", "name": "m = 1 (subharmonic)", "slot": 2},
                ],
            },
            {
                "title": "Layer thickness",
                "ylabel": "momentum thickness / di", "xlabel": "t·Ωci",
                "series": [{"file": "kh_pairing", "x": "t_Wci", "y": "theta_di", "name": "θ", "slot": 1}],
            },
        ],
    },
    "OBLIQUE_WAVES": {
        "title": "Oblique fast, Alfvén and slow waves",
        "text": "Three eigenmodes of the linearized hybrid scheme (cold ions, isothermal electrons, Hall term) "
                "propagating obliquely to B0 in a periodic plane: a fast, an Alfvén (shear, ion-cyclotron) and a "
                "slow wave, loaded together with their full eigenvectors. Each mode is followed by its projection "
                "on the eigenvector component with the largest amplitude. The frequency is the phase slope; it is "
                "compared with the dispersion of the scheme and with the Hall-MHD continuum (a cubic in ω²). The "
                "amplitudes must stay constant.",
        "charts": [
            {
                "title": "Mode amplitudes",
                "ylabel": "A(t) / A(0)", "xlabel": "t·Ωci",
                "series": [
                    {"file": "amplitudes", "x": "t_Wci", "y": "fast", "name": "fast", "slot": 1},
                    {"file": "amplitudes", "x": "t_Wci", "y": "Alfven", "name": "Alfvén", "slot": 2},
                    {"file": "amplitudes", "x": "t_Wci", "y": "slow", "name": "slow", "slot": 3},
                ],
            },
            {
                "title": "Frequencies",
                "ylabel": "ω / Ωci", "xlabel": "mode (kx, ky) index",
                "series": [
                    {"file": "measured", "x": "mx", "y": "w", "name": "measured", "slot": 1, "style": "points"},
                    {"file": "measured", "x": "mx", "y": "w_scheme", "name": "scheme", "slot": 2, "style": "points"},
                    {"file": "measured", "x": "mx", "y": "w_continuum", "name": "Hall-MHD continuum", "slot": 3, "style": "points"},
                ],
                "mode": "nearest",
                "note": "The checks table lists each mode with its frequencies.",
            },
        ],
    },
    "TWO_ION_WAVES": {
        "title": "Parallel waves in a plasma with two kinds of ions",
        "text": "Cold protons and alpha particles, each with half of the charge, in a uniform field. The "
                "left-hand wave then has two branches: the lower one ends at the gyrofrequency of the alpha "
                "particles, the upper one starts at a cut-off between the two gyrofrequencies. The right-hand "
                "wave has one. Ten eigenmodes run at once, each with its own wavenumber. Checked: the frequency "
                "of every mode against the dispersion of the scheme, constant amplitudes, and a density equal to "
                "the sum of the ion densities weighted with the charge.",
        "charts": [
            {
                "title": "Left-hand waves",
                "ylabel": "ω / Ωci (protons)", "xlabel": "k·di",
                "series": [
                    {"file": "dispersion", "x": "k_di", "y": "lower_L", "name": "lower branch, continuum", "slot": 1},
                    {"file": "dispersion", "x": "k_di", "y": "upper_L", "name": "upper branch, continuum", "slot": 2},
                    {"file": "measured", "x": "k_di", "y": "w", "name": "measured", "slot": 3, "style": "points", "where": ("polarisation", 1.0)},
                ],
                "mode": "nearest",
                "refs": [{"y": 0.5, "label": "alpha gyrofrequency"}],
            },
            {
                "title": "Right-hand wave",
                "ylabel": "ω / Ωci (protons)", "xlabel": "k·di",
                "series": [
                    {"file": "dispersion", "x": "k_di", "y": "R", "name": "continuum", "slot": 1},
                    {"file": "measured", "x": "k_di", "y": "w", "name": "measured", "slot": 3, "style": "points", "where": ("polarisation", -1.0)},
                ],
                "mode": "nearest",
                "note": "Short waves are slower on the grid than in the continuum; the checks compare with the dispersion of the scheme.",
            },
            {
                "title": "Amplitude of the shortest wave of each branch",
                "ylabel": "A(t) / A(0)", "xlabel": "t·Ωci",
                "series": [
                    {"file": "amplitude", "x": "t_Wci", "y": "Lo8", "name": "lower L, m = 8", "slot": 1},
                    {"file": "amplitude", "x": "t_Wci", "y": "Up16", "name": "upper L, m = 16", "slot": 2},
                    {"file": "amplitude", "x": "t_Wci", "y": "R16", "name": "R, m = 16", "slot": 3},
                ],
                "refs": [{"y": 1.05, "label": "tolerance +5 %"}, {"y": 0.95, "label": "tolerance −5 %"}],
            },
        ],
    },
    "CP_ALFVEN_NONLINEAR": {
        "title": "Finite-amplitude circularly polarized Alfvén wave",
        "text": "A circularly polarized wave along B0 is an exact nonlinear solution of the hybrid equations "
                "with cold ions: |δB| is uniform, so the magnetic pressure has no gradient and no harmonics or "
                "density perturbation are driven. The wave is loaded with a large amplitude; it must keep its "
                "amplitude and its dispersion-relation frequency, and the density and higher harmonics must stay "
                "at the noise level.",
        "charts": [
            {
                "title": "Amplitude and spurious modes",
                "ylabel": "relative value", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "amplitude", "x": "t_Wci", "y": "amp", "name": "wave amplitude A / A(0)", "slot": 1},
                    {"file": "amplitude", "x": "t_Wci", "y": "harm_max", "name": "largest other harmonic / wave", "slot": 2},
                    {"file": "amplitude", "x": "t_Wci", "y": "dn_max", "name": "max |δn| / n0", "slot": 3},
                ],
            },
            {
                "title": "Energy",
                "ylabel": "W / W(0)", "xlabel": "t·Ωci",
                "series": [{"file": "amplitude", "x": "t_Wci", "y": "W_total", "name": "total energy", "slot": 1}],
            },
        ],
    },
    "PARAMETRIC_DECAY": {
        "title": "Parametric decay instability",
        "text": "A large-amplitude circularly polarized Alfvén pump in a low-β plasma decays into a forward ion "
                "acoustic wave and a backward Alfvén wave. The growth rates and frequencies of the density modes "
                "near the fastest-growing wavenumber are compared with the kinetic-free dispersion relation of the "
                "decay (tools/parametric_decay_theory.py); the pump depletes as the daughter waves grow.",
        "charts": [
            {
                "title": "Density modes",
                "ylabel": "|δn_m| / n0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "density_modes", "x": "t_Wci", "y": "n11", "name": "m = 11", "slot": 1},
                    {"file": "density_modes", "x": "t_Wci", "y": "n12", "name": "m = 12", "slot": 2},
                    {"file": "density_modes", "x": "t_Wci", "y": "n13", "name": "m = 13", "slot": 3},
                    {"file": "density_modes", "x": "t_Wci", "y": "n14", "name": "m = 14", "slot": 4},
                ],
            },
            {
                "title": "Pump and backward daughter wave",
                "ylabel": "|δB_m| / B0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "field_modes", "x": "t_Wci", "y": "b8", "name": "pump, m = 8", "slot": 1},
                    {"file": "field_modes", "x": "t_Wci", "y": "bm5", "name": "daughter, m = −5", "slot": 2},
                ],
            },
            {
                "title": "Growth rate of the density modes",
                "ylabel": "γ / Ωci", "xlabel": "mode m",
                "series": [
                    {"file": "measured", "x": "m", "y": "gamma", "name": "measured", "slot": 1, "style": "points"},
                    {"file": "measured", "x": "m", "y": "gamma_theory", "name": "theory", "slot": 1, "style": "dash"},
                ],
            },
        ],
    },
    "ION_LANDAU_DAMPING": {
        "title": "Ion Landau damping of an ion acoustic wave",
        "text": "A standing ion acoustic wave in a plasma with Maxwellian ions and isothermal electrons, "
                "Te/Ti = 1 so the damping is strong. The amplitude A(t) of the density projection on cos(kx) is "
                "compared with the exact solution of the linear Vlasov initial-value problem (all poles of the "
                "kinetic dispersion function, tools/ion_landau_theory.py); the frequency and damping rate are "
                "measured from the zeros and extrema of A(t) and compared with the least-damped pole.",
        "charts": [{
            "title": "Damped mode amplitude",
            "ylabel": "A(t) / A(0)", "xlabel": "t·k·c_s",
            "series": [
                {"file": "mode", "x": "t_kcs", "y": "A_over_A0", "name": "run", "slot": 1},
                {"file": "mode", "x": "t_kcs", "y": "exact", "name": "linear Vlasov solution", "slot": 2, "style": "dash"},
            ],
        }],
    },
    "MIRROR_INSTABILITY": {
        "title": "Mirror instability",
        "text": "Bi-Maxwellian protons with T⊥/T∥ = 1.7 and β∥ = 5, above the mirror threshold, in a periodic "
                "box whose wave vectors make 63° with B0. Non-propagating compressive modes grow in which δB∥ "
                "and the density are in antiphase. The parallel ion-cyclotron instability, which outgrows the "
                "mirror mode at these parameters, needs k along B0 and cannot grow in this box. The growth "
                "rates of four box modes are compared with the hybrid kinetic linear theory (bi-Maxwellian "
                "ions, massless electrons, tools/mirror_theory.py); they agree within 1 to 10 %. The "
                "protons are a quiet start on a uniform v∥ grid, which resolves the transit resonance at v∥ = 0 "
                "that drives the mode; the waves reduce the anisotropy.",
        "charts": [
            {
                "title": "Growth of the box modes",
                "ylabel": "|δB∥| / B0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "amplitudes", "x": "t_Wci", "y": "dBpar_m3", "name": "m = 3", "slot": 1},
                    {"file": "amplitudes", "x": "t_Wci", "y": "dBpar_m5", "name": "m = 5", "slot": 2},
                    {"file": "amplitudes", "x": "t_Wci", "y": "dBpar_m7", "name": "m = 7", "slot": 3},
                    {"file": "amplitudes", "x": "t_Wci", "y": "dBpar_m9", "name": "m = 9", "slot": 4},
                ],
            },
            {
                "title": "Growth rate",
                "ylabel": "γ / Ωci", "xlabel": "k·di",
                "series": [
                    {"file": "measured", "x": "k_di", "y": "gamma", "name": "measured", "slot": 1, "style": "points"},
                    {"file": "measured", "x": "k_di", "y": "gamma_theory", "name": "kinetic theory", "slot": 1, "style": "dash"},
                ],
            },
            {
                "title": "Anisotropy",
                "ylabel": "T⊥ / T∥", "xlabel": "t·Ωci",
                "series": [{"file": "anisotropy", "x": "t_Wci", "y": "Tperp_over_Tpar", "name": "protons", "slot": 1, "style": "points"}],
            },
        ],
    },
    "ORSZAG_TANG": {
        "title": "Orszag–Tang vortex",
        "text": "The Orszag–Tang vortex in a periodic plane with a guide field, at a scale of a few di. The "
                "kinetic and magnetic energies are compared with a pseudo-spectral Hall-MHD reference with the "
                "same resistivity (tools/hall_mhd_reference.py). The energy budget counts the ion energy, the "
                "field, the isothermal electron free energy and the Ohmic loss.",
        "charts": [
            {
                "title": "Energies",
                "ylabel": "energy / E0", "xlabel": "t·Ωci",
                "series": [
                    {"file": "ot_energy", "x": "t_Wci", "y": "K_E0", "name": "kinetic", "slot": 1},
                    {"file": "ot_energy", "x": "t_Wci", "y": "K_ref", "name": "kinetic, Hall MHD", "slot": 1, "style": "dash"},
                    {"file": "ot_energy", "x": "t_Wci", "y": "W_E0", "name": "magnetic", "slot": 2},
                    {"file": "ot_energy", "x": "t_Wci", "y": "W_ref", "name": "magnetic, Hall MHD", "slot": 2, "style": "dash"},
                ],
            },
            {
                "title": "Energy budget",
                "ylabel": "E_tot / E0", "xlabel": "t·Ωci",
                "series": [{"file": "ot_energy", "x": "t_Wci", "y": "Etot_E0", "name": "total, Ohmic loss included", "slot": 1}],
            },
        ],
    },
    "DECAYING_TURBULENCE": {
        "title": "Decaying Alfvénic turbulence",
        "text": "Random large-scale velocity and magnetic perturbations (|k| ≤ 3 k0) in a periodic plane with "
                "a guide field decay into a cascade. The energies, the share of the magnetic power at small "
                "scales and the shell spectrum at the end are compared with a pseudo-spectral Hall-MHD "
                "reference started from the same modes (tools/hall_mhd_reference.py --problem turb).",
        "charts": [
            {
                "title": "Energies",
                "ylabel": "energy / E0", "xlabel": "t·Ωci",
                "series": [
                    {"file": "turb_energy", "x": "t_Wci", "y": "K_E0", "name": "kinetic", "slot": 1},
                    {"file": "turb_energy", "x": "t_Wci", "y": "K_ref", "name": "kinetic, Hall MHD", "slot": 1, "style": "dash"},
                    {"file": "turb_energy", "x": "t_Wci", "y": "W_E0", "name": "magnetic", "slot": 2},
                    {"file": "turb_energy", "x": "t_Wci", "y": "W_ref", "name": "magnetic, Hall MHD", "slot": 2, "style": "dash"},
                ],
            },
            {
                "title": "Cascade: magnetic power at |k| > 3 k0",
                "ylabel": "share of the magnetic power", "xlabel": "t·Ωci",
                "series": [
                    {"file": "turb_energy", "x": "t_Wci", "y": "high_share", "name": "run", "slot": 1, "style": "points", "missing": -1.0},
                    {"file": "turb_energy", "x": "t_Wci", "y": "share_ref", "name": "Hall MHD", "slot": 1, "style": "dash"},
                ],
            },
            {
                "title": "Shell spectrum at the end",
                "ylabel": "share of the magnetic power", "xlabel": "|k| / k0", "ylog": True,
                "series": [
                    {"file": "turb_spectrum", "x": "k_k0", "y": "share", "name": "run", "slot": 1},
                    {"file": "turb_spectrum", "x": "k_k0", "y": "share_ref", "name": "Hall MHD", "slot": 1, "style": "dash", "missing": -1.0},
                ],
            },
        ],
    },
    "GEM_RECONNECTION": {
        "title": "GEM reconnection challenge",
        "text": "A Harris current sheet with a background and a small flux perturbation (Birn et al. 2001). "
                "The reconnected flux, its rate and the Hall quadrupole of the out-of-plane field are "
                "compared with published Vlasov, PIC and hybrid results. The massless isothermal electrons give "
                "no non-ideal electric field at the X line but η·J, so the onset time is not "
                "predicted: the X-line resistivity is chosen to reproduce the kinetic one (see the case header). A hyper-resistivity E = −η_h∇²J damps the grid-scale "
                "mode along B that the face-averaged Hall term leaves undamped; without it the run blows up.",
        "charts": [
            {
                "title": "Reconnected flux",
                "ylabel": "ψ / (B0·di)", "xlabel": "t·Ωci",
                "series": [{"file": "gem_flux", "x": "t_Wci", "y": "psi_B0di", "name": "ψ", "slot": 1}],
            },
            {
                "title": "Reconnection rate and Hall quadrupole",
                "ylabel": "B0·VA, B0", "xlabel": "t·Ωci",
                "series": [
                    {"file": "gem_flux", "x": "t_Wci", "y": "rate_B0VA", "name": "dψ/dt", "slot": 1},
                    {"file": "gem_flux", "x": "t_Wci", "y": "quad_B0", "name": "quadrupole amplitude", "slot": 2},
                ],
            },
        ],
    },
    "FORCE_FREE_RECONNECTION": {
        "title": "Force-free current sheet reconnection",
        "text": "The GEM box with a force-free sheet: the field rotates across the sheet at constant magnitude "
                "(Bx = B0·tanh, Bz = B0·sech), the density is uniform and the electrons carry the current along B. "
                "The sheet has to stay in equilibrium away from the X line. The reconnection itself is only "
                "compared with an earlier run of this engine (a regression check).",
        "charts": [
            {
                "title": "Equilibrium away from the X line",
                "ylabel": "relative deviation", "xlabel": "t·Ωci",
                "series": [
                    {"file": "ff_balance", "x": "t_Wci", "y": "dB_B0", "name": "|⟨|B|⟩/B0 − 1|", "slot": 1},
                    {"file": "ff_balance", "x": "t_Wci", "y": "dn_n0", "name": "|⟨n⟩/n0 − 1|", "slot": 2},
                ],
            },
            {
                "title": "Reconnected flux",
                "ylabel": "ψ / (B0·di)", "xlabel": "t·Ωci",
                "series": [{"file": "ff_flux", "x": "t_Wci", "y": "psi_B0di", "name": "ψ", "slot": 1}],
            },
            {
                "title": "Reconnection rate and out-of-plane field",
                "ylabel": "B0·VA, B0", "xlabel": "t·Ωci",
                "series": [
                    {"file": "ff_flux", "x": "t_Wci", "y": "rate_B0VA", "name": "dψ/dt", "slot": 1},
                    {"file": "ff_flux", "x": "t_Wci", "y": "max_dBz_B0", "name": "max |Bz − Bz(0)|", "slot": 2},
                ],
            },
        ],
    },
    "DIAMAGNETIC_CAVITY_3D": {
        "title": "3D diamagnetic cavity",
        "text": "A dense cold plasma cloud expands into a magnetized background in 3D. Its diamagnetic current "
                "expels the field: a magnetic cavity grows across B behind a compressed shell, stops near the "
                "magnetic stopping radius R_B (the field energy swept out equals the cloud kinetic energy) and "
                "collapses, while along B the cavity stretches. The cavity radius is where Bz recovers to B0/2.",
        "charts": [
            {
                "title": "Cavity radius",
                "ylabel": "R / R_B", "xlabel": "t·Ωci",
                "series": [
                    {"file": "cavity", "x": "t_Wci", "y": "R_perp_RB", "name": "across B", "slot": 1},
                    {"file": "cavity", "x": "t_Wci", "y": "R_par_RB", "name": "along B", "slot": 2},
                ],
                "refs": [{"y": 1.0, "label": "R_B"}],
            },
            {
                "title": "Field at the centre and in the shell",
                "ylabel": "B / B0", "xlabel": "t·Ωci",
                "series": [
                    {"file": "cavity", "x": "t_Wci", "y": "Bz_centre_B0", "name": "Bz at the centre", "slot": 1},
                    {"file": "cavity", "x": "t_Wci", "y": "max_B_B0", "name": "max |B|", "slot": 2},
                ],
            },
        ],
    },
    "MIRROR_SYMMETRY": {
        "title": "Symmetry of an exploding cloud",
        "text": "A ball of plasma explodes at the centre of a box in a uniform field. The equations keep three "
                "symmetries of this start: the mirror along B0, the inversion through the centre and the turn by "
                "90° about B0. The numerical solution must keep them to rounding in the whole box, walls "
                "included, while the cavity opens and cloud ions leave through the walls. The mirror x → −x "
                "alone is not a symmetry, because the Hall term follows the sign of B: its difference must be "
                "large, which shows that the comparison can see one.",
        "charts": [
            {
                "title": "Density difference between mirrored points",
                "ylabel": "max over the box, / n0", "xlabel": "t·Ωci", "ylog": True,
                "series": [
                    {"file": "symmetry", "x": "t_Wci", "y": "mirror_z_n", "name": "mirror z → −z", "slot": 1},
                    {"file": "symmetry", "x": "t_Wci", "y": "inversion_n", "name": "inversion r → −r", "slot": 2},
                    {"file": "symmetry", "x": "t_Wci", "y": "turn_n", "name": "turn by 90°", "slot": 3},
                    {"file": "symmetry", "x": "t_Wci", "y": "mirror_x_n", "name": "x → −x alone (not a symmetry)", "slot": 4},
                ],
                "refs": [{"y": 1e-9, "label": "tolerance"}],
            },
            {
                "title": "Weakest field in the cavity",
                "ylabel": "min Bz / B0", "xlabel": "t·Ωci",
                "series": [{"file": "symmetry", "x": "t_Wci", "y": "min_Bz", "name": "min Bz", "slot": 1}],
            },
        ],
    },
    "DIPOLE_IN_FLOW": {
        "title": "Magnetised body in a flow",
        "text": "A conducting body with a dipole field stands in a cold super-Alfvénic flow with a northward "
                "field: the set-up of the magnetosphere simulations at a smaller size. Exact checks: div B = 0, "
                "the field inside the body never changes, E = 0 on its faces, no ions inside it, the number of "
                "injected ions, and north–south symmetry. Flow checks: an undisturbed flow behind the entrance, "
                "compression ahead of the magnetopause, the momentum flux on the line to the sub-solar point, and "
                "the distance at which Bz reaches twice the dipole field of the pressure balance. Ions turn over "
                "a length comparable to that distance, so its tolerance is wide.",
        "charts": [
            {
                "title": "Density and field on the line towards the flow",
                "ylabel": "n / n0, Bz / B0", "xlabel": "distance from the centre of the body / r_s", "ylog": True,
                "series": [
                    {"file": "subsolar", "x": "distance_rs", "y": "n", "name": "n", "slot": 1},
                    {"file": "subsolar", "x": "distance_rs", "y": "Bz", "name": "Bz", "slot": 2},
                    {"file": "subsolar", "x": "distance_rs", "y": "Bz_no_flow", "name": "Bz without a flow (dipole + B0)", "slot": 2, "style": "dash"},
                ],
                "note": "r_s is the stand-off distance of the pressure balance; mean over the last third of the run.",
            },
            {
                "title": "Momentum flux on the same line",
                "ylabel": "(ρUx² + Bz²/8π) / ρ0·VA²", "xlabel": "distance from the centre of the body / r_s", "ylog": True,
                "series": [{"file": "subsolar", "x": "distance_rs", "y": "momentum_flux", "name": "momentum flux", "slot": 1}],
                "refs": [{"y": 4.5, "label": "incoming flow"}],
                "note": "Inside the magnetopause the curved field of the body carries part of the stress; the check ends there.",
            },
        ],
    },
    "WHISTLER_SUBSTEPS": {
        "title": "Whistler stability limit of the field sub-steps",
        "text": "With n field sub-steps per half step, RK4 amplifies a mode of frequency ω when ωτ/(2n) > 2√2. "
                "The fastest whistler of the discrete Hall operator is 4/h² (in di²Ωci) for B0 along an axis "
                "and 3/h² along the diagonal, not the continuum estimate 12/h². Each phase of the run follows "
                "one grid mode from noise; its growth rate per step is compared with the RK4 amplification.",
        "charts": [{
            "title": "Followed mode",
            "ylabel": "amplitude / start", "xlabel": "step of the phase", "ylog": True,
            "series": [
                {"file": "mode_amplitude", "x": "step", "y": "amplitude_over_start", "name": "axis, n = 4 (grows)", "slot": 1, "where": ("phase", 1.0)},
                {"file": "mode_amplitude", "x": "step", "y": "amplitude_over_start", "name": "axis, n = 5 (decays)", "slot": 2, "where": ("phase", 2.0)},
                {"file": "mode_amplitude", "x": "step", "y": "amplitude_over_start", "name": "diagonal, n = 4", "slot": 3, "where": ("phase", 5.0)},
                {"file": "mode_amplitude", "x": "step", "y": "amplitude_over_start", "name": "diagonal, n = 3 (grows)", "slot": 4, "where": ("phase", 6.0)},
            ],
        }],
    },
    "LOW_DENSITY_REGION": {
        "title": "Whistler limit in a rarefied region",
        "text": "The grid whistler frequency grows as the density falls, so field sub-steps chosen for the bulk "
                "plasma do not hold a rarefied slab. GridThreshold.Local_CFL raises the density the field "
                "solver uses there; GridThreshold.Min_Density only keeps it above the cutoff. The two phases of "
                "the run start from the same noise.",
        "charts": [{
            "title": "Noise in the field",
            "ylabel": "rms δB / start", "xlabel": "step of the phase", "ylog": True,
            "series": [
                {"file": "rms_dB", "x": "step", "y": "rms_over_start", "name": "Local_CFL", "slot": 1, "where": ("phase", 1.0)},
                {"file": "rms_dB", "x": "step", "y": "rms_over_start", "name": "Min_Density", "slot": 2, "where": ("phase", 2.0)},
            ],
        }],
    },
}

ORDER = ["UNIFORM_EQUILIBRIUM", "FIELD_LOOP_DIVB", "GYRATION_EXB", "FLOW_ACROSS_B", "RESISTIVE_DECAY",
         "ISOTHERMAL_CURL_FREE", "ION_ACOUSTIC", "ION_LANDAU_DAMPING", "PARALLEL_WAVES", "WAVE_DISPERSION",
         "GRID_ANISOTROPY", "OBLIQUE_WAVES", "TWO_ION_WAVES", "CP_ALFVEN_NONLINEAR", "PARAMETRIC_DECAY",
         "EMIC_INSTABILITY", "FIREHOSE_INSTABILITY", "MIRROR_INSTABILITY", "ION_BEAM_INSTABILITY",
         "ION_BEAM_NONRESONANT",
         "GEM_RECONNECTION", "FORCE_FREE_RECONNECTION",
         "SHOCK_QUASI_PERPENDICULAR", "SHOCK_1D_REFERENCE", "SHOCK_QUASI_PARALLEL",
         "SHOCK_WHISTLER_PRECURSOR",
         "DIAMAGNETIC_CAVITY_3D", "MIRROR_SYMMETRY", "DIPOLE_IN_FLOW",
         "ORSZAG_TANG", "DECAYING_TURBULENCE", "KELVIN_HELMHOLTZ_HALL",
         "KELVIN_HELMHOLTZ_PAIRING", "WHISTLER_SUBSTEPS", "LOW_DENSITY_REGION"]

# ---------------------------------------------------------------------------
# Simulations (sim/tasks/* except 04_VERIFICATION). They have no verdict: the
# page shows what they write. Full runs go to --sims/<CASE> (the case folder
# name), e.g. python tools/make_verification_page.py --exe <exe> --run-sims.
#
# charts: tables of numbers with '#' comments. file, x (column), series
# [(column, name, slot, style)]; "missing": a value meaning no data;
# "blocks": n draws column y of n of the "# t*Wci = ..." blocks of the file.
# planes: grid planes <group>_<axis>_<node>_grd_<step>.dat for axis in
# "axes"; quantities (group, column, label, kind) with kind seq | div.

SIM_GROUPS = {
    "01_BASELINE": "Baseline: expanding clouds",
    "02_BG_FLOW": "Background flow",
    "03_DIPOLE": "Bodies in a flow",
    "05_COLLIDING_BEAMS": "Colliding plasmoids",
    "06_MAGNETIZED_FLOWS": "Magnetised flows",
    "07_SHOCKS": "Shocks",
    "08_PERIODIC": "Periodic boxes",
}

MONITOR = [
    {"title": "Field and density extremes", "ylabel": "ratio to the background value", "xlabel": "t·Ωci",
     "file": "monitor.txt", "x": 1,
     "series": [(2, "max |B| / B0", 1), (3, "max NP / n0", 2), (4, "min NP / n0", 3)]},
    {"title": "Fastest ion flow", "ylabel": "max |UP| / VA", "xlabel": "t·Ωci",
     "file": "monitor.txt", "x": 1, "series": [(5, "max |UP| / VA", 1)]},
]

NP, B = ("all", "NP", "Ion density NP / n0", "seq"), ("all", "B", "|B| / B0", "seq")
BZ = ("all", "Bz", "Bz / B0", "div")

SIMS = {
    "CLOUD_EXPANSION": {
        "group": "01_BASELINE", "title": "Cloud expansion",
        "text": "A dense ball of plasma (10 n0) expands at 2 VA into a cold background at rest in a uniform "
                "field along z. Across B the cloud pushes the field out into a magnetic cavity with a "
                "compressed shell and stops near the magnetic stopping radius R_B; along B it keeps flying. "
                "The x–y plane is across the field, the x–z plane contains it.",
        "charts": MONITOR,
        "planes": {"axes": ["z", "y"], "quantities": [NP, B, ("cloud", "NP", "Cloud ion density / n0", "seq")]},
    },
    "TWO_SPECIES_EXPANSION": {
        "group": "01_BASELINE", "title": "Two-species expansion",
        "text": "The same expanding cloud made of protons and C4+ ions with the same initial velocity "
                "profile. The light protons are stopped and turned at the edge of the cavity, the carbon "
                "ions, which carry most of the energy, run ahead of them across B; along B both species "
                "keep flying. The sizes of the two species show the separation.",
        "charts": MONITOR + [
            {"title": "Size of each species", "ylabel": "rms size [di]", "xlabel": "t·Ωci",
             "file": "groups.txt", "x": 0,
             "series": [(1, "protons, across B (x)", 1), (2, "protons, along B (z)", 1, "dash"),
                        (4, "C4+, across B (x)", 2), (5, "C4+, along B (z)", 2, "dash")]},
            {"title": "Mean speed of each species", "ylabel": "⟨|v|⟩ / VA", "xlabel": "t·Ωci",
             "file": "groups.txt", "x": 0, "series": [(3, "protons", 1), (6, "C4+", 2)]},
        ],
        "planes": {"axes": ["z", "y"], "quantities": [("proton", "NP", "Proton density / n0", "seq"),
                                                     ("carbon", "NP", "C4+ density / n0", "seq"), B]},
    },
    "ARTIFICIAL_COMET": {
        "group": "02_BG_FLOW", "title": "Artificial comet",
        "text": "A model of the AMPTE barium releases. A neutral barium cloud expands and is photo-ionised; "
                "the new Ba+ ions are picked up by a flow at 2 VA across B. The mass loading slows the flow, "
                "the field piles up ahead of the cloud and drapes round it, and a diamagnetic cavity forms "
                "while the barium is dense. The heavy ions do not gyrate within the box: the cloud as a "
                "whole is pushed by the deflected flow, sideways (y) as well as downstream (x).",
        "charts": MONITOR + [
            {"title": "Ionised barium", "ylabel": "ions born / N_Ba", "xlabel": "t·Ωci",
             "file": "comet.txt", "x": 0, "series": [(1, "ions born / N_Ba", 1)]},
            {"title": "Motion of the barium cloud", "ylabel": "centroid − release point [di]",
             "xlabel": "t·Ωci", "file": "comet.txt", "x": 0,
             "series": [(2, "x (downstream)", 1), (3, "y (pick-up E)", 2), (4, "z (along B)", 3)]},
        ],
        "planes": {"axes": ["z", "y"], "quantities": [("barium", "NP", "Barium ion density / n0", "seq"), NP, B]},
    },
    "CLOUD_IN_FLOW": {
        "group": "02_BG_FLOW", "title": "Cloud in a flow",
        "text": "A dense cloud expands into a background that flows at 2 VA across B. The flow piles the "
                "field up on the upstream side of the cavity, with a bow wave ahead of it, drapes the field "
                "lines round the cavity and drags the cloud ions downstream into a tail. With no flow this "
                "is the cloud expansion above.",
        "charts": MONITOR,
        "planes": {"axes": ["z", "y"], "quantities": [NP, B, ("cloud", "NP", "Cloud ion density / n0", "seq")]},
    },
    "CLOUD_ALONG_FLOW": {
        "group": "02_BG_FLOW", "title": "Cloud in a flow along the field",
        "text": "A dense cloud expands at 6 VA into a background that streams at 2 VA along B. The undisturbed "
                "flow carries no electric field, since U × B = 0. The cloud pushes the field lines apart, and "
                "the changing field induces an electric field that closes on itself round the x axis: in the "
                "x–z plane its component Ey has opposite signs on the two sides of the axis. Along B nothing "
                "holds the cloud, and it stretches towards both ends of the box. The rise of max |B| at the very "
                "end is on the axis, in the upstream part of the cloud, as the cloud reaches the ends of the box.",
        "charts": MONITOR,
        "planes": {"axes": ["y", "x"], "quantities": [("all", "Ey", "Vortex electric field Ey / (VA·B0/c)", "div"),
                                                     NP, B, ("cloud", "NP", "Cloud ion density / n0", "seq")]},
    },
    "FLOW_ON_DIPOLE": {
        "group": "03_DIPOLE", "title": "Closed mini-magnetosphere",
        "text": "A super-Alfvénic flow (2 VA) with a northward field meets a conducting body with a dipole "
                "whose stand-off distance is twice the body radius. The dipole and the ambient field are "
                "parallel on the dayside: the magnetosphere is closed. A bow shock stands ahead of it, the "
                "flow is deflected round the cavity and a wake forms behind it. The x–z plane is the "
                "meridian of the dipole.",
        "charts": MONITOR,
        "planes": {"axes": ["y", "z"], "quantities": [NP, B, BZ]},
    },
    "MOON_IN_WIND": {
        "group": "03_DIPOLE", "title": "Moon in the wind",
        "text": "An unmagnetised absorbing body in a flow at 3 VA, with the field at 45° to the flow in the "
                "x–z plane. Ions that hit the dayside are absorbed and a void forms behind the body. "
                "Isothermal electrons refill it along the field at about the sound speed, so the wake "
                "closes some 6 R behind the body. In the void the grid density is the density floor of "
                "the field solver; the wake profile is counted from the particles.",
        "charts": MONITOR + [
            {"title": "Density in the wake at the end of the run", "ylabel": "ion density / n0",
             "xlabel": "(x − x_c) / R", "file": "wake.txt", "x": 0, "series": [(1, "n_i / n0", 1)],
             "note": "Counted from the particles in a tube |y − y_c|, |z − z_c| ≤ R/2 round the axis."},
        ],
        "planes": {"axes": ["y", "z"], "quantities": [NP, B]},
    },
    "OPEN_MAGNETOSPHERE": {
        "group": "03_DIPOLE", "title": "Open magnetosphere",
        "text": "The closed magnetosphere above, but in a southward field. On the dayside the dipole and "
                "the ambient field are antiparallel: the magnetopause is a current sheet with a magnetic "
                "null on the x axis, and the field lines reconnect there and again in the tail. The null "
                "is followed in time; Bz changes sign across it.",
        "charts": MONITOR + [
            {"title": "Dayside magnetic null", "ylabel": "(x_null − x_c) / R", "xlabel": "t·Ωci",
             "file": "null.txt", "x": 0, "missing": -1, "series": [(1, "null on the x axis", 1)],
             "note": "Gaps: no null on the dayside x axis at that time."},
        ],
        "planes": {"axes": ["y", "z"], "quantities": [BZ, NP, B]},
    },
    "MAGNETOSPHERE_FORMATION": {
        "group": "03_DIPOLE", "title": "Magnetosphere formation",
        "text": "A dipole at rest in a tenuous plasma without an ambient field; the wind enters at 3 VA and its "
                "front carries the interplanetary field with it. The run shown has the southward field "
                "(OPIC_IMF = -1, the default). The front reaches the dipole and compresses its dayside, a bow "
                "shock forms ahead of it and the night side is drawn out into a tail. Bz changes sign at the "
                "dayside magnetopause, where the two fields are antiparallel, and again in moving patches of "
                "the tail. The x–z plane contains the wind and the dipole axis.",
        "charts": [MONITOR[1]],   # the extremes of B and NP are those of the cells at the body
        "planes": {"axes": ["y"], "quantities": [NP, BZ + (4,), B]},
    },
    "HEADON": {
        "group": "05_COLLIDING_BEAMS", "title": "Head-on plasmoids",
        "text": "Two dense plasmoids move towards each other at ±2 VA across B through a background at "
                "rest. They are too dense to be stopped by the field: they polarise and drift on, pushing "
                "compressed field ahead of them. The compressions meet at the centre, the collisionless "
                "plasmoids interpenetrate and the field relaxes behind them.",
        "charts": MONITOR,
        "planes": {"axes": ["z", "y"], "quantities": [NP, B, ("left", "NP", "Left plasmoid density / n0", "seq"),
                                                     ("right", "NP", "Right plasmoid density / n0", "seq")]},
    },
    "JET_ACROSS_B": {
        "group": "06_MAGNETIZED_FLOWS", "title": "Jet across B",
        "text": "A dense jet (4 n0, radius 3 di, 2 VA) is injected across the field. It crosses B by "
                "polarisation drift, but the field lines through it also thread the background along z: "
                "the jet launches Alfvén wings that carry its momentum away, and it stops within a "
                "distance set by this drag rather than by the gyroradius. The stopped jet ions spread in "
                "y while the jet stays narrow in z.",
        "charts": MONITOR + [
            {"title": "Jet ions along the path", "ylabel": "N / (N injected per di)", "xlabel": "x / di",
             "file": "jet.txt", "x": 0, "y": 1, "blocks": 4},
            {"title": "Jet speed along the path", "ylabel": "⟨vx⟩ / V", "xlabel": "x / di",
             "file": "jet.txt", "x": 0, "y": 4, "blocks": 4},
        ],
        "planes": {"axes": ["z", "y"], "quantities": [("jet", "NP", "Jet ion density / n0", "seq"), NP, B]},
    },
    "MAGNETIC_NOZZLE": {
        "group": "06_MAGNETIZED_FLOWS", "title": "Magnetic nozzle",
        "text": "A dense plasma ball explodes on the axis of a current loop, just downstream of the coil "
                "plane. The part moving upstream meets the stronger converging field near the coil and is "
                "turned back, and the cloud leaves along +z where the field opens. The efficiency η is "
                "the axial momentum of the cloud over the momentum it started with: 1/2 for specular "
                "reflection of the upstream half, 1 for a perfect nozzle.",
        "charts": MONITOR + [
            {"title": "Nozzle efficiency", "ylabel": "η = Σ m vz / Σ m |v0|", "xlabel": "t·Ωci",
             "file": "nozzle.txt", "x": 0, "series": [(4, "η", 1)],
             "refs": [{"y": 0.5, "label": "specular reflection of the upstream half"}]},
            {"title": "Cloud centroid", "ylabel": "z_centroid − z_explosion [di]", "xlabel": "t·Ωci",
             "file": "nozzle.txt", "x": 0, "series": [(2, "centroid", 1)]},
        ],
        "planes": {"axes": ["y", "z"], "quantities": [("cloud", "NP", "Cloud ion density / n0", "seq"), B, NP]},
    },
    "PERPENDICULAR_SHOCK": {
        "group": "07_SHOCKS", "title": "Perpendicular shock",
        "text": "A nearly cold flow carrying B across it runs into a reflecting wall; a fast magnetosonic shock "
                "runs upstream from the wall. The box is quasi-1D (4 × 4 periodic cells across). The run "
                "log compares the measured compression and shock speed with Rankine–Hugoniot for γ = 2, "
                "5/3 and the cold limit; the Ohmic heat of the shock goes to the electrons, whose energy "
                "is not kept, so the measured values should come out near the cold limit.",
        "charts": MONITOR + [
            {"title": "Shock position", "ylabel": "distance from the wall [di]", "xlabel": "t·Ωci",
             "file": "shock.txt", "x": 0, "series": [(1, "shock", 1)]},
            {"title": "Density profiles", "ylabel": "NP / n0", "xlabel": "x / di",
             "file": "profiles.txt", "x": 0, "y": 1, "blocks": 4},
            {"title": "Field profiles", "ylabel": "Bz / B0", "xlabel": "x / di",
             "file": "profiles.txt", "x": 0, "y": 2, "blocks": 4},
        ],
        "planes": None,
    },
    "KELVIN_HELMHOLTZ": {
        "group": "08_PERIODIC", "title": "Kelvin–Helmholtz",
        "text": "A velocity shear layer, Vx = U tanh(y/λ) with B along z, out of the flow plane. A small "
                "m = 1 perturbation grows, the layer rolls up into a vortex and the two flows mix. The run "
                "log gives the measured growth rate and its ratio to the incompressible tanh-layer value. "
                "The box is periodic in x and z, with reflecting walls in y.",
        "charts": MONITOR + [
            {"title": "Growth of the m = 1 mode", "ylabel": "|vy (m = 1)| / VA", "xlabel": "t·Ωci",
             "file": "kh_mode.txt", "x": 0, "ylog": True, "series": [(1, "|vy (m = 1)| / VA", 1)]},
            {"title": "Mixing layer", "ylabel": "width [di]", "xlabel": "t·Ωci",
             "file": "kh_mode.txt", "x": 0, "series": [(2, "width", 1)]},
        ],
        "planes": {"axes": ["z"], "quantities": [("all", "UPx", "Ion flow UPx / VA", "div"), NP, B]},
    },
}

SIM_ORDER = list(SIMS)

# Flow parameters of the cases with a flow: columns (name, properties).
# u: speed / V_A; rho: mass density of the flow / (n0 m_p); theta: angle between the
# flow and B in degrees (None: every direction); be: electron beta; vi: ion thermal
# speed per component / V_A; ni: density that goes with vi / n0; az: A/Z of the ions.
WARM = {"theta": 90, "be": 1.0}
CLOUD = {"theta": None}
FLOW = {
    "CLOUD_EXPANSION": [("Cloud edge", {"u": 2, "rho": 10, **CLOUD})],
    "TWO_SPECIES_EXPANSION": [("Edge, protons", {"u": 2, "rho": 5, **CLOUD}),
                              ("Edge, C⁴⁺ ions", {"u": 2, "rho": 15, "az": 3, **CLOUD})],
    "DIAMAGNETIC_CAVITY_3D": [("Cloud edge", {"u": 0.8, "rho": 40, **CLOUD})],
    "MIRROR_SYMMETRY": [("Cloud edge", {"u": 2, "rho": 10, **CLOUD})],
    "DIPOLE_IN_FLOW": [("Incoming flow", {"u": 2})],
    # V_A and the gyroradius at the explosion point, where B = B_c (1 + 0.5^2)^(-3/2)
    "MAGNETIC_NOZZLE": [("Cloud edge", {"u": 0.6 * 1.25 ** 1.5, "rho": 40, **CLOUD})],
    "CLOUD_IN_FLOW": [("Incoming flow", {"u": 2}), ("Cloud edge", {"u": 2, "rho": 5, **CLOUD})],
    "CLOUD_ALONG_FLOW": [("Incoming flow", {"u": 2, "theta": 0}), ("Cloud edge", {"u": 6, "rho": 4.7, **CLOUD})],
    "ARTIFICIAL_COMET": [("Incoming flow", {"u": 2})],
    "HEADON": [("Each cloud", {"u": 2, "rho": 5})],
    "JET_ACROSS_B": [("Jet", {"u": 2, "rho": 4})],
    "MAGNETOSPHERE_FORMATION": [("Incoming flow", {"u": 3})],
    "FLOW_ON_DIPOLE": [("Incoming flow", {"u": 2})],
    "OPEN_MAGNETOSPHERE": [("Incoming flow", {"u": 2})],
    "MOON_IN_WIND": [("Incoming flow", {"u": 3, "theta": 45, "be": 0.5})],
    # shocks: the inflow in the frame of the shock, from the jump conditions
    "PERPENDICULAR_SHOCK": [("Inflow, shock frame", {"u": 2.008, "vi": 0.1})],
    "SHOCK_QUASI_PERPENDICULAR": [("Inflow, shock frame", {"u": 5.0085, "theta": 85, "be": 0.2, "vi": 0.1 ** 0.5})],
    "SHOCK_1D_REFERENCE": [("Inflow, shock frame", {"u": 5.0085, "theta": 85, "be": 0.2, "vi": 0.1 ** 0.5})],
    "SHOCK_QUASI_PARALLEL": [("Inflow, shock frame", {"u": 4.1753, "theta": 30, "be": 0.5, "vi": 0.5})],
    "SHOCK_WHISTLER_PRECURSOR": [("Inflow, shock frame", {"u": 1.9236, "theta": 45, "be": 0.1, "vi": 0.05 ** 0.5})],
    "KELVIN_HELMHOLTZ": [("Each side of the layer", {"u": 0.5, "vi": 0.3, **WARM})],
    "KELVIN_HELMHOLTZ_HALL": [("Each side of the layer", {"u": 0.5, "vi": 0.3, **WARM})],
    "KELVIN_HELMHOLTZ_PAIRING": [("Each side of the layer", {"u": 0.5, "vi": 0.3, **WARM})],
    "ORSZAG_TANG": [("Velocity amplitude at the start", {"u": 0.5, "vi": 0.2, **WARM})],
    "DECAYING_TURBULENCE": [("Rms speed at the start", {"u": 0.3, "vi": 0.2, **WARM})],
    "ION_BEAM_INSTABILITY": [("Ion beam", {"u": 10, "rho": 0.015, "theta": 0})],
    "ION_BEAM_NONRESONANT": [("Ion beam", {"u": 10, "rho": 0.1, "theta": 0, "vi": 0.125 ** 0.5, "ni": 0.9})],
    "FLOW_ACROSS_B": [("Uniform flow", {"u": 4})],
}
FLOW_NOTE = ("V_A, dᵢ, Ω and the pressures are those of the undisturbed plasma with density n₀ and field B₀. "
             "The sound speed is c_s = [(kT_e + 5/3 kT_i) / m_i]^1/2; the speed of the fast wave is taken in the "
             "direction of the flow.")
FLOW_NOTES = {
    "MAGNETIC_NOZZLE": "B₀ is the field at the point of the explosion, 0.72 of the field at the centre of the coil.",
    "ARTIFICIAL_COMET": "The barium ions are 137 times heavier than protons: their gyroradius in this flow is 274 dᵢ.",
    "ION_BEAM_NONRESONANT": "The betas are those of the main plasma, without the beam.",
}


def flow_table(name):
    """(column heads, [(quantity, values)], notes) for a case with a flow, else None."""
    if name not in FLOW:
        return None
    num = lambda x: f"{x:.2g}" if x < 9.95 else f"{x:.0f}" if x < 99.5 else f"{round(x, -1):.0f}"
    mach = lambda x: f"{x:.2f}".rstrip("0").rstrip(".") if x < 9.95 else f"{x:.0f}"
    cols = []
    for _, q in FLOW[name]:
        u, rho, th = q["u"], q.get("rho", 1), q.get("theta", 90)
        be, vi = q.get("be", 0.0), q.get("vi", 0.0)
        bi = 2 * q.get("ni", 1) * vi ** 2
        cs2 = be / 2 + 5 / 3 * vi ** 2
        cos2 = math.cos(math.radians(th or 0)) ** 2
        vf = math.sqrt(((1 + cs2) + math.sqrt((1 + cs2) ** 2 - 4 * cs2 * cos2)) / 2)
        cols.append((mach(u), mach(u / vf), mach(u / math.sqrt(cs2)) if cs2 else "cold plasma",
                     "all directions" if th is None else f"{th}°", f"{num(bi)} / {num(be)}",
                     num(2 * rho * u * u),
                     f"{num(u * q.get('az', 1))} dᵢ" if th != 0 else "flow along the field"))
    heads = ("Alfvén Mach number, M_A = U / V_A", "Fast magnetosonic Mach number, M_f = U / V_f",
             "Sonic Mach number, M_s = U / c_s", "Angle between the flow and the magnetic field",
             "Plasma beta, ions / electrons", "Dynamic over magnetic pressure, ρU² / (B₀² / 8π)",
             "Ion gyroradius at the flow speed, U / Ω")
    return ([n for n, _ in FLOW[name]], [(h, [c[i] for c in cols]) for i, h in enumerate(heads)],
            [FLOW_NOTES[name], FLOW_NOTE] if name in FLOW_NOTES else [FLOW_NOTE])


def flow_card(name):
    t = flow_table(name)
    if not t:
        return ""
    cols, rows, notes = t
    sub = lambda x: re.sub(r"_([A-Za-z])", r"<sub>\1</sub>", html.escape(x)).replace("^1/2", "<sup>1/2</sup>")
    head = "".join(f'<th class="n">{sub(c)}</th>' for c in cols)
    body = "".join(f"<tr><td>{sub(h)}</td>" + "".join(f'<td class="n">{sub(v)}</td>' for v in vs) + "</tr>"
                   for h, vs in rows)
    return (f'<div class="card flow">\n    <h3>Flow parameters</h3>\n    <div class="scroll"><table class="params">'
            f'<tr><th></th>{head}</tr>{body}</table></div>\n    <p class="small">{sub(" ".join(notes))}</p>\n  </div>\n  ')

# ---------------------------------------------------------------------------

RE_ABS = re.compile(r"^(ok|FAIL)\s+(.*?)\s+\|(\S+)\| <= (\S+)$")
RE_CLOSE = re.compile(r"^(ok|FAIL)\s+(.*?)\s+(\S+) vs (\S+) \(rel\. err (\S+), tol (\S+)\)$")
RE_BOOL = re.compile(r"^(ok|FAIL)\s+(.*?)\s+(true|false)$")


def parse_result(path):
    checks, info, verdict = [], [], None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("VERIFICATION "):
            verdict = "PASSED" in line
        elif line.startswith("info "):
            info.append(line[5:].strip())
        elif m := RE_ABS.match(line):
            checks.append({"ok": m[1] == "ok", "label": m[2], "kind": "abs",
                           "value": m[3], "limit": m[4]})
        elif m := RE_CLOSE.match(line):
            checks.append({"ok": m[1] == "ok", "label": m[2], "kind": "close",
                           "got": m[3], "want": m[4], "err": m[5], "tol": m[6]})
        elif m := RE_BOOL.match(line):
            checks.append({"ok": m[1] == "ok", "label": m[2], "kind": "bool", "value": m[3] == "true"})
        elif line.startswith(("ok ", "FAIL ")):
            ok = line.startswith("ok")
            checks.append({"ok": ok, "label": line.split(None, 1)[1].strip(), "kind": "raw"})
    return checks, info, verdict


def parse_params(path):
    out = []
    if path.exists():
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                out.append((k.strip(), v.strip()))
    return out


def read_series(path):
    with path.open(newline="") as f:
        rows = list(csv.reader(f))
    cols = rows[0]
    data = {c: [] for c in cols}
    for r in rows[1:]:
        for c, v in zip(cols, r):
            data[c].append(float(v))
    return data


def short(v):
    return float(f"{v:.7g}")


def header_comment(case_dir):
    text = (case_dir / "main.lua").read_text(encoding="utf-8", errors="replace")
    m = re.match(r"\s*--\[\[(.*?)\]\]", text, re.S)
    return m[1].strip("\n") if m else ""


def build_chart(spec, run_dir):
    cache, series = {}, []
    for s in spec["series"]:
        p = run_dir / f"series_{s['file']}.csv"
        if not p.exists():
            return None, f"no file {p.name}"
        if s["file"] not in cache:
            cache[s["file"]] = read_series(p)
        d = cache[s["file"]]
        every = s.get("every", 1)
        idx = list(range(0, len(d[s["x"]]), every))
        if every > 1 and idx[-1] != len(d[s["x"]]) - 1:
            idx.append(len(d[s["x"]]) - 1)
        if "missing" in s:
            idx = [i for i in idx if d[s["y"]][i] != s["missing"]]
        if "where" in s:
            col, val = s["where"]
            idx = [i for i in idx if d[col][i] == val]
        item = {"name": s["name"], "slot": s.get("slot", 1), "style": s.get("style", "line"),
                "file": s["file"], "xcol": s["x"],
                "x": [short(d[s["x"]][i]) for i in idx], "y": [short(d[s["y"]][i]) for i in idx]}
        if "t" in s:
            item["t"] = [short(d[s["t"]][i]) for i in idx]
        series.append(item)
    chart = {k: spec[k] for k in ("title", "xlabel", "ylabel") if k in spec}
    chart.update(series=series, ylog=spec.get("ylog", False), mode=spec.get("mode", "x"),
                 equal=spec.get("equal", False), refs=spec.get("refs", []), note=spec.get("note", ""))
    if "band" in spec:
        b = spec["band"]
        d = cache.get(b["file"]) or read_series(run_dir / f"series_{b['file']}.csv")
        chart["band"] = {"x0": d[b["x"]][0], "x1": d[b["x"]][-1], "label": b["label"]}
    return chart, None


def git_state():
    try:
        rev = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain"],
                               capture_output=True, text=True, check=True).stdout.strip() != ""
        return rev + (" + uncommitted changes" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def run_cases(exe, runs, names, jobs):
    env = dict(os.environ, OPIC_NO_PAUSE="1")

    def one(name):
        work = runs / name
        work.mkdir(parents=True, exist_ok=True)
        for f in work.glob("series_*.csv"):
            f.unlink()
        with (work / "out.log").open("w") as log:
            r = subprocess.run([str(exe), str(CASES_DIR / name / "main.lua")], cwd=work,
                               stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env)
        return name, r.returncode

    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for name, code in pool.map(one, names):
            print(f"  {name}: exit {code}")


def read_blocks(path):
    """Whitespace table with '#' comments -> [(t or None, rows)], split at '# t*Wci = ...'."""
    blocks, rows, t = [], [], None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            m = re.match(r"#\s*t\*Wci\s*=\s*(\S+)", s)
            if m:
                if rows:
                    blocks.append((t, rows))
                rows, t = [], float(m[1])
            continue
        try:
            rows.append([float(v) for v in s.split()])
        except ValueError:
            pass
    if rows:
        blocks.append((t, rows))
    return blocks


def finite(v, missing=None):
    if v != v or v in (float("inf"), float("-inf")) or (missing is not None and v == missing):
        return None
    return short(v)


def evenly(items, n):
    if len(items) <= n:
        return list(items)
    return [items[round(i * (len(items) - 1) / (n - 1))] for i in range(n)]


def build_sim_chart(spec, run_dir):
    p = run_dir / spec["file"]
    if not p.exists():
        return None, f"no file {p.name}"
    blocks = read_blocks(p)
    if not blocks:
        return None, f"{p.name} is empty"
    miss = spec.get("missing")
    series = []
    if "blocks" in spec:
        for t, rows in evenly(blocks, spec["blocks"]):
            series.append({"name": f"t·Ωci = {t:g}" if t is not None else "", "slot": len(series) + 1,
                           "style": "line", "file": f"{spec['file']}@{t}", "xcol": spec["x"],
                           "x": [short(r[spec["x"]]) for r in rows],
                           "y": [finite(r[spec["y"]], miss) for r in rows]})
    else:
        rows = [r for _, rs in blocks for r in rs]
        for s in spec["series"]:
            col, name, slot = s[:3]
            series.append({"name": name, "slot": slot, "style": s[3] if len(s) > 3 else "line",
                           "file": spec["file"], "xcol": spec["x"],
                           "x": [short(r[spec["x"]]) for r in rows if len(r) > col],
                           "y": [finite(r[col], miss) for r in rows if len(r) > col]})
    if not any(v is not None for s in series for v in s["y"]):
        return None, f"no data in {p.name}"
    chart = {k: spec[k] for k in ("title", "xlabel", "ylabel")}
    chart.update(series=series, ylog=spec.get("ylog", False), mode="x", equal=False,
                 refs=spec.get("refs", []), note=spec.get("note", ""))
    return chart, None


RE_PLANE = re.compile(r"^(?P<g>.+)_(?P<a>[xyz])_(?P<n>\d+)_grd_(?P<s>\d+)\.dat$")
PLANE_AXES = {"x": ("Y", "Z"), "y": ("X", "Z"), "z": ("X", "Y")}
PLANE_NAMES = {"x": "y–z plane", "y": "x–z plane", "z": "x–y plane"}
MAX_FRAMES = 13


def read_plane(path, cols):
    """Grid plane file -> {column: {(i, j): value}} for the two in-plane indices."""
    with path.open(encoding="utf-8", errors="replace") as f:
        head = f.readline().split()
        idx = {c: head.index(c) for c in cols}
        out = {c: [] for c in cols}
        for line in f:
            v = line.split()
            if len(v) < len(head):
                continue
            for c in cols:
                try:
                    out[c].append(float(v[idx[c]]))
                except ValueError:
                    out[c].append(float("nan"))
        return out


def scale_for(values, kind):
    good = sorted(v for v in values if v == v)
    if not good:
        return None
    pick = lambda q: good[min(len(good) - 1, int(q * (len(good) - 1)))]
    if kind == "div":
        m = max(abs(pick(0.002)), abs(pick(0.998))) or 1.0
        return {"lo": -m, "hi": m, "log": False}
    lo, hi = pick(0.0), pick(0.999)
    if hi <= lo:
        hi = lo + 1.0
    pos = [v for v in good if v > 0]
    if lo >= 0 and pos and hi / max(pos[0], hi * 1e-3) > 30:
        lo = max(pos[int(0.01 * (len(pos) - 1))], hi * 1e-3)
        return {"lo": lo, "hi": hi, "log": True}
    return {"lo": min(lo, 0.0) if lo > 0 and lo < 0.2 * hi else lo, "hi": hi, "log": False}


def quantise(vals, sc):
    import base64
    import math
    lo, hi, lg = sc["lo"], sc["hi"], sc["log"]
    if lg:
        lo, hi = math.log10(lo), math.log10(hi)
    out = bytearray()
    for v in vals:
        if v != v:
            out.append(255)
            continue
        if lg:
            v = math.log10(v) if v > 0 else lo
        q = round((v - lo) / (hi - lo) * 254)
        out.append(max(0, min(254, q)))
    return base64.b64encode(bytes(out)).decode("ascii")


def build_planes(spec, run_dir, dt):
    files = {}
    for p in run_dir.glob("*_grd_*.dat"):
        m = RE_PLANE.match(p.name)
        if m:
            files.setdefault((m["g"], m["a"], int(m["n"])), {})[int(m["s"])] = p
    planes = []
    for axis in spec["axes"]:
        nodes = sorted({n for g, a, n in files if a == axis and g == "all"})
        if not nodes:
            continue
        node = nodes[len(nodes) // 2]
        steps = sorted(files[("all", axis, node)])
        steps = evenly(steps, MAX_FRAMES)
        hx, vx = PLANE_AXES[axis]
        geom = read_plane(files[("all", axis, node)][steps[0]], [hx, vx])
        # X, Y, Z are node coordinates in di
        xs, ys = sorted(set(geom[hx])), sorted(set(geom[vx]))
        nx, ny = len(xs), len(ys)
        if nx < 8 or ny < 8:
            continue
        ix, iy = {v: i for i, v in enumerate(xs)}, {v: i for i, v in enumerate(ys)}
        # row-major, top row = largest vertical coordinate
        order = [(ny - 1 - iy[v]) * nx + ix[u] for u, v in zip(geom[hx], geom[vx])]
        quants = []
        for group, col, label, kind, *limit in spec["quantities"]:   # limit: largest |value| of the scale
            key = (group, axis, node)
            if key not in files or not all(s in files[key] for s in steps):
                continue
            frames_raw = []
            for s in steps:
                vals = read_plane(files[key][s], [col])[col]
                grid = [float("nan")] * (nx * ny)
                for k, v in zip(order, vals):
                    grid[k] = v
                frames_raw.append(grid)
            sc = scale_for([v for f in frames_raw for v in f], kind)
            if not sc:
                continue
            if limit:
                sc.update(lo=max(sc["lo"], -limit[0]), hi=min(sc["hi"], limit[0]))
            quants.append({"label": label, "kind": kind, **{k: short(v) if k != "log" else v for k, v in sc.items()},
                           "frames": [quantise(f, sc) for f in frames_raw]})
        if not quants:
            continue
        planes.append({"axis": axis, "name": f"{PLANE_NAMES[axis]} ({axis} = node {node})",
                       "nx": nx, "ny": ny, "xs": [short(v) for v in xs], "ys": [short(v) for v in ys],
                       "xlabel": f"{hx.lower()} [di]", "ylabel": f"{vx.lower()} [di]",
                       "steps": steps, "times": [short(s * dt) if dt else None for s in steps],
                       "quantities": quants})
    return planes


def run_log_summary(path):
    """Result lines of out.log (between 'Simulation started' and 'Run time'), run time, finished."""
    if not path.exists():
        return [], None, False
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    out, started, run_time = [], False, None
    for ln in lines:
        s = ln.strip()
        if "Simulation started" in s:
            started = True
            continue
        if s.startswith("Run time:"):
            run_time = s.split(":", 1)[1].strip().rstrip(".")
            continue
        if not started or not s or s == "Finished!":
            continue
        if re.match(r"^(\d+ sec:|monitor:|Step \d+)", s):
            continue
        out.append(s)
    return out[-12:], run_time, any(ln.strip() == "Finished!" for ln in lines)


def monitor_dt(run_dir):
    p = run_dir / "monitor.txt"
    if p.exists():
        for _, rows in read_blocks(p):
            for r in rows:
                if r[0] > 0:
                    return r[1] / r[0]
    return None


def find_sim_dirs():
    out = {}
    for d in sorted((ROOT / "sim" / "tasks").glob("*/*/main.lua")):
        if d.parent.parent.name != "04_VERIFICATION":
            out[d.parent.name] = d.parent
    return out


def run_sims(exe, sims_root, dirs, jobs):
    env = dict(os.environ, OPIC_NO_PAUSE="1")

    def one(name):
        work = sims_root / name
        work.mkdir(parents=True, exist_ok=True)
        for f in work.iterdir():
            if f.is_file():
                f.unlink()
        with (work / "out.log").open("w") as log:
            r = subprocess.run([str(exe), str(dirs[name] / "main.lua")], cwd=work,
                               stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env)
        return name, r.returncode

    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for name, code in pool.map(one, list(dirs)):
            print(f"  {name}: exit {code}")


def collect_sims(sims_root):
    dirs = find_sim_dirs()
    names = [n for n in SIM_ORDER if n in dirs] + [n for n in dirs if n not in SIM_ORDER]
    sims = []
    for name in names:
        meta = SIMS.get(name, {"group": dirs[name].parent.name, "title": name, "text": "",
                               "charts": [], "planes": None})
        run_dir = sims_root / name
        sim = {"name": name, "group": dirs[name].parent.name, "title": meta["title"], "text": meta["text"],
               "doc": header_comment(dirs[name]), "charts": [], "planes": [], "missing": [],
               "params": parse_params(run_dir / "lua_params.txt")}
        log, run_time, finished = run_log_summary(run_dir / "out.log")
        sim.update(log=log, run_time=run_time, finished=finished if run_dir.exists() else None)
        if not run_dir.exists():
            sim["missing"].append(f"no run directory {run_dir}")
            sims.append(sim)
            continue
        log_file = run_dir / "out.log"
        if log_file.exists():
            sim["date"] = f"{datetime.datetime.fromtimestamp(log_file.stat().st_mtime):%Y-%m-%d}"
        for spec in meta["charts"]:
            chart, err = build_sim_chart(spec, run_dir)
            if chart:
                sim["charts"].append(chart)
            else:
                sim["missing"].append(f"{spec['title']}: {err}")
        if meta.get("planes"):
            sim["planes"] = build_planes(meta["planes"], run_dir, monitor_dt(run_dir))
            if not sim["planes"]:
                sim["missing"].append("no grid planes")
        sims.append(sim)
    return sims


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", type=Path, default=ROOT / "build" / "tests" / "verification",
                    help="directory with one working directory per case (default: build/tests/verification)")
    ap.add_argument("--exe", type=Path, help="run the cases with this open-pic executable first")
    ap.add_argument("--jobs", type=int, default=4, help="parallel runs with --exe")
    ap.add_argument("--sims", type=Path, default=ROOT / "build" / "sim_runs",
                    help="directory with one working directory per simulation (default: build/sim_runs)")
    ap.add_argument("--run-sims", action="store_true", help="with --exe, run the simulations too (long)")
    ap.add_argument("--out", type=Path, default=ROOT / "docs" / "verification.html")
    args = ap.parse_args()

    names = sorted(p.name for p in CASES_DIR.iterdir() if (p / "main.lua").exists())
    names = [n for n in ORDER if n in names] + [n for n in names if n not in ORDER]

    if args.exe:
        print(f"running {len(names)} cases in {args.runs}")
        run_cases(args.exe.resolve(), args.runs.resolve(), names, args.jobs)
        if args.run_sims:
            dirs = find_sim_dirs()
            print(f"running {len(dirs)} simulations in {args.sims}")
            run_sims(args.exe.resolve(), args.sims.resolve(), dirs, args.jobs)

    cases, newest = [], None
    for name in names:
        meta = CASES.get(name, {"title": name, "text": "", "charts": []})
        run_dir = args.runs / name
        res = run_dir / "verification_result.txt"
        case = {"name": name, "title": meta["title"], "text": meta["text"],
                "doc": header_comment(CASES_DIR / name), "charts": [], "missing": []}
        if not res.exists():
            case.update(status=None, checks=[], info=[], params=[])
            case["missing"].append(f"no {res}")
        else:
            mtime = datetime.datetime.fromtimestamp(res.stat().st_mtime)
            newest = max(newest, mtime) if newest else mtime
            checks, info, verdict = parse_result(res)
            case.update(status=verdict, checks=checks, info=info, params=parse_params(run_dir / "lua_params.txt"))
            for spec in meta["charts"]:
                chart, err = build_chart(spec, run_dir)
                if chart:
                    case["charts"].append(chart)
                else:
                    case["missing"].append(f"{spec['title']}: {err}")
        cases.append(case)

    sims = collect_sims(args.sims)
    for s in sims:
        p = args.sims / s["name"] / "out.log"
        if p.exists():
            mtime = datetime.datetime.fromtimestamp(p.stat().st_mtime)
            newest = max(newest, mtime) if newest else mtime

    page = render(cases, sims, newest, git_state())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(page, encoding="utf-8")
    passed = sum(1 for c in cases if c["status"])
    done = sum(1 for s in sims if s["finished"])
    print(f"{args.out}: {passed}/{len(cases)} cases passed, {done}/{len(sims)} simulations completed, "
          f"{args.out.stat().st_size / 1e6:.1f} MB")
    for c in cases + sims:
        for m in c["missing"]:
            print(f"  {c['name']}: {m}", file=sys.stderr)


# ---------------------------------------------------------------------------
# HTML

ICON_OK = ('<svg class="ico" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="7" fill="var(--good)"/>'
           '<path d="M4.6 8.3l2.2 2.2 4.6-4.8" fill="none" stroke="#fff" stroke-width="1.8" '
           'stroke-linecap="round" stroke-linejoin="round"/></svg>')
ICON_FAIL = ('<svg class="ico" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="7" fill="var(--critical)"/>'
             '<path d="M5.5 5.5l5 5M10.5 5.5l-5 5" stroke="#fff" stroke-width="1.8" stroke-linecap="round"/></svg>')
ICON_NONE = ('<svg class="ico" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="6.2" fill="none" '
             'stroke="var(--text-2)" stroke-width="1.6"/></svg>')


def badge(ok, big=False):
    cls = "badge big" if big else "badge"
    if ok is None:
        return f'<span class="{cls}">{ICON_NONE}<span>no data</span></span>'
    return f'<span class="{cls}">{ICON_OK if ok else ICON_FAIL}<span>{"PASS" if ok else "FAIL"}</span></span>'


def num(s):
    return html.escape(s.replace("e-", "e−")) if s else ""


def check_rows(checks):
    rows = []
    for c in checks:
        if c["kind"] == "abs" and float(c["limit"]) == 0 and float(c["value"]).is_integer():
            val, ref = f'{float(c["value"]):.0f}', "= 0"   # a count that must be zero
        elif c["kind"] == "abs":
            val, ref = num(c["value"]), "≤ " + num(c["limit"])
        elif c["kind"] == "bool":
            val, ref = "yes" if c["value"] else "no", "yes"
        elif c["kind"] == "close":
            val = f'{num(c["got"])} <span class="sub">(rel. error {num(c["err"])})</span>'
            ref = f'{num(c["want"])} <span class="sub">± {num(c["tol"])} rel.</span>'
        else:
            val, ref = "", ""
        rows.append(f'<tr><td class="lbl">{html.escape(c["label"])}</td><td class="n">{val}</td>'
                    f'<td class="n">{ref}</td><td>{badge(c["ok"])}</td></tr>')
    return "\n".join(rows)


def run_badge(finished, big=False):
    cls = "badge big" if big else "badge"
    if finished is None:
        return f'<span class="{cls}">{ICON_NONE}<span>no data</span></span>'
    return (f'<span class="{cls}">{ICON_OK if finished else ICON_FAIL}'
            f'<span>{"completed" if finished else "not completed"}</span></span>')


def chart_figure(ch, charts):
    charts.append(ch)
    return (f'<figure class="card chart" data-chart="{len(charts) - 1}">'
            f'<figcaption><h3>{html.escape(ch["title"])}</h3>'
            f'<p class="ylab">{html.escape(ch["ylabel"])}</p></figcaption>'
            f'<div class="legend"></div><div class="plot"></div>'
            + (f'<p class="note">{html.escape(ch["note"])}</p>' if ch["note"] else "")
            + '<details class="tbl"><summary>Data table</summary><div class="tables"></div></details>'
            '</figure>')


def render_sims(sims, charts, planes):
    nav, body, group = [], [], None
    for s in sims:
        nav.append(f'<li><a href="#{s["name"]}">{run_badge(s["finished"])}<span>{html.escape(s["title"])}</span></a></li>')
        if s["group"] != group:
            group = s["group"]
            body.append(f'<h2 class="grouph" id="g-{group}">{html.escape(SIM_GROUPS.get(group, group))} '
                        f'<code>{group}</code></h2>')
        fig = ""
        if s["planes"]:
            planes.append(s["planes"])
            fig = (f'<figure class="card planes" data-planes="{len(planes) - 1}">'
                   '<figcaption><h3>Grid planes</h3><p class="ylab">Colour: the chosen quantity in the chosen '
                   'plane through the centre of the run; the slider steps through the saved times.</p></figcaption>'
                   '<div class="controls"></div><div class="hm"><canvas></canvas><div class="tip"></div></div>'
                   '<div class="cbar"></div>'
                   '<p class="note">Values are stored with 255 levels per quantity and run; the tooltip and the '
                   'table give them to that precision.</p>'
                   '<details class="tbl"><summary>Data table of the frame shown</summary>'
                   '<div class="tables"></div></details></figure>')
        figs = "".join(chart_figure(ch, charts) for ch in s["charts"])
        missing = "".join(f'<p class="missing">{html.escape(m)}</p>' for m in s["missing"])
        log = "".join(f"<li>{html.escape(x)}</li>" for x in s["log"])
        params = "".join(f"<tr><td>{html.escape(k)}</td><td class='n'>{html.escape(v)}</td></tr>" for k, v in s["params"])
        rt = f'Run time {html.escape(s["run_time"])}' if s["run_time"] else ""
        rt += (f', computed on {s["date"]}.' if s.get("date") else ".") if rt else ""
        body.append(f'''
<section class="case" id="{s["name"]}">
  <header><h2>{html.escape(s["title"])}</h2>{run_badge(s["finished"], True)}<code>{s["group"]}/{s["name"]}</code></header>
  <p class="lead">{html.escape(s["text"])}</p>
  {missing}
  {fig}
  <div class="charts">{figs}</div>
  {flow_card(s["name"])}<div class="card">
    <h3>Run</h3>
    <p class="sub small">{rt}</p>
    {f'<p class="small">Results written to the run log:</p><ul class="info">{log}</ul>' if log else ""}
    {f'<details><summary>Run parameters</summary><table class="params">{params}</table></details>' if params else ""}
    <details><summary>Description in main.lua</summary><pre>{html.escape(s["doc"])}</pre></details>
  </div>
</section>''')
    return nav, body


def render(cases, sims, newest, rev):
    n_pass = sum(1 for c in cases if c["status"])
    n_checks = sum(len(c["checks"]) for c in cases)
    n_checks_ok = sum(1 for c in cases for k in c["checks"] if k["ok"])
    when = newest.strftime("%Y-%m-%d %H:%M") if newest else "—"

    nav, body, charts, planes = [], [], [], []
    for c in cases:
        nav.append(f'<li><a href="#{c["name"]}">{badge(c["status"])}<span>{html.escape(c["title"])}</span></a></li>')
        fig = [chart_figure(ch, charts) for ch in c["charts"]]
        missing = "".join(f'<p class="missing">{html.escape(m)}</p>' for m in c["missing"])
        info = "".join(f"<li>{html.escape(i)}</li>" for i in c["info"])
        params = "".join(f"<tr><td>{html.escape(k)}</td><td class='n'>{html.escape(v)}</td></tr>" for k, v in c["params"])
        ok = sum(1 for k in c["checks"] if k["ok"])
        body.append(f'''
<section class="case" id="{c["name"]}">
  <header><h2>{html.escape(c["title"])}</h2>{badge(c["status"], True)}<code>{c["name"]}</code></header>
  <p class="lead">{html.escape(c["text"])}</p>
  {missing}
  <div class="charts">{"".join(fig)}</div>
  {flow_card(c["name"])}<div class="card">
    <h3>Checks: {ok} of {len(c["checks"])}</h3>
    <div class="scroll"><table class="checks">
      <thead><tr><th>Check</th><th class="n">Value</th><th class="n">Reference / limit</th><th>Status</th></tr></thead>
      <tbody>{check_rows(c["checks"])}</tbody>
    </table></div>
    {f'<ul class="info">{info}</ul>' if info else ""}
    <details><summary>Run parameters</summary><table class="params">{params}</table></details>
    <details><summary>Test description in main.lua</summary><pre>{html.escape(c["doc"])}</pre></details>
  </div>
</section>''')

    sim_nav, sim_body = render_sims(sims, charts, planes)
    dump = lambda x: json.dumps(x, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    page = TEMPLATE
    for k, v in {
        "%%NAV%%": "\n".join(nav), "%%BODY%%": "\n".join(body), "%%DATA%%": dump(charts),
        "%%SIMNAV%%": "\n".join(sim_nav), "%%SIMBODY%%": "\n".join(sim_body), "%%PLANES%%": dump(planes),
        "%%SIMDONE%%": str(sum(1 for s in sims if s["finished"])), "%%SIMS%%": str(len(sims)),
        "%%PASS%%": str(n_pass), "%%TOTAL%%": str(len(cases)),
        "%%CHECKS_OK%%": str(n_checks_ok), "%%CHECKS%%": str(n_checks),
        "%%WHEN%%": html.escape(when), "%%REV%%": html.escape(rev),
        "%%GEN%%": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
    }.items():
        page = page.replace(k, v)
    return page


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>open-pic: verification and simulations</title>
<style>
:root {
  color-scheme: light;
  --page: #f9f9f9; --surface: #ffffff; --text-1: #191919; --text-2: #666666;
  --grid: #e7e7e7; --axis: #c2c2c2; --border: rgba(11,11,11,0.10);
  --s1: #257de0; --s2: #f47230; --s3: #00b894; --s4: #f2a600;
  --good: #0aac23; --critical: #dc3c3d; --band: rgba(25,25,25,0.05);
  --q0: #cce3fd; --q1: #84b9f3; --q2: #338ced; --q3: #1b64be; --q4: #0e3d7e;
  --d0: #0e3d7e; --d1: #519ced; --d2: #efefef; --d3: #ec4647; --d4: #8f1d1e;
}
@media (prefers-color-scheme: dark) {
  :root:where(:not([data-theme="light"])) {
    color-scheme: dark;
    --page: #0b0b0b; --surface: #191919; --text-1: #efefef; --text-2: #9c9c9c;
    --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
    --s1: #338ced; --s2: #e76624; --s3: #00a888; --s4: #d28e05;
    --good: #0aac23; --critical: #dc3c3d; --band: rgba(255,255,255,0.06);
    --q0: #0e3d7e; --q1: #1b64be; --q2: #338ced; --q3: #84b9f3; --q4: #cce3fd;
    --d0: #84b9f3; --d1: #2370cd; --d2: #383838; --d3: #c93a3b; --d4: #f08a8a;
  }
}
:root[data-theme="dark"] {
  color-scheme: dark;
  --page: #0b0b0b; --surface: #191919; --text-1: #efefef; --text-2: #9c9c9c;
  --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
  --s1: #338ced; --s2: #e76624; --s3: #00a888; --s4: #d28e05;
  --good: #0aac23; --critical: #dc3c3d; --band: rgba(255,255,255,0.06);
  --q0: #0e3d7e; --q1: #1b64be; --q2: #338ced; --q3: #84b9f3; --q4: #cce3fd;
  --d0: #84b9f3; --d1: #2370cd; --d2: #383838; --d3: #c93a3b; --d4: #f08a8a;
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--page); color: var(--text-1);
  font: 15px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; }
main { max-width: 1180px; margin: 0 auto; padding: 32px 24px 64px; }
h1 { font-size: 28px; margin: 0 0 4px; font-weight: 650; }
h2 { font-size: 21px; margin: 0; font-weight: 650; }
h3 { font-size: 15px; margin: 0; font-weight: 600; }
a { color: inherit; }
code, pre { font-family: ui-monospace, "Cascadia Mono", Consolas, monospace; font-size: 13px; }
.top { display: flex; justify-content: space-between; align-items: flex-start; gap: 16px; flex-wrap: wrap; }
.sub, .meta, .ylab, .note, .lead .sub { color: var(--text-2); }
.meta { margin: 0; font-size: 13px; }
button.theme { font: inherit; font-size: 13px; color: var(--text-1); background: var(--surface);
  border: 1px solid var(--border); border-radius: 8px; padding: 6px 12px; cursor: pointer; }
.tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 12px; margin: 24px 0; }
.tile { background: var(--surface); border: 1px solid var(--border); border-radius: 12px; padding: 14px 16px; }
.tile .label { color: var(--text-2); font-size: 13px; }
.tile .value { font-size: 30px; font-weight: 600; }
nav ul { list-style: none; padding: 0; margin: 0; display: grid;
  grid-template-columns: repeat(auto-fill, minmax(260px, 1fr)); gap: 4px 16px; }
nav a { display: flex; gap: 8px; align-items: center; text-decoration: none; padding: 4px 0; }
nav a span:last-child { text-decoration: underline; text-decoration-color: var(--axis); text-underline-offset: 3px; }
nav .badge span { display: none; }
.badge { display: inline-flex; align-items: center; gap: 5px; font-size: 13px; font-weight: 600; white-space: nowrap; }
.badge.big { font-size: 14px; }
.ico { width: 16px; height: 16px; flex: none; }
.case { margin-top: 48px; scroll-margin-top: 16px; }
.case > header { display: flex; align-items: center; gap: 12px; flex-wrap: wrap; }
.case > header code { color: var(--text-2); }
.lead { max-width: 900px; margin: 8px 0 16px; }
.missing { color: var(--text-1); border-left: 3px solid var(--critical); padding-left: 10px; }
.charts { display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr)); gap: 16px; margin-bottom: 16px; }
.card { background: var(--surface); border: 1px solid var(--border); border-radius: 12px; padding: 16px; margin: 0; min-width: 0; }
.card.flow { margin-bottom: 16px; }
.ylab { margin: 2px 0 0; font-size: 13px; }
.note { font-size: 13px; margin: 8px 0 0; }
.legend { display: flex; flex-wrap: wrap; gap: 4px 16px; margin: 10px 0 4px; font-size: 13px; color: var(--text-2); }
.legend span { display: inline-flex; align-items: center; gap: 6px; }
.legend svg { width: 22px; height: 10px; flex: none; }
.plot { position: relative; outline: none; }
.plot svg { display: block; width: 100%; overflow: visible; }
.plot:focus-visible { box-shadow: 0 0 0 2px var(--s1); border-radius: 4px; }
.tick { fill: var(--text-2); font-size: 12px; font-variant-numeric: tabular-nums; }
.xlab { fill: var(--text-2); font-size: 12px; }
.reflab { fill: var(--text-2); font-size: 12px; }
.tip { position: absolute; pointer-events: none; background: var(--surface); color: var(--text-1);
  border: 1px solid var(--border); border-radius: 8px; padding: 8px 10px; font-size: 12px;
  box-shadow: 0 4px 16px rgba(0,0,0,0.12); white-space: nowrap; z-index: 2; display: none; }
.tip .hd { color: var(--text-2); margin-bottom: 4px; }
.tip .row { display: flex; align-items: center; gap: 8px; }
.tip .row b { font-weight: 600; font-variant-numeric: tabular-nums; min-width: 72px; }
.tip .row i { font-style: normal; color: var(--text-2); }
.tip svg { width: 14px; height: 6px; }
details { margin-top: 10px; }
summary { cursor: pointer; color: var(--text-2); font-size: 13px; }
.scroll { overflow-x: auto; }
table { border-collapse: collapse; font-size: 13px; margin-top: 8px; }
th { text-align: left; color: var(--text-2); font-weight: 500; border-bottom: 1px solid var(--axis); padding: 4px 10px 4px 0; }
td { border-bottom: 1px solid var(--grid); padding: 5px 10px 5px 0; vertical-align: top; }
.n { font-variant-numeric: tabular-nums; text-align: right; white-space: nowrap; }
td.lbl { font-family: ui-monospace, "Cascadia Mono", Consolas, monospace; font-size: 12.5px; }
table.checks { width: 100%; }
.tables { max-height: 320px; overflow: auto; }
.tables table { margin-right: 16px; }
.info { color: var(--text-2); font-size: 13px; margin: 12px 0 0; padding-left: 18px; }
pre { white-space: pre-wrap; color: var(--text-2); margin: 8px 0 0; }
footer { margin-top: 48px; color: var(--text-2); font-size: 13px; }
.navh { font-size: 13px; font-weight: 600; color: var(--text-2); margin: 20px 0 6px; text-transform: uppercase; letter-spacing: 0.04em; }
.part { margin-top: 72px; padding-top: 24px; border-top: 1px solid var(--axis); }
.part h2 { font-size: 24px; }
.grouph { margin-top: 48px; font-size: 18px; color: var(--text-2); font-weight: 600; }
.grouph code { font-size: 13px; margin-left: 6px; }
.small { font-size: 13px; margin: 6px 0 0; }
figure.planes { margin-bottom: 16px; }
.controls { display: flex; flex-wrap: wrap; gap: 8px 16px; align-items: center; margin: 12px 0; font-size: 13px; }
.controls label { display: inline-flex; align-items: center; gap: 6px; color: var(--text-2); }
.controls select, .controls button { font: inherit; font-size: 13px; color: var(--text-1); background: var(--surface);
  border: 1px solid var(--border); border-radius: 8px; padding: 4px 8px; }
.controls button { cursor: pointer; min-width: 64px; }
.controls input[type=range] { width: 220px; accent-color: var(--s1); }
.controls .when { font-variant-numeric: tabular-nums; min-width: 170px; color: var(--text-1); }
.seg { display: inline-flex; border: 1px solid var(--border); border-radius: 8px; overflow: hidden; }
.seg button { border: 0; border-radius: 0; min-width: 0; }
.seg button[aria-pressed="true"] { background: var(--text-1); color: var(--surface); }
.hm { position: relative; }
.hm canvas { display: block; image-rendering: pixelated; border: 1px solid var(--border); cursor: crosshair; max-width: 100%; }
.cbar { margin-top: 10px; font-size: 12px; color: var(--text-2); }
.cbar svg { display: block; overflow: visible; }
@media (max-width: 560px) { .charts { grid-template-columns: 1fr; } main { padding: 20px 12px; } }
</style>
</head>
<body>
<main>
<div class="top">
  <div>
    <h1>open-pic verification and simulations</h1>
    <p class="meta">Runs: %%WHEN%% · revision %%REV%% · page built %%GEN%%</p>
  </div>
  <button class="theme" type="button" aria-label="Switch theme">Theme: auto</button>
</div>

<div class="tiles">
  <div class="tile"><div class="label">Tests passed</div><div class="value">%%PASS%% / %%TOTAL%%</div></div>
  <div class="tile"><div class="label">Checks passed</div><div class="value">%%CHECKS_OK%% / %%CHECKS%%</div></div>
  <div class="tile"><div class="label">Simulations completed</div><div class="value">%%SIMDONE%% / %%SIMS%%</div></div>
</div>

<p class="lead">Each test in <code>sim/tasks/04_VERIFICATION</code> compares the run with an exact or theoretical
answer and gives its own verdict. The check tables are the tests' output as is. The charts are built from
the series the tests write to <code>series_*.csv</code>. The simulations in the other folders of
<code>sim/tasks</code> have no verdict: their part shows what they write.</p>

<nav aria-label="Contents">
<h2 class="navh">Verification tests</h2>
<ul>
%%NAV%%
</ul>
<h2 class="navh">Simulations</h2>
<ul>
%%SIMNAV%%
</ul>
</nav>

%%BODY%%

<section class="part" id="simulations">
<h2>Simulations</h2>
<p class="lead">Full runs of the cases in <code>sim/tasks</code> outside <code>04_VERIFICATION</code>. For each: the
grid planes through the centre of the box (density, field and, where the sign matters, a signed component) at the
saved times, the extremes the run logs in <code>monitor.txt</code>, the case's own diagnostics and the results it
writes to the log. The descriptions sum up the header of each <code>main.lua</code>, which is given in full.</p>
</section>

%%SIMBODY%%

<footer>
This page is generated by <code>tools/make_verification_page.py</code> from the output of full runs:
<code>ctest -C Release -L verification</code>, then
<code>python tools/make_verification_page.py --runs &lt;build&gt;/tests/verification --sims &lt;dir&gt;</code>,
where <code>&lt;dir&gt;/&lt;CASE&gt;</code> are the working directories of full simulation runs
(<code>--exe &lt;open-pic&gt; --run-sims</code> makes them).
</footer>
</main>

<script id="viz-data" type="application/json">%%DATA%%</script>
<script id="planes-data" type="application/json">%%PLANES%%</script>
<script>
(function () {
  "use strict";
  const CHARTS = JSON.parse(document.getElementById("viz-data").textContent);
  const NS = "http://www.w3.org/2000/svg";
  const SUP = { "-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹" };

  function svg(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function minus(s) { return s.replace(/-/g, "−"); }
  function fmt(v) {
    if (v === null || v === undefined || !Number.isFinite(v)) return "—";
    if (v === 0) return "0";
    const a = Math.abs(v);
    if (a < 1e-3 || a >= 1e5) return minus(v.toExponential(3));
    return minus(String(+v.toPrecision(5)));
  }
  function pow10(n) {
    if (n === 0) return "1";
    if (n === 1) return "10";
    return "10" + String(n).split("").map(c => SUP[c]).join("");
  }
  function niceStep(range, count) {
    const raw = range / count, p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p;
    return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
  }
  function tickLabel(v, step) {
    const d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    return minus(v.toFixed(Math.min(d, 6)));
  }
  const color = s => "var(--s" + s.slot + ")";

  function lineKey(s, parent, w, h) {
    const k = svg("svg", { viewBox: "0 0 " + w + " " + h, "aria-hidden": "true" }, parent);
    if (s.style === "points") {
      svg("circle", { cx: w / 2, cy: h / 2, r: Math.min(4, h / 2) }, k).style.fill = color(s);
    } else {
      const l = svg("line", { x1: 1, y1: h / 2, x2: w - 1, y2: h / 2, "stroke-width": 2, "stroke-linecap": "round" }, k);
      l.style.stroke = color(s);
      if (s.style === "dash") l.setAttribute("stroke-dasharray", "5 3");
      if (s.style === "linepoints") svg("circle", { cx: w / 2, cy: h / 2, r: 3 }, k).style.fill = color(s);
    }
    return k;
  }

  function buildLegend(chart, node) {
    if (chart.series.length < 2) return;
    for (const s of chart.series) {
      const item = document.createElement("span");
      lineKey(s, item, 22, 10);
      item.appendChild(document.createTextNode(s.name));
      node.appendChild(item);
    }
  }

  function buildTables(chart, node) {
    const groups = new Map();
    for (const s of chart.series) {
      const key = s.file + "|" + s.xcol + "|" + s.x.length;
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(s);
    }
    for (const list of groups.values()) {
      const t = document.createElement("table");
      const hr = t.createTHead().insertRow();
      const cols = chart.mode === "nearest" && list[0].t ? ["t·Ωci"] : [];
      for (const c of cols) { const th = document.createElement("th"); th.className = "n"; th.textContent = c; hr.appendChild(th); }
      const xh = document.createElement("th"); xh.className = "n"; xh.textContent = chart.xlabel; hr.appendChild(xh);
      if (chart.mode === "nearest") {
        for (const s of list) {
          for (const a of [chart.xlabel, chart.ylabel]) {
            const th = document.createElement("th"); th.className = "n"; th.textContent = s.name + ": " + a; hr.appendChild(th);
          }
        }
        hr.removeChild(xh);
      } else {
        for (const s of list) { const th = document.createElement("th"); th.className = "n"; th.textContent = s.name; hr.appendChild(th); }
      }
      const tb = t.createTBody();
      for (let i = 0; i < list[0].x.length; i++) {
        const r = tb.insertRow();
        const cell = v => { const c = r.insertCell(); c.className = "n"; c.textContent = fmt(v); };
        if (cols.length) cell(list[0].t[i]);
        if (chart.mode === "nearest") { for (const s of list) { cell(s.x[i]); cell(s.y[i]); } }
        else { cell(list[0].x[i]); for (const s of list) cell(s.y[i]); }
      }
      node.appendChild(t);
    }
  }

  function draw(chart, plot) {
    plot.textContent = "";
    const W = Math.max(280, plot.clientWidth);
    const m = { l: 62, r: 16, t: 14, b: 40 };
    let pw = W - m.l - m.r, ph = 250;

    let xs = [], ys = [];
    for (const s of chart.series) { xs = xs.concat(s.x); ys = ys.concat(s.y.filter(Number.isFinite)); }
    let x0 = Math.min(...xs), x1 = Math.max(...xs);
    if (chart.band) { x0 = Math.min(x0, chart.band.x0); x1 = Math.max(x1, chart.band.x1); }
    let y0, y1, ylog = chart.ylog;
    const refs = chart.refs.map(r => r.y);
    if (ylog) {
      const pos = ys.concat(refs).filter(v => v > 0);
      y0 = Math.pow(10, Math.floor(Math.log10(Math.min(...pos))));
      y1 = Math.pow(10, Math.ceil(Math.log10(Math.max(...pos))));
      if (y1 / y0 < 100) y1 = y0 * 100;
    } else {
      const all = ys.concat(refs);
      y0 = Math.min(...all); y1 = Math.max(...all);
      const pad = (y1 - y0 || Math.abs(y1) || 1) * 0.06;
      y0 -= pad; y1 += pad;
    }
    if (chart.equal) {
      const xr = x1 - x0, yr = y1 - y0;
      x0 -= xr * 0.04; x1 += xr * 0.04;
      ph = pw * (y1 - y0) / (x1 - x0);
      if (ph > 420) { const nx = (y1 - y0) * pw / 420, c = (x0 + x1) / 2; x0 = c - nx / 2; x1 = c + nx / 2; ph = 420; }
      if (ph < 220) { const ny = (x1 - x0) * 220 / pw, c = (y0 + y1) / 2; y0 = c - ny / 2; y1 = c + ny / 2; ph = 220; }
    }
    const H = ph + m.t + m.b;
    const X = v => m.l + (v - x0) / (x1 - x0) * pw;
    const Y = ylog
      ? v => m.t + ph - (Math.log10(v) - Math.log10(y0)) / (Math.log10(y1) - Math.log10(y0)) * ph
      : v => m.t + ph - (v - y0) / (y1 - y0) * ph;

    const drawable = v => Number.isFinite(v) && (!ylog || v > 0);
    const root = svg("svg", { viewBox: "0 0 " + W + " " + H, width: W, height: H, role: "img",
      "aria-label": chart.title + ". " + chart.ylabel + " versus " + chart.xlabel + ". The values are in the data table." }, plot);

    if (chart.band) {
      const r = svg("rect", { x: X(chart.band.x0), y: m.t, width: X(chart.band.x1) - X(chart.band.x0), height: ph }, root);
      r.style.fill = "var(--band)";
      const t = svg("text", { x: X(chart.band.x0) + 6, y: m.t + 14, class: "reflab" }, root);
      t.textContent = chart.band.label;
    }

    // y grid + ticks
    const yt = [];
    if (ylog) {
      const d0 = Math.round(Math.log10(y0)), d1 = Math.round(Math.log10(y1));
      const step = Math.max(1, Math.ceil((d1 - d0) / 7));
      for (let d = Math.ceil(d0 / step) * step; d <= d1; d += step) yt.push([Math.pow(10, d), pow10(d)]);
    } else {
      const st = niceStep(y1 - y0, Math.max(3, Math.round(ph / 55)));
      for (let v = Math.ceil(y0 / st) * st; v <= y1 + st * 1e-9; v += st) yt.push([v, tickLabel(Math.abs(v) < st * 1e-9 ? 0 : v, st)]);
    }
    for (const [v, lab] of yt) {
      const y = Y(v);
      const g = svg("line", { x1: m.l, x2: m.l + pw, y1: y, y2: y, "stroke-width": 1 }, root);
      g.style.stroke = "var(--grid)";
      const t = svg("text", { x: m.l - 8, y: y + 4, "text-anchor": "end", class: "tick" }, root);
      t.textContent = lab;
    }
    // x ticks
    const xst = niceStep(x1 - x0, Math.max(3, Math.round(pw / 90)));
    for (let v = Math.ceil(x0 / xst) * xst; v <= x1 + xst * 1e-9; v += xst) {
      const x = X(v);
      const tk = svg("line", { x1: x, x2: x, y1: m.t + ph, y2: m.t + ph + 4, "stroke-width": 1 }, root);
      tk.style.stroke = "var(--axis)";
      if (chart.equal) {
        const g = svg("line", { x1: x, x2: x, y1: m.t, y2: m.t + ph, "stroke-width": 1 }, root);
        g.style.stroke = "var(--grid)";
      }
      const t = svg("text", { x: x, y: m.t + ph + 17, "text-anchor": "middle", class: "tick" }, root);
      t.textContent = tickLabel(Math.abs(v) < xst * 1e-9 ? 0 : v, xst);
    }
    const base = svg("line", { x1: m.l, x2: m.l + pw, y1: m.t + ph, y2: m.t + ph, "stroke-width": 1 }, root);
    base.style.stroke = "var(--axis)";
    const xl = svg("text", { x: m.l + pw, y: m.t + ph + 34, "text-anchor": "end", class: "xlab" }, root);
    xl.textContent = chart.xlabel;

    // reference lines (under the data)
    for (const r of chart.refs) {
      const y = Y(r.y);
      const l = svg("line", { x1: m.l, x2: m.l + pw, y1: y, y2: y, "stroke-width": 1.5, "stroke-dasharray": "6 4" }, root);
      l.style.stroke = "var(--text-2)";
      const t = svg("text", { x: m.l + pw - 4, y: y - 5, "text-anchor": "end", class: "reflab" }, root);
      t.textContent = r.label;
    }

    // data: lines first, then points with a surface ring
    for (const s of chart.series) {
      if (s.style === "points") continue;
      // on a log axis a value <= 0 has no position: the line breaks there
      let d = "", pen = false;
      for (let i = 0; i < s.x.length; i++) {
        if (!drawable(s.y[i])) { pen = false; continue; }
        d += (pen ? "L" : "M") + X(s.x[i]).toFixed(1) + " " + Y(s.y[i]).toFixed(1);
        pen = true;
      }
      const p = svg("path", { d: d, fill: "none", "stroke-width": 2, "stroke-linejoin": "round", "stroke-linecap": "round" }, root);
      p.style.stroke = color(s);
      if (s.style === "dash") p.setAttribute("stroke-dasharray", "6 4");
    }
    for (const s of chart.series) {
      if (s.style !== "points" && s.style !== "linepoints") continue;
      for (let i = 0; i < s.x.length; i++) {
        if (!drawable(s.y[i])) continue;
        const c = svg("circle", { cx: X(s.x[i]), cy: Y(s.y[i]), r: 4, "stroke-width": 2 }, root);
        c.style.fill = color(s); c.style.stroke = "var(--surface)";
      }
    }

    // hover layer
    const hover = svg("g", { "pointer-events": "none" }, root);
    const tip = document.createElement("div");
    tip.className = "tip";
    plot.appendChild(tip);

    function showTip(px, py, head, rows) {
      tip.textContent = "";
      const hd = document.createElement("div"); hd.className = "hd"; hd.textContent = head; tip.appendChild(hd);
      for (const [s, txt, extra] of rows) {
        const row = document.createElement("div"); row.className = "row";
        lineKey(s, row, 14, 6);
        const b = document.createElement("b"); b.textContent = txt; row.appendChild(b);
        const n = document.createElement("i"); n.textContent = s.name + (extra ? " · " + extra : ""); row.appendChild(n);
        tip.appendChild(row);
      }
      tip.style.display = "block";
      const tw = tip.offsetWidth, th = tip.offsetHeight;
      let left = px + 14; if (left + tw > W) left = px - tw - 14; if (left < 0) left = 0;
      let top = py - th / 2; top = Math.max(0, Math.min(H - th, top));
      tip.style.left = left + "px"; tip.style.top = top + "px";
    }
    function ring(cx, cy, s) {
      const c = svg("circle", { cx: cx, cy: cy, r: 4.5, "stroke-width": 2 }, hover);
      c.style.fill = color(s); c.style.stroke = "var(--surface)";
    }
    function nearestIndex(arr, v) {
      let lo = 0, hi = arr.length - 1;
      if (arr[hi] < arr[lo]) { let b = 0; for (let i = 1; i < arr.length; i++) if (Math.abs(arr[i] - v) < Math.abs(arr[b] - v)) b = i; return b; }
      while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (arr[mid] < v) lo = mid; else hi = mid; }
      return Math.abs(arr[lo] - v) <= Math.abs(arr[hi] - v) ? lo : hi;
    }
    const prim = chart.series.reduce((a, s) => (s.x.length > a.x.length ? s : a), chart.series[0]);
    let cursor = -1;

    function atIndex(i) {
      hover.textContent = "";
      cursor = i;
      const xv = prim.x[i];
      const gap = Math.max(Math.abs((prim.x[i + 1] ?? prim.x[i]) - xv), Math.abs(xv - (prim.x[i - 1] ?? xv))) * 0.51;
      const line = svg("line", { x1: X(xv), x2: X(xv), y1: m.t, y2: m.t + ph, "stroke-width": 1 }, hover);
      line.style.stroke = "var(--axis)";
      const rows = [];
      for (const s of chart.series) {
        const j = nearestIndex(s.x, xv);
        if (Math.abs(s.x[j] - xv) > gap + 1e-12 * Math.abs(x1 - x0)) continue;
        if (drawable(s.y[j])) ring(X(s.x[j]), Y(s.y[j]), s);
        rows.push([s, fmt(s.y[j]), s.x[j] !== xv ? chart.xlabel + " = " + fmt(s.x[j]) : ""]);
      }
      showTip(X(xv), drawable(prim.y[i]) ? Y(prim.y[i]) : m.t + ph, chart.xlabel + " = " + fmt(xv), rows);
    }
    function nearestPoint(px, py) {
      let best = null, bd = 30 * 30;
      for (const s of chart.series) for (let i = 0; i < s.x.length; i++) {
        if (!drawable(s.y[i])) continue;
        const dx = X(s.x[i]) - px, dy = Y(s.y[i]) - py, d = dx * dx + dy * dy;
        if (d < bd) { bd = d; best = [s, i]; }
      }
      hover.textContent = "";
      if (!best) { tip.style.display = "none"; return; }
      const [s, i] = best;
      ring(X(s.x[i]), Y(s.y[i]), s);
      const head = s.t ? "t·Ωci = " + fmt(s.t[i]) : "";
      showTip(X(s.x[i]), Y(s.y[i]), head,
        [[s, chart.xlabel + " " + fmt(s.x[i]) + ", " + chart.ylabel + " " + fmt(s.y[i]), ""]]);
    }
    function pointer(ev) {
      const r = root.getBoundingClientRect();
      const px = (ev.clientX - r.left) * W / r.width, py = (ev.clientY - r.top) * H / r.height;
      if (chart.mode === "nearest") { nearestPoint(px, py); return; }
      const xv = x0 + (px - m.l) / pw * (x1 - x0);
      atIndex(nearestIndex(prim.x, Math.max(x0, Math.min(x1, xv))));
    }
    root.addEventListener("pointermove", pointer);
    root.addEventListener("pointerleave", () => { hover.textContent = ""; tip.style.display = "none"; });
    plot.tabIndex = 0;
    plot.onkeydown = ev => {
      if (chart.mode === "nearest") return;
      const step = ev.shiftKey ? 10 : 1;
      if (ev.key === "ArrowRight") atIndex(Math.min(prim.x.length - 1, (cursor < 0 ? -1 : cursor) + step));
      else if (ev.key === "ArrowLeft") atIndex(Math.max(0, (cursor < 0 ? prim.x.length : cursor) - step));
      else if (ev.key === "Escape") { hover.textContent = ""; tip.style.display = "none"; }
      else return;
      ev.preventDefault();
    };
    plot.onblur = () => { hover.textContent = ""; tip.style.display = "none"; };
  }

  for (const fig of document.querySelectorAll("figure.chart")) {
    const chart = CHARTS[+fig.dataset.chart];
    buildLegend(chart, fig.querySelector(".legend"));
    const plot = fig.querySelector(".plot");
    const det = fig.querySelector("details.tbl");
    det.addEventListener("toggle", () => {
      const box = det.querySelector(".tables");
      if (det.open && !box.childNodes.length) buildTables(chart, box);
    });
    let w = 0, pending = false;
    new ResizeObserver(() => {
      if (pending || plot.clientWidth === w) return;
      pending = true;
      requestAnimationFrame(() => { pending = false; w = plot.clientWidth; draw(chart, plot); });
    }).observe(plot);
  }

  const btn = document.querySelector("button.theme");
  const modes = [["auto", "auto"], ["light", "light"], ["dark", "dark"]];
  let mi = 0;
  btn.addEventListener("click", () => {
    mi = (mi + 1) % modes.length;
    if (modes[mi][0] === "auto") document.documentElement.removeAttribute("data-theme");
    else document.documentElement.setAttribute("data-theme", modes[mi][0]);
    btn.textContent = "Theme: " + modes[mi][1];
    document.dispatchEvent(new Event("themechange"));
  });
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => document.dispatchEvent(new Event("themechange")));

  // ---- grid planes: heat maps with a time slider ----
  const PLANES = JSON.parse(document.getElementById("planes-data").textContent);
  function hexRgb(h) { h = h.trim().replace("#", ""); return [0, 2, 4].map(i => parseInt(h.substr(i, 2), 16)); }
  function lut(kind) {
    const cs = getComputedStyle(document.documentElement);
    const stops = [0, 1, 2, 3, 4].map(i => hexRgb(cs.getPropertyValue("--" + (kind === "div" ? "d" : "q") + i)));
    const out = new Uint8ClampedArray(255 * 3);
    for (let q = 0; q < 255; q++) {
      const u = q / 254 * 4, i = Math.min(3, Math.floor(u)), w = u - i;
      for (let c = 0; c < 3; c++) out[q * 3 + c] = stops[i][c] + (stops[i + 1][c] - stops[i][c]) * w;
    }
    return out;
  }
  function decode(b64) { const s = atob(b64), a = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) a[i] = s.charCodeAt(i); return a; }
  function value(qd, q) {
    if (q === 255) return NaN;
    if (qd.log) { const a = Math.log10(qd.lo), b = Math.log10(qd.hi); return Math.pow(10, a + q / 254 * (b - a)); }
    return qd.lo + q / 254 * (qd.hi - qd.lo);
  }
  const el = (tag, cls, parent, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text !== undefined) e.textContent = text; if (parent) parent.appendChild(e); return e; };

  for (const fig of document.querySelectorAll("figure.planes")) {
    const list = PLANES[+fig.dataset.planes];
    const st = { p: 0, q: 0, f: list[0].steps.length - 1, timer: null };
    const cache = new Map();
    const ctl = fig.querySelector(".controls"), cv = fig.querySelector("canvas"), tip = fig.querySelector(".tip");
    const cbar = fig.querySelector(".cbar"), det = fig.querySelector("details.tbl"), box = det.querySelector(".tables");
    const pl = () => list[st.p], qd = () => pl().quantities[Math.min(st.q, pl().quantities.length - 1)];
    const frame = () => { const k = st.p + "/" + st.q + "/" + st.f; if (!cache.has(k)) cache.set(k, decode(qd().frames[st.f])); return cache.get(k); };

    // controls: plane, quantity, time
    let seg = null;
    if (list.length > 1) {
      const lab = el("label", "", ctl, "Plane");
      seg = el("span", "seg", lab);
      list.forEach((p, i) => {
        const b = el("button", "", seg, p.name.split(" (")[0]); b.type = "button"; b.title = p.name;
        b.addEventListener("click", () => { st.p = i; st.f = Math.min(st.f, pl().steps.length - 1); sync(); });
      });
    }
    const ql = el("label", "", ctl, "Quantity");
    const sel = el("select", "", ql);
    sel.addEventListener("change", () => { st.q = +sel.value; sync(); });
    const play = el("button", "", ctl, "Play"); play.type = "button";
    const rng = el("input", "", ctl); rng.type = "range"; rng.min = 0; rng.step = 1; rng.setAttribute("aria-label", "Saved time");
    const when = el("span", "when", ctl);
    rng.addEventListener("input", () => { st.f = +rng.value; stop(); draw(); });
    function stop() { if (st.timer) { clearInterval(st.timer); st.timer = null; play.textContent = "Play"; } }
    play.addEventListener("click", () => {
      if (st.timer) { stop(); return; }
      if (st.f >= pl().steps.length - 1) st.f = 0;
      play.textContent = "Pause";
      draw();
      st.timer = setInterval(() => { if (st.f >= pl().steps.length - 1) { stop(); return; } st.f++; draw(); }, 700);
    });

    function sync() {
      if (seg) [...seg.children].forEach((b, i) => b.setAttribute("aria-pressed", i === st.p ? "true" : "false"));
      sel.textContent = "";
      pl().quantities.forEach((q, i) => { const o = el("option", "", sel, q.label); o.value = i; });
      st.q = Math.min(st.q, pl().quantities.length - 1); sel.value = st.q;
      rng.max = pl().steps.length - 1;
      draw();
    }

    function draw() {
      const p = pl(), q = qd(), a = frame(), L = lut(q.kind);
      rng.value = st.f;
      const t = p.times[st.f];
      when.textContent = (t !== null ? "t·Ωci = " + fmt(t) + " · " : "") + "step " + p.steps[st.f];
      cv.width = p.nx; cv.height = p.ny;
      const scale = Math.max(1, Math.min(Math.floor(520 / p.ny), Math.floor((fig.clientWidth - 34) / p.nx)));
      cv.style.width = p.nx * scale + "px"; cv.style.height = p.ny * scale + "px";
      cv.setAttribute("aria-label", q.label + " in the " + p.name + " at " + when.textContent + ". The values are in the data table.");
      const ctx = cv.getContext("2d"), img = ctx.createImageData(p.nx, p.ny);
      for (let i = 0; i < a.length; i++) {
        const v = a[i];
        if (v === 255) { img.data[i * 4 + 3] = 0; continue; }
        img.data[i * 4] = L[v * 3]; img.data[i * 4 + 1] = L[v * 3 + 1]; img.data[i * 4 + 2] = L[v * 3 + 2]; img.data[i * 4 + 3] = 255;
      }
      ctx.putImageData(img, 0, 0);
      drawBar(q, L, p.nx * scale);
      if (det.open) table();
    }

    function drawBar(q, L, width) {
      cbar.textContent = "";
      const W = Math.max(240, Math.min(420, width)), h = 12;
      const s = svg("svg", { width: W, height: h + 34, viewBox: "0 0 " + W + " " + (h + 34), role: "img",
        "aria-label": "Colour scale of " + q.label + " from " + fmt(q.lo) + " to " + fmt(q.hi) + (q.log ? ", logarithmic" : "") });
      cbar.appendChild(s);
      const id = "g" + Math.random().toString(36).slice(2);
      const g = svg("linearGradient", { id: id }, svg("defs", {}, s));
      for (let k = 0; k <= 16; k++) {
        const qq = Math.round(k / 16 * 254);
        svg("stop", { offset: (k / 16 * 100) + "%", "stop-color": "rgb(" + L[qq * 3] + "," + L[qq * 3 + 1] + "," + L[qq * 3 + 2] + ")" }, g);
      }
      svg("rect", { x: 0, y: 0, width: W, height: h, rx: 2, fill: "url(#" + id + ")" }, s);
      const ticks = [];
      if (q.log) {
        const a = Math.log10(q.lo), b = Math.log10(q.hi);
        for (let d = Math.ceil(a); d <= Math.floor(b); d++) ticks.push([(d - a) / (b - a), pow10(d)]);
        if (ticks.length < 2) { ticks.length = 0; ticks.push([0, fmt(q.lo)], [1, fmt(q.hi)]); }
      } else {
        const stp = niceStep(q.hi - q.lo, 5);
        for (let v = Math.ceil(q.lo / stp) * stp; v <= q.hi + stp * 1e-9; v += stp) ticks.push([(v - q.lo) / (q.hi - q.lo), tickLabel(Math.abs(v) < stp * 1e-9 ? 0 : v, stp)]);
      }
      for (const [u, lab] of ticks) {
        const x = u * W;
        const l = svg("line", { x1: x, x2: x, y1: h, y2: h + 4, "stroke-width": 1 }, s); l.style.stroke = "var(--axis)";
        const t = svg("text", { x: x, y: h + 16, "text-anchor": u < 0.02 ? "start" : u > 0.98 ? "end" : "middle", class: "tick" }, s);
        t.textContent = lab;
      }
      const cap = svg("text", { x: 0, y: h + 31, class: "xlab" }, s);
      cap.textContent = q.label + (q.log ? " (log scale)" : "") + "; values outside the scale take its end colour";
    }

    function cellAt(ev) {
      const r = cv.getBoundingClientRect(), p = pl();
      const i = Math.floor((ev.clientX - r.left) / r.width * p.nx), j = Math.floor((ev.clientY - r.top) / r.height * p.ny);
      return (i < 0 || j < 0 || i >= p.nx || j >= p.ny) ? null : [i, j];
    }
    cv.addEventListener("pointermove", ev => {
      const c = cellAt(ev); if (!c) { tip.style.display = "none"; return; }
      const p = pl(), q = qd(), [i, j] = c, v = value(q, frame()[j * p.nx + i]);
      const xv = p.xs[i], yv = p.ys[p.ny - 1 - j];
      tip.textContent = "";
      el("div", "hd", tip, p.xlabel.split(" ")[0] + " = " + fmt(xv) + ", " + p.ylabel.split(" ")[0] + " = " + fmt(yv));
      const row = el("div", "row", tip); el("b", "", row, "≈ " + fmt(+v.toPrecision(3))); el("i", "", row, q.label);
      tip.style.display = "block";
      const r = cv.getBoundingClientRect(), px = ev.clientX - r.left, py = ev.clientY - r.top;
      let left = px + 14; if (left + tip.offsetWidth > fig.clientWidth - 20) left = px - tip.offsetWidth - 14;
      tip.style.left = Math.max(0, left) + "px"; tip.style.top = Math.max(0, py - tip.offsetHeight / 2) + "px";
    });
    cv.addEventListener("pointerleave", () => { tip.style.display = "none"; });

    function table() {
      const p = pl(), q = qd(), a = frame();
      box.textContent = "";
      const t = el("table", "", box), hr = t.createTHead().insertRow();
      el("th", "n", hr, p.ylabel.split(" ")[0] + " \\ " + p.xlabel.split(" ")[0]);
      for (let i = 0; i < p.nx; i++) el("th", "n", hr, fmt(p.xs[i]));
      const tb = t.createTBody();
      for (let j = 0; j < p.ny; j++) {
        const r = tb.insertRow(); const c0 = r.insertCell(); c0.className = "n"; c0.textContent = fmt(p.ys[p.ny - 1 - j]);
        for (let i = 0; i < p.nx; i++) { const c = r.insertCell(); c.className = "n"; c.textContent = fmt(+value(q, a[j * p.nx + i]).toPrecision(3)); }
      }
    }
    det.addEventListener("toggle", () => { if (det.open) table(); });
    document.addEventListener("themechange", draw);
    let w0 = 0;
    new ResizeObserver(() => { if (fig.clientWidth !== w0) { w0 = fig.clientWidth; draw(); } }).observe(fig);
    sync();
  }
})();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()
