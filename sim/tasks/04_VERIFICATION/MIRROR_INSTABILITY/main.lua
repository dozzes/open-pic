--[[
   VERIFICATION: mirror instability

   Protons with a bi-Maxwellian distribution, T_perp/T_par = 1.7 and
   beta_par = 5 (beta_perp = 8.5), cold massless electrons. The mirror
   criterion beta_perp (T_perp/T_par - 1) > 1 holds (5.0): a
   non-propagating compressive mode (dB along B0 anticorrelated with the
   density) grows at oblique k by the Landau (transit) resonance of the
   ions with v_par ~ 0 (Hasegawa 1969; Southwood & Kivelson 1993; the hybrid
   simulations of McKean et al. 1994, Hellinger 2007).

   Geometry: a periodic box along x, the wave vectors along x, and
   B0 = B0 (cos theta, sin theta, 0) with tan theta = 2 (theta = 63.4 deg,
   near the fastest mirror angle). The parallel ion-cyclotron (EMIC)
   instability, the competitor of every mirror test, needs k along B0 and
   cannot grow in this box (at these parameters it outgrows the mirror
   mode: 0.068 against 0.050 Wci); the oblique ion-cyclotron branch is
   damped at theta = 63 deg. A 2D box with B0 along an axis would hold
   both.

   Linear theory: tools/mirror_theory.py, the hot-plasma susceptibility of
   bi-Maxwellian protons (Stix 1992) with the hybrid massless electrons;
   it reproduces the parallel relation of sim/lib/linear.lua at
   k_perp -> 0 and the mirror threshold (with and without electron
   pressure). Box modes m (k = 2 pi m / L, L = 40 pi d_i, k d_i = m/20):
      m = 3  k = 0.15  gamma = 0.02908 Wci
      m = 5  k = 0.25  gamma = 0.04365 Wci
      m = 7  k = 0.35  gamma = 0.04960 Wci   (the fastest)
      m = 9  k = 0.45  gamma = 0.04007 Wci
   (purely growing; m >= 12 is stable).

   Loading. At beta 5 the thermal fluctuations of a random (or of any
   cell-to-cell different) load reach ~1e-2 B0 per mode, the level of the
   signal, so the protons are a quiet start: the same 1000 velocities in
   every cell, gyrotropic about x and turned to B0. The growth is set by
   the few ions near the transit resonance v_par ~ 0, and a random-like set
   resolves them too coarsely: with loading.quiet_maxwellian the rates were
   8 .. 20 % above the theory, and depended on the set. Here v_par is on a
   uniform grid with Maxwellian weights (loading.gridded_maxwellian: 40
   values up to 4 thermal speeds, 5 speeds v_perp at the Gauss-Laguerre
   nodes, 5 gyrophases). Flux tubes across the box (the tubes option) do not
   work: the ions stream along the oblique B0 across the tubes and mix the
   sets, which is noise again.

   Setup: 192 x 4 x 4 cells of h = 0.65 d_i, periodic, 1000 protons per
   cell, tau = 0.05/Wci, 2 field substeps, t_end = 50/Wci.
   Seed: the four modes, dB along y (in the plane of k and B0, normal to
   k), |dB| = 3e-4 B0 each (dB_par = 2.7e-4 B0).

   Measured: the Fourier projection of dB_par = dB . b0 = sin(theta) dB_y
   on each seeded mode. The growth rate is the least-squares slope of
   ln|dB_par| over t = 10 .. 50 / Wci (after the start-up transient of the
   seed, which is not the eigenmode).
   Result: the error of gamma against the theory, by seed and grid step,
      seed / B0   h / d_i   m = 3    m = 5    m = 7    m = 9
      3e-3        0.98      -4.2 %   -1.1 %   -2.8 %   -9.7 %
      3e-3        0.65      -4.4     -1.4     -2.9     -8.2
      3e-4        0.98      -4.4     -0.1     -0.7     -5.2
      3e-4        0.65      -4.5     +0.3     +0.4     +0.6   (this case)
      3e-4        0.49      -4.2     +0.4     +0.5     +1.0   (tau / 2)
   Two causes, and both have to go: a seed of 3e-3 is not small enough for
   the linear theory, and the grid slows the short waves (m = 9 has 14 cells
   per wavelength at h = 0.98 d_i, 21 here). The rest at m = 3 is the finite
   velocity set: the linear response of the same 1000 velocities over the
   same window gives -4.1 %.

   Checks: gamma(3), gamma(5), gamma(7), gamma(9) within 6, 2, 2, 3 % of the
   theory; the mode is non-propagating (the phase drift |w_r| < 0.2 gamma);
   dB_par and the density of mode 7 are anticorrelated; T_perp/T_par falls
   during the run; no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("MIRROR_INSTABILITY")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di, VA = sp.di, sp.VA

local beta_par, Aniso = 5.0, 1.7
local cells = 192
local L     = 40*math.pi                          -- in d_i
local hd    = L/cells
local h     = hd*di
local NX, NY, NZ = cells + 2, 6, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local cth, sth = 1/math.sqrt(5), 2/math.sqrt(5)   -- tan theta = 2

-- python tools/mirror_theory.py --case: mirror_root(k sin theta, k cos theta, 5, 1.7)
local modes = {
   { m = 3, gamma = 0.029081, tol = 0.06 },
   { m = 5, gamma = 0.043648, tol = 0.02 },
   { m = 7, gamma = 0.049599, tol = 0.02 },
   { m = 9, gamma = 0.040065, tol = 0.03 },
}
local main = 3                                    -- the fastest, m = 7
local seed = 3.0e-4

-- B0 plus the seeds dB_y = seed cos(k x + phase); By sits at x = i h
for _, md in ipairs(modes) do
   md.k = 2*math.pi*md.m/L
   md.phase = 0.7*md.m                            -- fixed, distinct phases
end
for i = 0, NX - 1 do
   local dby = 0.0
   for _, md in ipairs(modes) do dby = dby + seed*math.cos(md.k*i*hd + md.phase) end
   for j = 0, NY - 1 do
      for kk = 0, NZ - 1 do
         local cell = pic_grid:at(i, j, kk)
         cell.B.x, cell.B.y, cell.B.z = B0*cth, B0*(sth + dby), 0.0
         cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
      end
   end
end

-- protons: bi-Maxwellian about b0, thermal speeds sqrt(T/m) = sqrt(beta/2) V_A;
-- the quiet set (the same in every cell, v_par on a uniform grid with
-- Maxwellian weights) is gyrotropic about x and is turned by theta about z
local spar  = math.sqrt(beta_par/2)*VA
local sperp = spar*math.sqrt(Aniso)
local nq = 10
pic_particle_groups:create_group("protons", 1.0, 1.0, Diagnostics.save_grid_values)
local gid = pic_particle_groups:get_group("protons").id
local quiet = loading.gridded_maxwellian(h, nq, { spar, sperp, sperp }, 4242, 40, 5, 4.0)
local function vel(x, y, z)
   local u1, u2, u3, w = quiet(x, y, z)
   return u1*cth - u2*sth, u1*sth + u2*cth, u3, w
end
local parts = loading.lattice{ group = "protons", dens = n0, d = h/nq, v = vel }

local dt = 0.05
local t_fit = 10.0                                -- start of the fit window
local t_end = 50.0
local steps = plasma.steps(t_end/dt)
pic_parameters.tau = dt/sp.Wci
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.field_substeps = 2
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "MIRROR_INSTABILITY"}, {"h/di", hd}, {"tau*Wci", dt},
   {"cells", cells .. " x 4 x 4 (periodic)"}, {"particles", parts},
   {"beta_par", beta_par}, {"T_perp/T_par", Aniso}, {"theta (k, B0), deg", math.deg(math.atan(2.0))},
   {"mirror criterion beta_perp (A - 1) - 1", beta_par*Aniso*(Aniso - 1) - 1},
   {"seed |dB|/B0", seed},
   {"gamma m = 3 5 7 9", string.format("%.5f %.5f %.5f %.5f",
      modes[1].gamma, modes[2].gamma, modes[3].gamma, modes[4].gamma)},
})

------------------------------------------------------------------------
-- measurement
------------------------------------------------------------------------

-- projections of dB_par/B0 = sin(theta) dB_y/B0 and NP/n0 - 1 on exp(-i k x);
-- By and NP both sit at x = i h
local function project(md)
   local bre, bim, nre, nim = 0.0, 0.0, 0.0, 0.0
   for i = 1, NX - 2 do
      local fb, fn = 0.0, 0.0
      for j = 1, NY - 2 do
         for kk = 1, NZ - 2 do
            local cell = pic_grid:at(i, j, kk)
            fb = fb + sth*(cell.B.y/B0 - sth)
            fn = fn + cell.NP/n0 - 1.0
         end
      end
      local p = md.k*i*hd
      bre, bim = bre + fb*math.cos(p), bim - fb*math.sin(p)
      nre, nim = nre + fn*math.cos(p), nim - fn*math.sin(p)
   end
   local nrm = 2.0/(cells*(NY - 2)*(NZ - 2))
   return bre*nrm, bim*nrm, nre*nrm, nim*nrm
end

local function anisotropy()
   local N, vp, vv, vpp = 0.0, 0.0, 0.0, 0.0
   local mx, my, mz = 0.0, 0.0, 0.0
   for i = 0, pic_particles.size - 1 do
      local p = pic_particles:at(i)
      if p.group_id == gid and not p.inactive then
         local w, v = p.ni, p.v
         local par = v.x*cth + v.y*sth
         N = N + w
         mx, my, mz = mx + w*v.x, my + w*v.y, mz + w*v.z
         vp, vpp = vp + w*par, vpp + w*par*par
         vv = vv + w*(v.x*v.x + v.y*v.y + v.z*v.z)
      end
   end
   mx, my, mz, vp = mx/N, my/N, mz/N, vp/N
   local Tpar = vpp/N - vp*vp
   local Ttot = vv/N - (mx*mx + my*my + mz*mz)
   return ((Ttot - Tpar)/2)/Tpar
end

local T = {}
for _, md in ipairs(modes) do md.LB, md.PH, md.corr = {}, {}, {} end
local cols = { "t_Wci" }
for _, md in ipairs(modes) do table.insert(cols, "dBpar_m" .. md.m) end
local amp_series = verify.series("amplitudes", cols)
local an_series = verify.series("anisotropy", { "t_Wci", "Tperp_over_Tpar" })
local A_start, A_end = nil, nil

local function sample()
   local t = pic_parameters.current_time_step*dt
   table.insert(T, t)
   local row = { t }
   for _, md in ipairs(modes) do
      local bre, bim, nre, nim = project(md)
      local a = math.sqrt(bre*bre + bim*bim)
      table.insert(md.LB, math.log(math.max(a, 1e-300)))
      local raw = math.atan(bim, bre)
      local ph = md.PH
      if #ph > 0 then
         local d = raw - ph[#ph]
         raw = ph[#ph] + d - 2*math.pi*math.floor((d + math.pi)/(2*math.pi))
      end
      table.insert(ph, raw)
      -- normalised correlation Re(b n*)/(|b| |n|)
      local an = math.sqrt(nre*nre + nim*nim)
      table.insert(md.corr, (bre*nre + bim*nim)/math.max(a*an, 1e-300))
      table.insert(row, a)
   end
   amp_series.add(table.unpack(row))
end

local every = math.max(1, math.floor(0.5/dt + 0.5))  -- every 0.5 / Wci
local every_an = 20*every
callbacks.install()
callbacks.on_begin(function()
   if pic_parameters.current_time_step == 1 and #T == 0 then
      sample()
      A_start = anisotropy()
      an_series.add(0.0, A_start)
   end
end)
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % every == 0 then sample() end
   if n % every_an == 0 then
      A_end = anisotropy()
      an_series.add(n*dt, A_end)
   end
end)

local function slope(xs, ys, i1, i2)
   local sx, sy, sxx, sxy, nn = 0.0, 0.0, 0.0, 0.0, 0
   for i = i1, i2 do
      sx, sy = sx + xs[i], sy + ys[i]
      sxx, sxy = sxx + xs[i]*xs[i], sxy + xs[i]*ys[i]
      nn = nn + 1
   end
   return (nn*sxy - sx*sy)/(nn*sxx - sx*sx)
end

callbacks.on_end(verify.at_last_step(function()
   local mm = modes[main]
   -- window: t = 10 .. 50 / Wci, after the start-up transient of the seed
   -- (it is not the eigenmode), before the saturation
   local i1, i2 = nil, #T
   for i = 1, #T do
      if not i1 and T[i] >= t_fit - 1e-9 then i1 = i end
   end
   verify.check_true("fit window t >= " .. t_fit .. " / Wci holds 20 samples", i1 ~= nil and i2 >= i1 + 20)
   if not (i1 and i2 >= i1 + 20) then return end
   verify.info(string.format("fit window t = %.1f .. %.1f / Wci; mode 7 grows %.2e -> %.2e B0",
      T[i1], T[i2], math.exp(mm.LB[i1]), math.exp(mm.LB[i2])))
   local res = verify.series("measured", { "m", "k_di", "gamma", "gamma_theory", "w_r" })
   for _, md in ipairs(modes) do
      local g = slope(T, md.LB, i1, i2)
      local wr = -slope(T, md.PH, i1, i2)
      local c = 0.0
      for i = i1, i2 do c = c + md.corr[i] end
      c = c/(i2 - i1 + 1)
      md.g, md.wr, md.c = g, wr, c
      verify.info(string.format("m = %d: gamma = %.5f (theory %.5f, %+.1f %%), w_r = %+.5f, <corr(dB_par, n)> = %+.2f",
         md.m, g, md.gamma, 100*(g/md.gamma - 1), wr, c))
      res.add(md.m, md.k, g, md.gamma, wr)
   end
   for _, md in ipairs(modes) do
      verify.check_close(string.format("gamma(m = %d) / Wci vs kinetic theory", md.m), md.g, md.gamma, md.tol)
   end
   verify.check("m = 7 non-propagating: |w_r| / gamma", mm.wr/mm.g, 0.2)
   verify.check_true("m = 7: dB_par and density anticorrelated (corr < -0.8)", mm.c < -0.8)
   verify.info(string.format("T_perp/T_par: %.4f -> %.4f", A_start, A_end))
   verify.check_true("T_perp/T_par falls", A_end < A_start)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
