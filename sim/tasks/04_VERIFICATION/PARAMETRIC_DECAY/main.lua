--[[
   VERIFICATION: parametric decay instability of a circularly polarised
   Alfven wave

   A finite-amplitude circularly polarised wave (the pump, the exact
   nonlinear solution of CP_ALFVEN_NONLINEAR) is unstable when the plasma
   is compressible: it decays into a forward ion-acoustic wave and a
   backward Alfven wave (Galeev & Oraevskii 1963; Sagdeev & Galeev 1969;
   Derby 1978; Goldstein 1978), the standard benchmark of hybrid codes for
   solar-wind turbulence (Terasawa et al. 1986; Matteini et al. 2010).

   Cold ions, isothermal electrons (Te_isothermal, c_s^2 = 0.1 V_A^2),
   B0 along x. Pump: the left-hand wave of box mode m0 = 8 in a periodic
   256 x 4 x 4 box of h = 0.5 d_i (L = 128 d_i, k d_i = 0.3927,
   w = 0.3231 Wci), A = 0.4 B0, loaded as the scheme eigenmode. Seed:
   ux = eps V_A sum_m cos(q_m x + phi_m), m = 9 .. 16, eps = 1e-5, fixed
   pseudo-random phases. 8 cold ions per cell on a lattice, tau =
   0.02/Wci (the same rates as tau = 0.01 to 0.1 %), 2 field substeps,
   t_end = 200/Wci: the band reaches 3e-3 at t ~ 100, the pump depletes
   from t ~ 180.

   Theory: tools/parametric_decay_theory.py, the 6 x 6 linear stability
   problem of the pump in 1D Hall-MHD with cold ions and isothermal
   electrons (checked against the Derby-Goldstein relation for hall = 0).
   Box modes of the density, growth rate gamma / Wci and frequency
   w = -Im lambda (lab frame):
      m = 11  0.0437   12  0.0581   13  0.0604   14  0.0539   15  0.0359
   with w(13) = 0.153 Wci (phase speed 0.76 c_s along the pump). Ideal
   MHD (hall = 0) gives 0.0807 for m = 13: the test separates Hall-MHD.

   Checks: the fastest growing density mode is m = 12 .. 14; its growth
   rate within 6 % of the theory (measured +1.8 %); growth rates of
   m = 11 .. 14 within 15 % (the neighbours of m* come out -10 .. +7 %:
   they share the window of m*, and mode coupling in the band shifts
   them); frequency of the fastest mode within 3 % (measured -0.3 %); after saturation the
   pump loses at least 20 % of its amplitude and the backward daughter
   (lab wavenumber k - q, box mode m0 - m*) is the strongest transverse
   mode after the pump; no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("PARAMETRIC_DECAY")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

-- isothermal electrons with c_s^2 = 0.1 V_A^2 (c_s ~ sqrt(Te))
local cs2 = 0.1
local Te1 = 1.0*plasma.eV
local Te  = Te1*cs2*(sp.VA/plasma.sound_speed(sp, Te1))^2
local cs  = plasma.isothermal_electrons(sp, Te)

local hd    = 0.5                                 -- h / d_i
local h     = hd*di
local cells = 256
local NX    = cells + 2
local NT    = 6                                   -- 4 cells + 2 ghosts across
pic_grid.step = h
pic_grid:resize(NX, NT, NT)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local Lx = cells*hd                               -- in d_i
local m0 = 8
local k  = 2.0*math.pi*m0/Lx
local s  = 1                                      -- L (ion-cyclotron)
local A  = 0.4*B0

local function scheme_S(kk) local a = kk*hd/2; return (math.sin(a)/a)^2 end
local function scheme_kd(kk) return math.sin(kk*hd/2)/(hd/2) end
local function scheme_w(kk, ss)
   local a   = kk*hd/2
   local kd  = math.sin(a)/(hd/2)
   local eps = 1.0 - (math.sin(a)/a)^4
   local hall = kd*kd - eps
   return (-ss*hall + math.sqrt(hall*hall + 4*kd*kd))/2
end
local w_d = scheme_w(k, s)

-- theory (tools/parametric_decay_theory.py --k 0.392699 --A 0.4 --cs2 0.1 --L 128)
local theory = {
   [11] = { 0.043730, 0.176635 }, [12] = { 0.058081, 0.164246 },
   [13] = { 0.060376, 0.153084 }, [14] = { 0.053872, 0.143015 },
   [15] = { 0.035937, 0.133939 },
}
local gamma_mhd_13 = 0.0807

for i = 0, NX - 1 do
   local phi = k*i*hd
   for j = 0, NT - 1 do
   for kk = 0, NT - 1 do
      local cell = pic_grid:at(i, j, kk)
      cell.B.x, cell.B.y, cell.B.z = B0, A*math.cos(phi), s*A*math.sin(phi)
      cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   end
   end
end

-- seed: small parallel velocity in the unstable band, fixed phases
local eps = 1.0e-5
local seed = {}
local rng = 12345
local function rnd() rng = (rng*1103515245 + 12345) % 2147483648; return rng/2147483648 end
for m = 9, 16 do seed[m] = 2.0*math.pi*rnd() end

local f_u = -scheme_S(k)*(w_d/scheme_kd(k))/(1.0 - s*w_d)*sp.VA/B0
pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/2,
   v = function(x, y, z)
      local xd = x/di
      local phi = k*xd
      local ux = 0.0
      for m = 9, 16 do ux = ux + math.cos(2.0*math.pi*m*xd/Lx + seed[m]) end
      return eps*sp.VA*ux, f_u*A*math.cos(phi), f_u*s*A*math.sin(phi)
   end }

local dt = 0.02
local tau = dt/sp.Wci
local t_end = 200.0                   -- the pump depletes from t ~ 180
local steps = plasma.steps(t_end/dt)
pic_parameters.tau = tau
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
   {"case", "PARAMETRIC_DECAY"}, {"h/di", hd}, {"tau*Wci", dt},
   {"cells", cells .. " x 4 x 4 (periodic)"}, {"particles", parts},
   {"pump", string.format("L, m0 = %d, k d_i = %.4f, A/B0 = %.2f", m0, k, A/B0)},
   {"w/Wci scheme", w_d}, {"c_s/V_A", cs/sp.VA}, {"Te_eV", Te/plasma.eV},
   {"seed", string.format("ux = %.0e V_A, m = 9..16", eps)},
})

-- transverse averages on the interior nodes
local function profiles()
   local n, by, bz = {}, {}, {}
   local w = 1.0/(NT - 2)^2
   for i = 1, NX - 2 do
      local sn, sy, sz = 0.0, 0.0, 0.0
      for j = 1, NT - 2 do
      for kk = 1, NT - 2 do
         local c = pic_grid:at(i, j, kk)
         sn, sy, sz = sn + c.NP, sy + c.B.y, sz + c.B.z
      end
      end
      n[i], by[i], bz[i] = sn*w/n0 - 1.0, sy*w/B0, sz*w/B0
   end
   return n, by, bz
end

-- complex Fourier coefficient of a real profile at box mode m
local function fourier(f, m)
   local re, im = 0.0, 0.0
   local q = 2.0*math.pi*m/Lx
   for i = 1, NX - 2 do
      local a = q*i*hd
      re, im = re + f[i]*math.cos(a), im - f[i]*math.sin(a)
   end
   return 2*re/cells, 2*im/cells
end

-- transverse field at lab mode m (signed: m < 0 runs along -x) for the
-- polarisation that is left-hand about B0 along the propagation direction
-- of positive m: b = By + i Bz projected on exp(i q x)
local function bmode(by, bz, m)
   local re, im = 0.0, 0.0
   local q = 2.0*math.pi*m/Lx
   for i = 1, NX - 2 do
      local c, sn = math.cos(q*i*hd), math.sin(q*i*hd)
      re = re + by[i]*c + bz[i]*sn
      im = im + bz[i]*c - by[i]*sn
   end
   return math.sqrt(re*re + im*im)/cells
end

local MLO, MHI = 1, 20
local dn_cols = { "t_Wci" }
for m = MLO, MHI do table.insert(dn_cols, "n" .. m) end
local dn_series = verify.series("density_modes", dn_cols)
local b_cols = { "t_Wci" }
for m = -12, 20 do table.insert(b_cols, "b" .. (m < 0 and ("m" .. -m) or tostring(m))) end
local b_series = verify.series("field_modes", b_cols)

local T = {}
local LN = {}                                     -- LN[m][i] = ln |n_m|
local PH = {}                                     -- unwrapped phase of n_m
for m = MLO, MHI do LN[m], PH[m] = {}, {} end
local pump0, pump_end, bmodes_end = nil, nil, nil

local function sample()
   local t = pic_parameters.current_time_step*dt
   local n, by, bz = profiles()
   table.insert(T, t)
   local row = { t }
   for m = MLO, MHI do
      local re, im = fourier(n, m)
      local a = math.sqrt(re*re + im*im)
      table.insert(LN[m], math.log(math.max(a, 1e-300)))
      local raw = math.atan(im, re)
      local ph = PH[m]
      if #ph > 0 then
         local prev = ph[#ph]
         local d = raw - prev
         d = d - 2*math.pi*math.floor((d + math.pi)/(2*math.pi))
         raw = prev + d
      end
      table.insert(ph, raw)
      table.insert(row, a)
   end
   dn_series.add(table.unpack(row))
   local brow = { t }
   local bm = {}
   for m = -12, 20 do bm[m] = bmode(by, bz, m); table.insert(brow, bm[m]) end
   b_series.add(table.unpack(brow))
   pump0 = pump0 or bm[m0]
   pump_end, bmodes_end = bm[m0], bm
end

local function slope(xs, ys, i1, i2)
   local sx, sy, sxx, sxy, nn = 0.0, 0.0, 0.0, 0.0, 0
   for i = i1, i2 do
      sx, sy = sx + xs[i], sy + ys[i]
      sxx, sxy = sxx + xs[i]*xs[i], sxy + xs[i]*ys[i]
      nn = nn + 1
   end
   return (nn*sxy - sx*sy)/(nn*sxx - sx*sx)
end

local every = math.max(1, math.floor(0.5/dt + 0.5))  -- sample every 0.5 / Wci
callbacks.install()
callbacks.on_begin(function()
   if pic_parameters.current_time_step == 1 and #T == 0 then sample() end
end)
callbacks.on_end(function()
   if pic_parameters.current_time_step % every == 0 then sample() end
end)
callbacks.on_end(verify.at_last_step(function()
   -- fastest mode: the first one of the band to reach the level a_hi
   local a_hi = math.log(3e-3)
   local mstar, ihi = nil, nil
   for i = 1, #T do
      for m = 9, 16 do
         if LN[m][i] > a_hi then mstar, ihi = m, i; break end
      end
      if mstar then break end
   end
   verify.check_true("a density mode of the band m = 9 .. 16 grows to 3e-3", mstar ~= nil)
   if not mstar then return end
   verify.info(string.format("fastest mode m* = %d reaches 3e-3 at t = %.1f / Wci", mstar, T[ihi]))
   verify.check_true("fastest density mode is m = 12 .. 14", mstar >= 12 and mstar <= 14)

   -- linear window: the e-folding range of m* below a_hi, 4 e-folds long
   local tw = 4.0/theory[13][1]
   local ilo = ihi
   while ilo > 1 and T[ilo] > T[ihi] - tw do ilo = ilo - 1 end
   verify.info(string.format("fit window t = %.1f .. %.1f / Wci", T[ilo], T[ihi]))
   local gs = {}
   for m = 11, 14 do
      local g = slope(T, LN[m], ilo, ihi)
      local w = -slope(T, PH[m], ilo, ihi)
      gs[m] = g
      verify.info(string.format("m = %2d: gamma = %.5f (theory %.5f, %+.1f %%), w = %.4f (theory %.4f)",
         m, g, theory[m][1], 100*(g/theory[m][1] - 1), w, theory[m][2]))
      verify.series("measured", { "m", "gamma", "gamma_theory", "w", "w_theory" })
         .add(m, g, theory[m][1], w, theory[m][2])
   end
   local w_star = -slope(T, PH[mstar], ilo, ihi)
   verify.check_close("gamma(m*) / Wci vs Hall-MHD theory", gs[mstar], theory[mstar][1], 0.06)
   for m = 11, 14 do
      if m ~= mstar then
         verify.check_close(string.format("gamma(m = %d) / Wci vs theory", m), gs[m], theory[m][1], 0.15)
      end
   end
   verify.info(string.format("ideal MHD would give gamma(13) = %.4f", gamma_mhd_13))
   verify.check_close("w(m*) / Wci vs theory", w_star, theory[mstar][2], 0.03)

   -- saturation: pump depletion and the backward daughter wave
   verify.info(string.format("pump amplitude: %.4f -> %.4f B0", pump0, pump_end))
   verify.check("pump amplitude at t_end / start", pump_end/pump0, 0.8)
   local mb, bmax = nil, -1.0
   for m = -12, 20 do
      if m ~= m0 and bmodes_end[m] > bmax then mb, bmax = m, bmodes_end[m] end
   end
   verify.info(string.format("strongest daughter: mode %d (%.4f B0), expected m0 - m* = %d",
      mb, bmax, m0 - mstar))
   verify.check_true("strongest transverse mode after the pump is m0 - m* (+-1)",
      math.abs(mb - (m0 - mstar)) <= 1)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
