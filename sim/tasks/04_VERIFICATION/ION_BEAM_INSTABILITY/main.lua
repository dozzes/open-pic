--[[
   VERIFICATION: right-hand resonant ion/ion beam instability

   A cold core (n_c = (1 - f_b) n0, at rest) and a cold ion beam
   (n_b = f_b n0, velocity v_b along B0 = B0 x) in a periodic box; the
   massless electrons drift with u_e = f_b v_b, so J = 0 at the start.
   Transverse waves with k parallel to B0 and exp i(k x - w t) obey
   (units Wci, VA, di; s = +1 for the right-hand, s = -1 for the left-hand
   polarisation)
      k^2 - s (w - k u_e) + (1 - f_b) w/(w + s)
                         + f_b (w - k v_b)/(w - k v_b + s) = 0,
   a cubic in w. For f_b = 0.015 and v_b = 10 VA the right-hand branch is
   unstable for k di < ~0.17 (the beam ions see the wave Doppler-shifted to
   -Wci); in the periodic box (L = 128 di) the fastest mode is m = 2,
   k = 0.0982/di, with w = 0.140 + 0.180 i (Wci). The left-hand branch is
   stable. The roots are found here by Durand-Kerner iteration.

   Seed: a weak linearly polarised field dBy = A cos(k x) (half R, half L),
   A = 2e-4 B0. Both loads are quiet lattices, so the seed dominates the
   discreteness noise by orders of magnitude.

   Diagnostics: Z_R(t) = sum_x (By - i Bz) exp(-i k x) / N_x (the mode
   amplitude of the right-hand wave of mode m, in G). The growth rate is the
   slope of ln |Z_R| in the window 10 A_R(0) < |Z_R| < 0.1 max |Z_R| (the
   unstable root dominates, saturation not yet reached), and the real
   frequency is the slope of -arg Z_R in the same window.

   Parameters: h = di, 130 x 6 x 6 cells (128 x 4 x 4 periodic), core 27 and
   beam 8 particles per cell, tau = 0.02/Wci, t_end = 70/Wci.

   Checks: gamma and w_r vs linear theory within 5 % (measured: 0.4 % and
   1.1 %), the left-hand projection below 0.1 of the right-hand one at the end of
   the window, no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local em_field  = require("em_field")
local verify    = require("verify")

verify.start("ION_BEAM_INSTABILITY")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local h = di
local NX, NY, NZ = 130, 6, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local Lx = (NX - 2)*h
local fb, vb = 0.015, 10.0                     -- beam fraction, speed / VA
local m  = 2
local k  = 2.0*math.pi*m/(Lx/di)               -- k di
local A  = 2.0e-4*B0

-- linear theory: cubic in w for polarisation s, roots by Durand-Kerner
local function cmul(a, b) return { a[1]*b[1] - a[2]*b[2], a[1]*b[2] + a[2]*b[1] } end
local function cdiv(a, b)
   local d = b[1]*b[1] + b[2]*b[2]
   return { (a[1]*b[1] + a[2]*b[2])/d, (a[2]*b[1] - a[1]*b[2])/d }
end
local function polymul(p, q)                   -- real coefficients, highest first
   local r = {}
   for i = 1, #p + #q - 1 do r[i] = 0.0 end
   for i = 1, #p do for j = 1, #q do r[i + j - 1] = r[i + j - 1] + p[i]*q[j] end end
   return r
end
local function polyadd(p, q)
   local n = math.max(#p, #q)
   local r = {}
   for i = 1, n do
      r[i] = (p[i - n + #p] or 0.0) + (q[i - n + #q] or 0.0)
   end
   return r
end
local function roots(s)
   local ue = fb*vb
   local a  = { -s, k*k + s*k*ue }             -- k^2 - s (w - k ue)
   local w1 = { 1.0, s }                       -- w + s
   local w2 = { 1.0, -k*vb + s }               -- w - k vb + s
   local p = polyadd(polyadd(polymul(polymul(a, w1), w2),
                             polymul({ (1.0 - fb), 0.0 }, w2)),
                     polymul({ fb, -fb*k*vb }, w1))
   local c = {}
   for i = 1, #p do c[i] = p[i]/p[1] end     -- monic, degree #p - 1
   local n = #c - 1
   local z = {}
   for i = 1, n do z[i] = { 0.4*math.cos(2.0*math.pi*i/n + 0.3), 0.9*math.sin(2.0*math.pi*i/n + 0.3) } end
   for _ = 1, 500 do
      for i = 1, n do
         local v = { 1.0, 0.0 }
         for j = 2, #c do v = cmul(v, z[i]); v[1] = v[1] + c[j] end
         local d = { 1.0, 0.0 }
         for j = 1, n do
            if j ~= i then d = cmul(d, { z[i][1] - z[j][1], z[i][2] - z[j][2] }) end
         end
         local dz = cdiv(v, d)
         z[i] = { z[i][1] - dz[1], z[i][2] - dz[2] }
      end
   end
   local best = z[1]
   for i = 2, n do if z[i][2] > best[2] then best = z[i] end end
   return best
end
local wR, wL = roots(1.0), roots(-1.0)

em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0, 0.0, 0.0)
for i = 0, NX - 1 do
   local by = A*math.cos(k*i*h/di)             -- By sits at x = i h
   for j = 0, NY - 1 do
   for kk = 0, NZ - 1 do
      pic_grid:at(i, j, kk).B.y = by
   end
   end
end

pic_particle_groups:create_group("core", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("beam", 1.0, 1.0, Diagnostics.save_grid_values)
local n_core = loading.lattice{ group = "core", dens = (1.0 - fb)*n0, d = h/3 }
local n_beam = loading.lattice{ group = "beam", dens = fb*n0, d = h/2,
                                v = DblVector(vb*sp.VA, 0.0, 0.0) }
local parts = n_core + n_beam

local tau   = 0.02/sp.Wci
local steps = plasma.steps(70.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "ION_BEAM_INSTABILITY"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"particles", parts},
   {"n_b/n0", fb}, {"v_b/VA", vb}, {"mode m", m}, {"k*di", k},
   {"theory R: w_r/Wci", wR[1]}, {"theory R: gamma/Wci", wR[2]},
   {"theory L: gamma/Wci", wL[2]}, {"seed A/B0", A/B0},
})

-- projections (By + i s Bz) exp(-i k x) / N, averaged over the interior y, z
local function project()
   local Rr, Ri, Lr, Li = 0.0, 0.0, 0.0, 0.0
   local n = 0
   for i = 1, NX - 2 do
      local c, sn = math.cos(k*i*h/di), math.sin(k*i*h/di)
      for j = 1, NY - 2 do
      for kk = 1, NZ - 2 do
         local B = pic_grid:at(i, j, kk).B
         -- s = -1 (R): (By - i Bz)(c - i sn); s = +1 (L): (By + i Bz)(c - i sn)
         Rr = Rr + B.y*c - B.z*sn;  Ri = Ri - B.z*c - B.y*sn
         Lr = Lr + B.y*c + B.z*sn;  Li = Li + B.z*c - B.y*sn
         n = n + 1
      end
      end
   end
   return Rr/n, Ri/n, Lr/n, Li/n
end

local rec = { t = {}, lnR = {}, phR = {}, aR = {}, aL = {} }
local last = nil
local out = verify.series("mode", { "t_Wci", "ZR_B0", "ZL_B0", "argZR" })

local function sample()
   local t = pic_parameters.current_time_step*tau*sp.Wci
   local Rr, Ri, Lr, Li = project()
   local aR, aL = math.sqrt(Rr*Rr + Ri*Ri), math.sqrt(Lr*Lr + Li*Li)
   local a = math.atan(Ri, Rr)
   if last ~= nil then
      local d = a - last.raw
      while d >  math.pi do d = d - 2*math.pi end
      while d < -math.pi do d = d + 2*math.pi end
      last = { raw = a, phase = last.phase + d }
   else
      last = { raw = a, phase = a }
   end
   table.insert(rec.t, t); table.insert(rec.lnR, math.log(aR))
   table.insert(rec.phR, last.phase)
   table.insert(rec.aR, aR); table.insert(rec.aL, aL)
   out.add(t, aR/B0, aL/B0, last.phase)
end

callbacks.install()
sample()
callbacks.on_end(function()
   if pic_parameters.current_time_step % 10 == 0 then sample() end
end)
callbacks.on_end(verify.at_last_step(function()
   local amax = 0.0
   for i = 1, #rec.aR do amax = math.max(amax, rec.aR[i]) end
   local lo, hi = 10.0*rec.aR[1], 0.1*amax
   local t, y, p = {}, {}, {}
   local i_end = 1
   for i = 1, #rec.aR do
      if rec.aR[i] >= hi then break end
      if rec.aR[i] > lo then
         table.insert(t, rec.t[i]); table.insert(y, rec.lnR[i]); table.insert(p, rec.phR[i])
         i_end = i
      end
   end
   verify.info(string.format("saturation |dB_R|/B0 = %.3f; fit window t*Wci = %.1f .. %.1f (%d samples)",
                             amax/B0, t[1] or 0.0, t[#t] or 0.0, #t))
   if #t < 10 then
      verify.check("samples missing in the linear window", 10 - #t, 0)
      return
   end
   local g = verify.fit_slope(t, y)
   local w = -verify.fit_slope(t, p)
   verify.info(string.format("R mode m = %d: gamma = %.4f (theory %.4f), w_r = %.4f (theory %.4f); L theory gamma %.4f",
                             m, g, wR[2], w, wR[1], wL[2]))
   -- fitted and theoretical growth through the centre of the fit window
   local tm, ym = 0.0, 0.0
   for i = 1, #t do tm = tm + t[i]; ym = ym + y[i] end
   tm, ym = tm/#t, ym/#t
   local fit = verify.series("growth", { "t_Wci", "fit_B0", "theory_B0" })
   for i = 1, #t do
      fit.add(t[i], math.exp(ym + g*(t[i] - tm))/B0, math.exp(ym + wR[2]*(t[i] - tm))/B0)
   end
   verify.check_close("gamma / Wci vs linear theory", g, wR[2], 0.05)
   verify.check_close("w_r / Wci vs linear theory", w, wR[1], 0.05)
   verify.check("|Z_L| / |Z_R| at the end of the window", rec.aL[i_end]/rec.aR[i_end], 0.1)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
