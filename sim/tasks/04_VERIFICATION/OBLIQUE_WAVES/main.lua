--[[
   VERIFICATION: oblique fast, Alfven (kinetic Alfven / ion-cyclotron) and
   slow waves in two dimensions

   The parallel tests (WAVE_DISPERSION, CP_ALFVEN_NONLINEAR) see one
   component of the curl and no pressure gradient; here three linear
   eigenmodes with k at 45 and 27 degrees to B0 run at once in a periodic
   x-y plane, so every component of the staggered curl and of grad p_e,
   the CIC scatter and gather in two directions and the compressional
   (density) response enter. The standard oblique-wave test of hybrid and
   Hall-MHD codes (e.g. Winske & Omidi 1996; Toth et al. 2008).

   Linear theory: cold ions, massless isothermal electrons (c_s^2 = 0.1
   V_A^2), B0 along x, k = (kx, ky, 0), unknowns n, u, b (7 x 7):
      -i w u = E_p + u x x,               -i w n + i k.u = 0,
      E = -(U - j) x x - c_s^2 grad N,     j = curl b,   -i w b = -curl E,
   in units of Wci, V_A, d_i. Without the grid (E_p = E, U = u, N = n,
   grad = i k) the frequencies are the roots of the Hall-MHD relation
      (w^2 - k_par^2)(w^4 - w^2 k^2 (1 + c_s^2) + k_par^2 k^2 c_s^2)
         = w^2 k_par^2 k^2 (w^2 - k^2 c_s^2).
   The scheme model (the one that matched WAVE_DISPERSION and ION_ACOUSTIC
   in 1D, here per direction) has U = S u, N = S n, E_p = S E with
   S = sinc^2(kx h/2) sinc^2(ky h/2) (CIC scatter and gather) and the
   staggered differences i k_d, k_d = (2/h) (sin(kx h/2), sin(ky h/2), 0).
   Its eigenvectors are loaded: B on the staggered edges (div B = 0 to
   round-off), ion weights and velocities on a lattice.

   Parameters: 32 x 32 x 4 cells of h = 0.5 d_i (L = 16 d_i, periodic),
   8 cold ions per cell, tau = 0.02/Wci, 2 field substeps, t_end = 80/Wci
   (1.5 periods of the slow mode; later the noise of the cold lattice
   shifts the phase of the slow mode by a few 0.01 rad).
   Modes (box numbers mx, my; amplitude: the largest of |n|/n0 and
   |b|/B0 is 0.02):
                                w / Wci: continuum  scheme  ideal MHD
      fast      (1, 1)  theta = 45 deg      0.6316     0.6236    0.5698
      Alfven    (2, 1)  theta = 27 deg      0.5632     0.5704    0.7854
      slow      (1, 2)  theta = 63 deg      0.1157     0.1142    0.1194
   (the dispersive Hall terms move the Alfven branch 28 % below k_par V_A).
   Each frequency is measured from the phase slope of the Fourier
   projection of the mode's largest component (b for the fast and Alfven
   modes, the density for the slow mode).

   Checks: each w within 1 % of the scheme model and within 3 % of the
   continuum Hall-MHD root (the scheme correction is 1.3 .. 2.4 % at this
   h); each amplitude stays within 5 % of its start value; div B stays at
   round-off; no lost particles. Measured: -0.66 %, +0.18 %, +0.42 % from
   the scheme model; amplitudes within 3.5 %.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local callbacks = require("callbacks")
local verify    = require("verify")
local linear    = require("linear")
local C, cabs   = linear.C, linear.cabs

verify.start("OBLIQUE_WAVES")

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
local cells = 32
local NX, NY, NZ = cells + 2, cells + 2, 6        -- 4 cells + 2 ghosts in z
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true
local L = cells*hd                                -- in d_i

------------------------------------------------------------------------
-- linear algebra on small complex matrices (tables of linear.C)
------------------------------------------------------------------------

-- Gaussian elimination with partial pivoting; returns x of A x = b and
-- det A (A and b are copied)
local function csolve(A, b)
   local n = #A
   local M, r = {}, {}
   for i = 1, n do
      M[i] = {}
      for j = 1, n do M[i][j] = A[i][j] end
      r[i] = b and b[i] or C(0.0)
   end
   local det = C(1.0)
   for c = 1, n do
      local p, best = c, cabs(M[c][c])
      for i = c + 1, n do
         if cabs(M[i][c]) > best then p, best = i, cabs(M[i][c]) end
      end
      if p ~= c then M[p], M[c] = M[c], M[p]; r[p], r[c] = r[c], r[p]; det = -det end
      det = det*M[c][c]
      if best == 0.0 then return nil, C(0.0) end
      for i = c + 1, n do
         local f = M[i][c]/M[c][c]
         for j = c, n do M[i][j] = M[i][j] - f*M[c][j] end
         r[i] = r[i] - f*r[c]
      end
   end
   local x = {}
   for i = n, 1, -1 do
      local s = r[i]
      for j = i + 1, n do s = s - M[i][j]*x[j] end
      x[i] = s/M[i][i]
   end
   return x, det
end

local function shifted(A, w)
   local B = {}
   for i = 1, #A do
      B[i] = {}
      for j = 1, #A do B[i][j] = (i == j) and (A[i][j] - w) or A[i][j] end
   end
   return B
end

------------------------------------------------------------------------
-- the linear model: w X = A X, X = (n, ux, uy, uz, bx, by, bz)
------------------------------------------------------------------------

local function model(kx, ky, grid)
   local S, kd = 1.0, { kx, ky, 0.0 }
   if grid then
      local function sinc(a) return a == 0.0 and 1.0 or math.sin(a)/a end
      S  = (sinc(kx*hd/2)*sinc(ky*hd/2))^2
      kd = { math.sin(kx*hd/2)/(hd/2), math.sin(ky*hd/2)/(hd/2), 0.0 }
   end
   local i = C(0.0, 1.0)
   local function row() local r = {}; for c = 1, 7 do r[c] = C(0.0) end; return r end
   -- grid E as rows over X
   local E = { row(), row(), row() }
   -- -U x x = -S (0, uz, -uy)
   E[2][4] = E[2][4] - S
   E[3][3] = E[3][3] + S
   -- j x x = (0, jz, -jy), jy = i(kdz bx - kdx bz), jz = i(kdx by - kdy bx)
   E[2][6] = E[2][6] + i*kd[1]
   E[2][5] = E[2][5] - i*kd[2]
   E[3][5] = E[3][5] - i*kd[3]
   E[3][7] = E[3][7] + i*kd[1]
   -- -c_s^2 i k_d N, N = S n
   for c = 1, 3 do E[c][1] = E[c][1] - i*(cs2*kd[c]*S) end

   local A = { row(), row(), row(), row(), row(), row(), row() }
   -- w n = k.u
   A[1][2], A[1][3] = C(kx), C(ky)
   -- w u = i (S E + u x x)
   for c = 1, 3 do
      for j = 1, 7 do A[1 + c][j] = i*S*E[c][j] end
   end
   A[3][4] = A[3][4] + i
   A[4][3] = A[4][3] - i
   -- w b = k_d x E
   for j = 1, 7 do
      A[5][j] = kd[2]*E[3][j] - kd[3]*E[2][j]
      A[6][j] = kd[3]*E[1][j] - kd[1]*E[3][j]
      A[7][j] = kd[1]*E[2][j] - kd[2]*E[1][j]
   end
   return A
end

-- continuum frequencies w > 0 (slow, Alfven, fast) from the cubic in w^2
local function continuum(kx, ky)
   local a, K, c = kx*kx, kx*kx + ky*ky, cs2
   local function f(W)
      return W^3 - W^2*(K*(1 + c) + a + a*K) + W*(a*K*c + a*K*(1 + c) + a*K*K*c) - a*a*K*c
   end
   local roots, Wmax, nscan = {}, 4.0*(K*(1 + c) + a + a*K), 20000
   local W0, f0 = 0.0, f(0.0)
   for s = 1, nscan do
      local W1 = Wmax*s/nscan
      local f1 = f(W1)
      if f0*f1 < 0.0 then
         local lo, hi, flo = W0, W1, f0
         for _ = 1, 100 do
            local mid = 0.5*(lo + hi)
            local fm = f(mid)
            if fm*flo <= 0.0 then hi = mid else lo, flo = mid, fm end
         end
         table.insert(roots, math.sqrt(0.5*(lo + hi)))
      end
      W0, f0 = W1, f1
   end
   return roots
end

-- root of det(A - w I) near w0 and its eigenvector (inverse iteration)
local function eigenmode(A, w0)
   local w = linear.solve(function(z) local _, d = csolve(shifted(A, z)); return d end,
                          C(w0), C(w0*1.001))
   assert(w ~= nil and math.abs(w.im) < 1e-8*math.abs(w.re), "no real root near " .. w0)
   local x = {}
   for c = 1, 7 do x[c] = C(1.0, 0.1*c) end
   local Bs = shifted(A, C(w.re*(1.0 + 1e-9)))
   for _ = 1, 4 do
      x = csolve(Bs, x)
      local m = 0.0
      for c = 1, 7 do m = math.max(m, cabs(x[c])) end
      for c = 1, 7 do x[c] = x[c]/m end
   end
   return w.re, x
end

------------------------------------------------------------------------
-- the three modes
------------------------------------------------------------------------

local amp = 0.02
local modes = {
   { name = "fast",   mx = 1, my = 1, branch = 3 },
   { name = "Alfven", mx = 2, my = 1, branch = 2 },
   { name = "slow",   mx = 1, my = 2, branch = 1 },
}
for _, md in ipairs(modes) do
   md.kx, md.ky = 2*math.pi*md.mx/L, 2*math.pi*md.my/L
   local k2 = md.kx^2 + md.ky^2
   local cos2 = md.kx^2/k2
   local wc = continuum(md.kx, md.ky)
   assert(#wc == 3, "continuum: expected 3 roots")
   md.w_cont = wc[md.branch]
   -- ideal MHD: Alfven k_par, fast/slow from w^4 - w^2 k^2 (1 + c) + k^2 k_par^2 c
   local disc = math.sqrt((1 + cs2)^2 - 4*cs2*cos2)
   md.w_mhd = ({ math.sqrt(k2*((1 + cs2) - disc)/2), md.kx,
                 math.sqrt(k2*((1 + cs2) + disc)/2) })[md.branch]
   -- the grid-free model reproduces the cubic
   local wcheck = eigenmode(model(md.kx, md.ky, false), md.w_cont)
   assert(math.abs(wcheck/md.w_cont - 1) < 1e-8, "7 x 7 model vs cubic")
   md.w_grid, md.x = eigenmode(model(md.kx, md.ky, true), md.w_cont)
   -- amplitude: the largest of |n| and |b| is amp
   local m, ic = 0.0, 1
   for _, c in ipairs({ 1, 5, 6, 7 }) do
      if cabs(md.x[c]) > m then m, ic = cabs(md.x[c]), c end
   end
   for c = 1, 7 do md.x[c] = md.x[c]*(amp/m) end
   md.measure = ic                                -- 1: density, 5..7: bx, by, bz
end

-- Re (X_c exp(i k.r)) with r in d_i
local function wave(md, c, x, y)
   local ph = md.kx*x + md.ky*y
   local z = md.x[c]
   return z.re*math.cos(ph) - z.im*math.sin(ph)
end

------------------------------------------------------------------------
-- fields and particles
------------------------------------------------------------------------

-- B on the staggered edges: Bx at ((i+1/2) h, j h), By at (i h, (j+1/2) h),
-- Bz at (i h, j h) (k z = 0)
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      local bx, by, bz = 1.0, 0.0, 0.0
      for _, md in ipairs(modes) do
         bx = bx + wave(md, 5, (i + 0.5)*hd, j*hd)
         by = by + wave(md, 6, i*hd, (j + 0.5)*hd)
         bz = bz + wave(md, 7, i*hd, j*hd)
      end
      for kk = 0, NZ - 1 do
         local cell = pic_grid:at(i, j, kk)
         cell.B.x, cell.B.y, cell.B.z = B0*bx, B0*by, B0*bz
         cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
      end
   end
end

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local d = h/2
local nl = 2*cells
local nlz = 2*(NZ - 2)
local parts = 0
for i = 0, nl - 1 do
   local x = h + (i + 0.5)*d
   for j = 0, nl - 1 do
      local y = h + (j + 0.5)*d
      local dn, ux, uy, uz = 0.0, 0.0, 0.0, 0.0
      for _, md in ipairs(modes) do
         dn = dn + wave(md, 1, x/di, y/di)
         ux = ux + wave(md, 2, x/di, y/di)
         uy = uy + wave(md, 3, x/di, y/di)
         uz = uz + wave(md, 4, x/di, y/di)
      end
      local w = n0*(1.0 + dn)*d*d*d
      local v = DblVector(ux*sp.VA, uy*sp.VA, uz*sp.VA)
      for kk = 0, nlz - 1 do
         local z = h + (kk + 0.5)*d
         pic_particles:add("ions", DblVector(x, y, z), v, w)
         parts = parts + 1
      end
   end
end

local dt = 0.02
local t_end = 80.0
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

local params = {
   {"case", "OBLIQUE_WAVES"}, {"h/di", hd}, {"tau*Wci", dt},
   {"cells", cells .. " x " .. cells .. " x 4 (periodic)"}, {"particles", parts},
   {"c_s/V_A", cs/sp.VA}, {"Te_eV", Te/plasma.eV}, {"amplitude", amp},
}
for _, md in ipairs(modes) do
   table.insert(params, { md.name, string.format(
      "(%d, %d): w continuum %.5f, scheme %.5f, ideal MHD %.5f", md.mx, md.my,
      md.w_cont, md.w_grid, md.w_mhd) })
end
plasma.write_params("lua_params.txt", params)

------------------------------------------------------------------------
-- measurement
------------------------------------------------------------------------

-- complex projection of the measured component on exp(-i k.r) over the
-- interior; the staggering only adds a constant phase
local function project(md)
   local re, im = 0.0, 0.0
   local c = md.measure
   for i = 1, NX - 2 do
      for j = 1, NY - 2 do
         local f = 0.0
         for kk = 1, NZ - 2 do
            local cell = pic_grid:at(i, j, kk)
            if c == 1 then f = f + cell.NP/n0
            elseif c == 5 then f = f + cell.B.x/B0
            elseif c == 6 then f = f + cell.B.y/B0
            else f = f + cell.B.z/B0 end
         end
         local ph = md.kx*i*hd + md.ky*j*hd
         re = re + f*math.cos(ph)
         im = im - f*math.sin(ph)
      end
   end
   local nrm = 2.0/(cells*cells*(NZ - 2))
   return re*nrm, im*nrm
end

local T = {}
for _, md in ipairs(modes) do md.A, md.PH = {}, {} end
local cols = { "t_Wci" }
for _, md in ipairs(modes) do table.insert(cols, md.name) end
local amp_series = verify.series("amplitudes", cols)
local ph_series = verify.series("phases", cols)
local divB0, divB_max = nil, 0.0

local function max_divB()
   local m = 0.0
   for i = 2, NX - 2 do
      for j = 2, NY - 2 do
         m = math.max(m, math.abs(verify.div_B(pic_grid, i, j, 2)))
      end
   end
   return m/B0
end

local function sample()
   local t = pic_parameters.current_time_step*dt
   table.insert(T, t)
   local row = { t }
   for _, md in ipairs(modes) do
      local re, im = project(md)
      local a = math.sqrt(re*re + im*im)
      local raw = math.atan(im, re)
      local ph = md.PH
      if #ph > 0 then
         local dph = raw - ph[#ph]
         raw = ph[#ph] + dph - 2*math.pi*math.floor((dph + math.pi)/(2*math.pi))
      end
      table.insert(ph, raw)
      table.insert(md.A, a)
      table.insert(row, a)
   end
   amp_series.add(table.unpack(row))
   local prow = { t }
   for _, md in ipairs(modes) do table.insert(prow, md.PH[#md.PH]) end
   ph_series.add(table.unpack(prow))
   local db = max_divB()
   divB0 = divB0 or db
   divB_max = math.max(divB_max, db)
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
   local res = verify.series("measured", { "mx", "my", "w", "w_scheme", "w_continuum", "w_mhd" })
   for _, md in ipairs(modes) do
      local w = -verify.fit_slope(T, md.PH)
      local amin, amax = math.huge, 0.0
      for i = 1, #md.A do
         amin, amax = math.min(amin, md.A[i]), math.max(amax, md.A[i])
      end
      local a0 = md.A[1]
      verify.info(string.format(
         "%-6s (%d, %d) via %s: w = %.5f; scheme %.5f (%+.2f %%), continuum %.5f (%+.2f %%), ideal MHD %.5f",
         md.name, md.mx, md.my, ({ "n", "", "", "", "bx", "by", "bz" })[md.measure], w,
         md.w_grid, 100*(w/md.w_grid - 1), md.w_cont, 100*(w/md.w_cont - 1), md.w_mhd))
      verify.info(string.format("%-6s amplitude %.4e, range %.3f .. %.3f of the start",
         md.name, a0, amin/a0, amax/a0))
      res.add(md.mx, md.my, w, md.w_grid, md.w_cont, md.w_mhd)
      verify.check_close(md.name .. ": w vs scheme model", w, md.w_grid, 0.01)
      verify.check_close(md.name .. ": w vs continuum Hall-MHD", w, md.w_cont, 0.03)
      verify.check(md.name .. ": max |A/A0 - 1|",
         math.max(amax/a0 - 1.0, 1.0 - amin/a0), 0.05)
   end
   verify.info(string.format("max |div B| h / B0: %.2e at the start, %.2e over the run", divB0, divB_max))
   verify.check("max |div B| h / B0", divB_max, 1e-10)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
