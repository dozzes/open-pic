--[[
   KELVIN_HELMHOLTZ_HALL: linear growth of the Kelvin-Helmholtz instability
   against compressible theory, and the asymmetry between two shear layers of
   opposite vorticity

   Ions flow along x with a double tanh profile between two reflecting walls,
       Vx(y) = U [tanh((y - ya)/lambda) - tanh((y - yb)/lambda) - 1],
   i.e. -U at the walls and +U in the middle, B0 along z (out of the flow
   plane). The lower layer (y = ya) has vorticity w_z = -dVx/dy < 0, so
   w . B < 0 (the ions gyrate in the same sense as the vortex rotates); the
   upper layer (y = yb) has w . B > 0. In ideal MHD the two layers are
   mirror images and grow at the same rate; the ion kinetic response (finite
   Larmor radius / gyroviscosity) breaks the mirror symmetry: FLR-MHD
   predicts faster growth for w . B < 0 (Nagano 1979; Huba 1996), the
   origin of the dawn-dusk asymmetry of the magnetopause KHI. Both layers
   share one run, so the ratio of their rates is measured directly.

   Theory: the compressible shear-layer eigenproblem (Blumen 1970),
       p'' - 2 U'/(U - c) p' - k^2 [1 - (U - c)^2/c_f^2] p = 0,  p' = 0 at walls,
   solved by linear.shear_mode with c_f^2 = VA^2 + c_s^2 + 2 vth_i^2 (B
   across the flow plane: magnetic pressure, isothermal electrons, ions with
   the 2D adiabatic index 2). The layers lie 11 lambda apart and couple by
   exp(-33 k) ~ 1 %: the even mode of the double profile (solved on the
   lower half with p' = 0 at the centre) has the single-layer rate,
   gamma = 0.0256 Wci (incompressible: 0.0311). The seed is that eigenmode
   (vx, vy), mirrored onto the upper layer, with max |vy| = 0.005 U.

   Measurement: the amplitude of each layer is the projection of the m = 1
   part of (vx, vy) onto the eigenmode (see amplitude()), fitted from
   t Wci = 10 until it reaches 10 times the seed. At the critical layer
   |vx| ~ (U/lambda)/gamma |vy| ~ 6 |vy|, and the Reynolds stress of that vx
   flattens the mean profile once |vy| ~ 0.03 VA (shear() reports it), so
   the linear window needs a small seed. The particles are loaded quietly
   (the same 64 thermal velocities in every cell): with a random Maxwellian
   the particle noise is comparable to the seed and the rates scatter by
   ~20 %, enough to hide the asymmetry.

   Checks: the mean rate of the two layers within 4 % of the compressible
   theory, each layer within 10 %, the w.B < 0 layer grows faster (the sign
   from FLR-MHD), and, as a regression check, the ratio of the rates is
   within 5 % of an earlier run (1.15; FLR-MHD gives no value for this
   profile). Measured (this setup):
   0.02695 (w.B < 0) and 0.02348 (w.B > 0), ratio 1.15, mean 0.99 of the
   theory. With B0 -> -B0 the asymmetry moves to the other layer, as it
   must: lower layer (now w.B > 0) 0.02284, upper (w.B < 0) 0.02657, ratio
   1.16, so it follows the sign of w . B, not the position on the grid.

   Field solver: field_substeps = 2 (RK4 Faraday, stable for the grid
   whistler w_max = 4 (di/h)^2 Wci, see WHISTLER_SUBSTEPS) and no cell
   resistivity, so the shear layers and the compressive perturbation are not
   diffused; the wall cells keep a resistivity (wall_resistivity).

   Parameters: h = di, 44 x 68 x 6 nodes (Lx = 42 di, one wavelength,
   k lambda = 0.449, the fastest-growing mode; Ly = 66 di), U = VA/2,
   lambda = 3 di (U/lambda = Wci/6), beta_e = 1 (isothermal), ion
   vth = 0.3 VA (rho_i/lambda = 0.1), 64 particles per cell,
   tau = 0.05/Wci, t_end = 160/Wci.

   Output: series_kh_layers.csv (t*Wci, amplitude of each layer in units of
   the seed, mean shear of each layer / initial U/lambda), grid planes
   z = NZ/2 every 1/8 of the run, verification_result.txt.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local em_field  = require("em_field")
local linear    = require("linear")
local verify    = require("verify")

verify.start("KELVIN_HELMHOLTZ_HALL")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local h = di
local NX, NY, NZ = 44, 68, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x     = true
pic_parameters.periodic_z     = true
pic_parameters.reflect_y_low  = true
pic_parameters.reflect_y_high = true

local x1, x2, y1, y2 = loading.domain(pic_grid)
local Lx  = x2 - x1
local ym  = 0.5*(y1 + y2)
local ya  = y1 + 16.5*di                        -- w . B < 0 layer
local yb  = y1 + 49.5*di                        -- w . B > 0 layer
local U   = 0.5*sp.VA
local lam = 3.0*di
local k   = 2.0*math.pi/Lx                      -- mode m = 1
local eps = 0.005                               -- seed: max |vy| / U
local vth = 0.3*sp.VA                           -- ion thermal speed (per component)

local Te = plasma.Te_of_beta(sp, 1.0)
local cs = plasma.isothermal_electrons(sp, Te)
local cf2 = sp.VA^2 + cs^2 + 2.0*vth^2

local function tanh(s) local e = math.exp(-2.0*math.abs(s)); local t = (1.0 - e)/(1.0 + e); return s < 0 and -t or t end
local function Vx(y) return U*(tanh((y - ya)/lam) - tanh((y - yb)/lam) - 1.0) end
local function dVx(y)
   local a, b = tanh((y - ya)/lam), tanh((y - yb)/lam)
   return U/lam*((1.0 - a*a) - (1.0 - b*b))
end

-- Linear theory in units di, VA (lengths and speeds scaled out)
local function mode(cf2_)
   return linear.shear_mode{
      U  = function(y) return Vx(y*di)/sp.VA end,
      dU = function(y) return dVx(y*di)*di/sp.VA end,
      k = k*di, cf2 = cf2_/sp.VA^2, y1 = y1/di, y2 = ym/di, n = 4000,
      c0 = linear.C(0.0, 0.17) }
end
local c_th, eig = mode(cf2)
local c_inc     = mode(1.0e4*sp.VA^2)
assert(c_th and c_inc, "shear_mode did not converge")
local g_th  = k*di*c_th.im                      -- in Wci (time unit di/VA = 1/Wci)
local g_inc = k*di*c_inc.im

-- Eigenfunction normalised to max |vy| = eps U on the lower half
local vmax = 0.0
for j = 0, 2000 do
   local y = y1/di + j*(ym - y1)/di/2000
   local _, _, vy = eig(y)
   vmax = math.max(vmax, linear.cabs(vy))
end
local norm = eps*U/vmax
-- velocity perturbation at (x, y): Re[(vx, vy)(y) exp(i k x)], mirrored
-- (y -> 2 ym - y, vy -> -vy) onto the upper layer
local function dv(x, y)
   local s = 1.0
   if y > ym then y = 2.0*ym - y; s = -1.0 end
   local _, vx, vy = eig(y/di)
   local ph = linear.C(math.cos(k*(x - x1)), math.sin(k*(x - x1)))
   return norm*(vx*ph).re, s*norm*(vy*ph).re
end

em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)
-- E = -V x B / c (Ey = Vx B0 / c), consistent with the drifts
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      local ey = Vx(j*h)*B0/plasma.c              -- Ey sits at y = j h
      for kk = 0, NZ - 1 do
         pic_grid:at(i, j, kk).E.y = ey
      end
   end
end

pic_particle_groups:create_group("flow", 1.0, 1.0, Diagnostics.save_grid_values)
-- Quiet start: every cell gets the same 64 thermal velocities, so the load
-- has no particle noise at the scale of the mode; the flow and the seed are
-- added on top.
local quiet = loading.quiet_maxwellian(h, 4, { vth, vth, vth }, nil, 4711)
local parts = loading.lattice{ group = "flow", dens = n0, d = h/4,
   v = function(x, y, z)
      local wx, wy, wz = quiet(x, y, z)
      local ux, uy = dv(x, y)
      return Vx(y) + ux + wx, uy + wy, wz
   end }

local tau   = 0.05/sp.Wci
local steps = plasma.steps(160.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/8)), x = false, y = false, z = math.floor(NZ/2) }
pic_parameters.push_method      = ParticlePushAlg.Boris
pic_parameters.grid_threshold   = GridThreshold.Min_Density
pic_parameters.dens_cutoff      = 0.05*n0
pic_parameters.field_substeps   = 2
pic_parameters.resistivity      = 0.0
pic_parameters.wall_resistivity = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref   = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "KELVIN_HELMHOLTZ_HALL"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"Lx/di", Lx/di}, {"Ly/di", (y2 - y1)/di}, {"U/VA", U/sp.VA}, {"lambda/di", lam/di},
   {"k*lambda", k*lam}, {"beta_e", 1.0}, {"c_s/VA", cs/sp.VA}, {"vth_i/VA", vth/sp.VA},
   {"c_f^2/VA^2", cf2/sp.VA^2}, {"U/(lambda*Wci)", U/lam/sp.Wci},
   {"gamma compressible/Wci", g_th}, {"gamma incompressible/Wci", g_inc},
   {"seed max vy/U", eps}, {"particles", parts},
})

callbacks.install()

-- Mode m = 1 amplitude of a layer by projection onto the linear eigenmode:
-- per grid row, the complex m = 1 amplitudes of vx (UP.x at (i, j + 1/2,
-- k + 1/2)) and vy (UP.y at (i + 1/2, j, k + 1/2)) are weighted with the
-- conjugate eigenfunction within 2 lambda of the layer,
--    A = sum_j (conj(ex_j) Mx_j + conj(ey_j) My_j) / sum_j (|ex_j|^2 + |ey_j|^2),
-- so A = 1 for the seed. The phase of vx turns across the critical layer
-- (where |vx| ~ (U/lambda)/gamma |vy| ~ 6 |vy|), which a plain sum over rows
-- would cancel. The particle noise averages out instead of adding a bias.
local function eigc(y)                          -- complex (vx, vy), mirrored above ym
   local s = 1.0
   if y > ym then y = 2.0*ym - y; s = -1.0 end
   local _, vx, vy = eig(y/di)
   return vx*norm, vy*(s*norm)
end
local weights = {}
for l, yl in ipairs({ ya, yb }) do
   local w = { rows = {}, sum = 0.0 }
   for j = 1, NY - 2 do
      local yx, yy = (j + 0.5)*h, j*h
      local ex = (math.abs(yx - yl) < 2.0*lam) and select(1, eigc(yx)) or linear.C(0.0, 0.0)
      local ey = (math.abs(yy - yl) < 2.0*lam) and select(2, eigc(yy)) or linear.C(0.0, 0.0)
      if linear.cabs(ex) > 0.0 or linear.cabs(ey) > 0.0 then
         table.insert(w.rows, { j = j, ex = ex, ey = ey })
         w.sum = w.sum + linear.cabs(ex)^2 + linear.cabs(ey)^2
      end
   end
   weights[l] = w
end
local function conj(z) return linear.C(z.re, -z.im) end
local function amplitude(l)
   local w = weights[l]
   local A = linear.C(0.0, 0.0)
   local nxz = (NX - 2)*(NZ - 2)
   for _, r in ipairs(w.rows) do
      local mx, my = linear.C(0.0, 0.0), linear.C(0.0, 0.0)
      for i = 1, NX - 2 do
         local px, py = k*(i*h - x1), k*((i + 0.5)*h - x1)
         local cx, sx, cy, sy = math.cos(px), math.sin(px), math.cos(py), math.sin(py)
         for kk = 1, NZ - 2 do
            local up = pic_grid:at(i, r.j, kk).UP
            mx = mx + linear.C(up.x*cx, -up.x*sx)
            my = my + linear.C(up.y*cy, -up.y*sy)
         end
      end
      mx = mx*(2.0/nxz); my = my*(2.0/nxz)
      A = A + conj(r.ex)*mx + conj(r.ey)*my
   end
   return linear.cabs(A)/w.sum
end

-- Largest |dVx/dy| of the x-z averaged flow within 2 lambda of a layer, in
-- units of the initial U/lambda. The mode itself flattens the mean profile
-- (Reynolds stress of the large vx at the critical layer): the linear phase
-- on the initial profile ends when this drops by 10 %.
local function shear(yl)
   local prof = {}
   for j = 1, NY - 2 do
      local s, m = 0.0, 0
      for i = 1, NX - 2 do
         for kk = 1, NZ - 2 do
            s = s + 0.5*(pic_grid:at(i, j, kk).UP.x + pic_grid:at(i + 1, j, kk).UP.x); m = m + 1
         end
      end
      prof[j] = s/m
   end
   local smax = 0.0
   for j = 1, NY - 3 do
      if math.abs((j + 0.5)*h - yl) < 2.0*lam then
         smax = math.max(smax, math.abs(prof[j + 1] - prof[j])/h)
      end
   end
   return smax/(U/lam)
end

local series = verify.series("kh_layers", { "t_Wci", "A_lower", "A_upper", "shear_lower", "shear_upper" })
local rec = { t = {}, { a = {}, s = {} }, { a = {}, s = {} } }
local every = math.max(1, math.floor(1.0/(tau*sp.Wci) + 0.5))   -- every 1/Wci

-- Rate of a layer over its linear window: from t*Wci = 10 (the seed
-- settles) until the amplitude reaches 10 times the seed (vy ~ 0.025 VA;
-- beyond ~0.03 VA the mode flattens the mean profile, see shear()).
local function rate(L)
   local tt, yy, i_end = {}, {}, #rec.t
   for i = 1, #rec.t do
      if L.a[i] >= 10.0 then i_end = i; break end
      if rec.t[i] >= 10.0 then table.insert(tt, rec.t[i]); table.insert(yy, math.log(L.a[i])) end
   end
   if #tt < 10 then return nil, tt, i_end end
   return verify.fit_slope(tt, yy), tt, i_end
end

callbacks.on_end(function()
   local st = pic_parameters.current_time_step
   if st % every ~= 0 and st < steps then return end
   local t = st*tau*sp.Wci
   table.insert(rec.t, t)
   for l, yl in ipairs({ ya, yb }) do
      table.insert(rec[l].a, amplitude(l)); table.insert(rec[l].s, shear(yl))
   end
   local n = #rec.t
   series.add(t, rec[1].a[n], rec[2].a[n], rec[1].s[n], rec[2].s[n])
end)

callbacks.on_end(verify.at_last_step(function()
   verify.info(string.format("theory: compressible gamma = %.5f Wci (c_f^2 = %.2f VA^2), incompressible %.5f Wci",
                             g_th, cf2/sp.VA^2, g_inc))
   local g = {}
   for l, name in ipairs({ "lower layer (w.B < 0)", "upper layer (w.B > 0)" }) do
      local gl, tt, ie = rate(rec[l])
      verify.check_true(name .. ": linear window found", gl ~= nil)
      if gl == nil then return end
      verify.info(string.format("%s: gamma = %.5f Wci (fit t*Wci %.0f .. %.0f; mean shear then %.2f of the initial)",
                                name, gl, tt[1], tt[#tt], rec[l].s[ie]))
      g[l] = gl
   end
   verify.info(string.format("asymmetry gamma(w.B<0)/gamma(w.B>0) = %.3f; mean rate / compressible theory = %.3f",
                             g[1]/g[2], 0.5*(g[1] + g[2])/g_th))
   verify.check_close("mean rate of the two layers vs compressible theory", 0.5*(g[1] + g[2]), g_th, 0.04)
   verify.check_close("w.B < 0 layer rate vs compressible theory", g[1], g_th, 0.10)
   verify.check_close("w.B > 0 layer rate vs compressible theory", g[2], g_th, 0.10)
   verify.check_true("Hall/FLR asymmetry: the w.B < 0 layer grows faster", g[1] > g[2])
   verify.check_previous("gamma(w.B<0)/gamma(w.B>0)", g[1]/g[2], 1.15, 0.05)
end))
