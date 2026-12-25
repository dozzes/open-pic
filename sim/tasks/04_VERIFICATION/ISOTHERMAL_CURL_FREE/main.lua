--[[
   VERIFICATION: isothermal electron pressure makes no magnetic field

   With isothermal electrons (pic_parameters.Te_isothermal) the pressure
   term of Ohm's law is E_p = -(k Te / e) grad(ln n). The engine takes the
   difference of ln n between the two cells of a face, i.e. the discrete
   gradient of a cell-centred potential, so the Yee curl of E_p vanishes to
   round-off whatever the density. (The general form grad(n Te)/(e n_face)
   does not have this property and drives a spurious "battery" B.)

   Setup: cold ions at rest in a uniform oblique B, density
   n = n0 (1 + 2 exp(-r^2 / 2 s^2)) loaded on a quiet lattice with variable
   weights, Te = 10 eV. At the first step UP = 0 and curl B = 0, so E is the
   pressure term alone. The ions are 1e12 times heavier than protons: with
   the time-centred push they move before Faraday's law takes B to the end
   of the step, and Ui x B of mobile ions would make a real (not spurious)
   B of 1e-4 B0.

   Checks after step 1 (interior cells, 4-cell margin: the zero-gradient
   boundary callbacks overwrite up to three layers per side):
     h max|curl E| / max|E| at round-off level, B - B0 at round-off level,
     max|E| vs the continuum maximum of (k Te / e)|grad ln n| (CIC-smoothed
     density, so within 15 %), E points away from the blob centre.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")

verify.start("ISOTHERMAL_CURL_FREE")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local N = 25
pic_grid.step = h
pic_grid:resize(N, N, N)

local bx, by, bz = 0.48, 0.60, 0.64
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0*bx, B0*by, B0*bz)

local Te = 10.0*plasma.eV
plasma.isothermal_electrons(sp, Te)

-- density blob
local c0 = 0.5*(N - 1)*h
local s  = 3.0*h
local function dens(x, y, z)
   local r2 = (x - c0)^2 + (y - c0)^2 + (z - c0)^2
   return n0*(1.0 + 2.0*math.exp(-r2/(2*s*s)))
end

pic_particle_groups:create_group("blob", 1.0, 1.0e12, Diagnostics.save_grid_values)
local d = h/2
local parts = 0
local m = math.floor(((N - 2)*h)/d + 1e-9)
for i = 0, m - 1 do
   local x = h + (i + 0.5)*d
   for j = 0, m - 1 do
      local y = h + (j + 0.5)*d
      for k = 0, m - 1 do
         local z = h + (k + 0.5)*d
         pic_particles:add("blob", DblVector(x, y, z), DblVector(0.0, 0.0, 0.0), dens(x, y, z)*d*d*d)
         parts = parts + 1
      end
   end
end

local tau = 0.02/sp.Wci
pic_parameters.tau = tau
pic_parameters.time_steps = 1
pic_parameters.save_time_steps = 1
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
plasma.set_scales(sp)

-- continuum max of |grad ln n| = max_r 2 g r / (s^2 (1 + 2 g))
local grad_max = 0.0
for q = 1, 4000 do
   local r = q*0.002*s
   local g = math.exp(-r*r/(2*s*s))
   grad_max = math.max(grad_max, 2*g*r/(s*s*(1 + 2*g)))
end
local E_expect = plasma.kB*Te/plasma.e*grad_max

plasma.write_params("lua_params.txt", {
   {"case", "ISOTHERMAL_CURL_FREE"}, {"h/di", h/sp.di}, {"grid", N},
   {"particles", parts}, {"Te_eV", Te/plasma.eV}, {"blob_sigma/h", s/h},
})

callbacks.install()
callbacks.on_end(verify.at_last_step(function()
   local g = pic_grid
   local i1, i2, j1, j2, k1, k2 = verify.interior(g, 4)

   local E_max = verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c) return c.E:abs() end)

   -- the curl used by calc_magnetic_field_half_time, times h
   local curl = verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c, i, j, k)
      local ey, ez, ex = g:at(i, j, k - 1).E.y, g:at(i, j - 1, k).E.z, g:at(i, j, k - 1).E.x
      local cx = (c.E.z - ez) - (c.E.y - ey)
      local cy = (c.E.x - ex) - (c.E.z - g:at(i - 1, j, k).E.z)
      local cz = (c.E.y - g:at(i - 1, j, k).E.y) - (c.E.x - g:at(i, j - 1, k).E.x)
      return math.max(math.abs(cx), math.abs(cy), math.abs(cz))
   end)

   verify.info(string.format("max|E| = %.4e statvolt/cm, continuum (k Te/e) max|grad ln n| = %.4e",
                             E_max, E_expect))
   verify.check("h max|curl E| / max|E|", curl/E_max, 1e-12)
   verify.check("max |B - B0| / B0", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return math.max(math.abs(c.B.x - B0*bx), math.abs(c.B.y - B0*by), math.abs(c.B.z - B0*bz))
   end)/B0, 1e-13)
   verify.check_close("max|E| vs continuum", E_max, E_expect, 0.15)

   -- E.x along the line through the blob centre: the face of index i sits
   -- at x = i h, the line at y = z = (ic + 1/2) h
   local ic0 = (N - 1)//2
   local prof = verify.series("profile", { "x_h", "Ex_over_Emax", "Ex_continuum_over_Emax" })
   for i = 3, N - 4 do                         -- the boundary callbacks zero E outside
      local x, y = i*h, (ic0 + 0.5)*h
      local r2 = (x - c0)^2 + 2*(y - c0)^2
      local gg = math.exp(-r2/(2*s*s))
      local ex = plasma.kB*Te/plasma.e*2*gg*(x - c0)/(s*s*(1 + 2*gg))
      prof.add((x - c0)/h, g:at(i, ic0, ic0).E.x/E_expect, ex/E_expect)
   end

   -- E.x on the face between cells ic-3 and ic-2 (left of the centre) must
   -- point to -x, on the mirror face to +x
   local ic = (N - 1)//2
   local El, Er = g:at(ic - 2, ic, ic).E.x, g:at(ic + 3, ic, ic).E.x
   verify.info(string.format("E.x left %.4e, right %.4e", El, Er))
   verify.check_true("E points outward (left face E.x < 0, right > 0)",
                     El < 0 and Er > 0)
end))
