--[[
   VERIFICATION: magnetic field loop, div B = 0

   A uniform plasma in a guide field B0 along z with a Gaussian magnetic loop
   in the x-y plane, B_loop = curl(Az z). Az is placed at the Ez points
   (i+1/2, j+1/2), so the loop field
      Bx(i+1/2, j) =  (Az(i, j) - Az(i, j-1)) / h
      By(i, j+1/2) = -(Az(i, j) - Az(i-1, j)) / h
   has an exactly zero discrete divergence. The loop is not in equilibrium:
   its J x B force sets the plasma in motion and the field evolves. The Yee
   update B -= c*tau*curl E keeps div B = 0 for any E, so div B must stay at
   rounding level in every cell that the boundary conditions do not touch.

   Checks:
     max |div B| * h / B0 over interior cells 3..n-4, every 10 steps
     max |B - B(t=0)| / B0 is not small (the field really evolved)
     no NaN, no lost particles
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("FIELD_LOOP_DIVB")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h  = 1.0*sp.di
local NX, NY, NZ = 31, 31, 7
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

-- loop parameters
local dB    = 0.5*B0               -- loop field amplitude scale
local sigma = 3.0*h                -- loop radius scale
local cx, cy = 0.5*(NX - 1)*h, 0.5*(NY - 1)*h

local function Az(i, j)            -- at (i+1/2, j+1/2)
   local x, y = (i + 0.5)*h - cx, (j + 0.5)*h - cy
   return dB*sigma*math.exp(-(x*x + y*y)/(2*sigma*sigma))
end

local Te = 10.0*plasma.eV
local B_init = {}
for i = 0, NX - 1 do
for j = 0, NY - 1 do
for k = 0, NZ - 1 do
   local cell = pic_grid:at(i, j, k)
   cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   cell.B.x =  (Az(i, j) - Az(i, j - 1))/h
   cell.B.y = -(Az(i, j) - Az(i - 1, j))/h
   cell.B.z =  B0
   cell.Te  = Te
   B_init[(i*NY + j)*NZ + k] = { cell.B.x, cell.B.y, cell.B.z }
end
end
end

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "backgr", dens = n0, d = h/2 }

local tau = 0.02/sp.Wci
local steps = plasma.steps(200)
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = true
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "FIELD_LOOP_DIVB"}, {"h/di", h/sp.di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"particles", parts},
   {"dB/B0", dB/B0}, {"sigma/di", sigma/sp.di},
})

local function max_div()
   local m = 0.0
   for i = 3, NX - 4 do
   for j = 3, NY - 4 do
   for k = 3, NZ - 4 do
      local d = math.abs(verify.div_B(pic_grid, i, j, k))
      if d ~= d then return d end
      if d > m then m = d end
   end
   end
   end
   return m/B0
end

local function max_dB()
   local i1, i2, j1, j2, k1, k2 = verify.interior(pic_grid, 3)
   return verify.max_abs(pic_grid, i1, i2, j1, j2, k1, k2, function(c, i, j, k)
      local b = B_init[(i*NY + j)*NZ + k]
      return math.max(math.abs(c.B.x - b[1]), math.abs(c.B.y - b[2]), math.abs(c.B.z - b[3]))
   end)/B0
end

local div0 = max_div()
local div_max = div0
local curve = verify.series("divb", { "t_Wci", "divB_h_B0", "dB_B0" })
curve.add(0.0, div0, 0.0)

callbacks.install()
callbacks.on_end(function()
   if pic_parameters.current_time_step % 10 == 0 then
      local d = max_div()
      if d ~= d or d > div_max then div_max = d end
      curve.add(pic_parameters.current_time_step*tau*sp.Wci, d, max_dB())
   end
end)
callbacks.on_end(verify.at_last_step(function()
   verify.check("initial max |div B| h / B0", div0, 1e-14)
   verify.check("max |div B| h / B0 over the run", div_max, 1e-12)

   local i1, i2, j1, j2, k1, k2 = verify.interior(pic_grid, 3)
   local m = max_dB()
   verify.info(string.format("max |B - B(t=0)| / B0 = %.3e after %d steps", m, steps))
   if steps >= 200 then
      verify.check("field evolved: 1 / (max |B - B(t=0)| / B0)", 1.0/m, 1.0e3)
   end

   local up = verify.max_abs(pic_grid, i1, i2, j1, j2, k1, k2, function(c) return c.UP:abs() end)
   verify.info(string.format("max |UP| / V_A = %.3e", up/sp.VA))
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
