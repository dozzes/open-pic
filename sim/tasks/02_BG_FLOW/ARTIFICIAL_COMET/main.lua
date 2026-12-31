--[[
   ARTIFICIAL COMET: a photo-ionised barium cloud in a magnetised flow

   A model of the AMPTE barium releases. A neutral barium cloud expands
   from a point at the speed V_n and is ionised at the rate 1/tau_i: Ba+
   ions (A = 137, Z = 1) are born at rest in the frame of the neutrals,
   inside the neutral ball R_n(t) = R_0 + V_n t, with the rate
      dN/dt = N_Ba exp(-t/tau_i) / tau_i.
   The flow (n0, B0 = B0 z, U = 2 VA along x, E = (0, U B0/c, 0)) enters
   through x = x_min and leaves through x = x_max.

   The new ions are picked up by the flow: E accelerates them along +y, and
   their current j_y across B0 pushes on the flow (j x B / c along +x): the
   flow is decelerated (mass loading), the field piles up ahead of the cloud
   and drapes round it, and a diamagnetic cavity forms while the barium is
   dense (beta of the cloud > 1). The barium ions are heavy (gyroradius in
   the flow 137 U/Wci, far larger than the box), so the cloud as a whole is
   pushed by the j x B force of the deflected flow rather than gyrating:
   comet.txt logs the momentum it takes (centroid and mean velocity of the
   barium group), the side-ways (y) motion of the cloud included.

   The ions are born at random points in the neutral ball (a private
   generator, so the run is reproducible), N_new particles per step.
   Electrons are cold; resistivity as in CLOUD_IN_FLOW; Local_CFL holds the
   density floor in the cavity.

   Parameters: h = di, 61 x 42 x 42 nodes, release point at x = 0.3 L,
   R_0 = 1 h, V_n = 0.5 VA, tau_i = 3/Wci, N_Ba such that the barium
   density would be 2 n0 in a ball of radius 4 h; the run lasts 1.5 times
   the time the flow takes to cross the box.

   Output: x, y, z planes through the release point 10 times per run,
   monitor.txt (max|B|/B0, max/min NP, max|UP| vs t*Wci), comet.txt
   (t*Wci, ions born / N_Ba, centroid - release point in di, mean velocity
   in VA, rms size in di of the barium group).
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local NX, NY, NZ = 61, 42, 42
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local U   = 2.0*sp.VA
local E0y = U*B0/plasma.c
em_field.uniform_field(pic_grid, 0.0, E0y, 0.0, 0.0, 0.0, B0)

local x1, x2, y1, y2, z1, z2 = loading.domain(pic_grid)
local i_c = math.floor(0.3*NX)
local cx, cy, cz = (i_c + 0.5)*h, 0.5*(y1 + y2), 0.5*(z1 + z2)   -- y, z: node N/2, equally far from the side walls

local A_Ba  = 137.0
local R0    = 1.0*h
local V_n   = 0.5*sp.VA
local tau_i = 3.0/sp.Wci
local N_Ba  = 2.0*n0*4.0/3.0*math.pi*(4.0*h)^3

pic_particle_groups:create_group("wind",    1.0, 1.0,  Diagnostics.save_grid_values)
pic_particle_groups:create_group("barium",  1.0, A_Ba, Diagnostics.save_grid_values)

local d = h/2
local parts = loading.lattice{ group = "wind", dens = n0, d = d, v = DblVector(U, 0.0, 0.0) }
local inj = loading.inflow_x{ group = "wind", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d }

-- Pick-up ions reach 2 U in the box frame.
local tau   = monitor.time_step{ sp = sp, h = h, V = 2.0*U, B_max = 2.0*B0 }
local t_end = 1.5*(x2 - x1)/U
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/10, x = i_c, y = math.floor(NY/2), z = math.floor(NZ/2) }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

-- Ionisation: N_new particles per step at uniform random points of the
-- neutral ball, each carrying the ions born in the step / N_new.
local N_new = 200
local rnd_s = 4242
local function uniform()
   rnd_s = (rnd_s*16807) % 2147483647
   return rnd_s/2147483647
end
local born = 0.0
local function ionise()
   local t  = pic_parameters.current_time_step*tau
   local dN = N_Ba*(math.exp(-t/tau_i) - math.exp(-(t + tau)/tau_i))
   if dN < 1e-4*N_Ba/steps then return end
   local Rn = R0 + V_n*(t + 0.5*tau)
   local w  = dN/N_new
   local m  = 0
   while m < N_new do
      local x, y, z = 2.0*uniform() - 1.0, 2.0*uniform() - 1.0, 2.0*uniform() - 1.0
      local r2 = x*x + y*y + z*z
      if r2 <= 1.0 then
         local px, py, pz = cx + Rn*x, cy + Rn*y, cz + Rn*z
         if px > x1 and px < x2 and py > y1 and py < y2 and pz > z1 and pz < z2 then
            pic_particles:add("barium", DblVector(px, py, pz),
                              DblVector(V_n*x, V_n*y, V_n*z), w)
         end
         m = m + 1
      end
   end
   born = born + dN
end

plasma.write_params("lua_params.txt", {
   {"case", "ARTIFICIAL_COMET"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"U/VA (flow)", U/sp.VA}, {"A (barium)", A_Ba}, {"N_Ba/(n0 di^3)", N_Ba/(n0*sp.di^3)},
   {"tau_i*Wci", tau_i*sp.Wci}, {"V_n/VA", V_n/sp.VA}, {"R_0/di", R0/sp.di},
   {"release cell i", i_c}, {"Ba gyroradius in U (di)", A_Ba*U/sp.Wci/sp.di},
   {"wind particles", parts},
})

callbacks.install()
callbacks.on_end(function() inj:step() end)
callbacks.on_end(ionise)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

local fc = io.open("comet.txt", "w")
fc:write("# t*Wci  born/N_Ba  (x,y,z)-c [di]  (vx,vy,vz) [VA]  (sx,sy,sz) [di]\n")
callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % math.max(1, math.floor(steps/20)) ~= 0 and step ~= steps then return end
   local m = monitor.group_moments("barium")
   if m.N <= 0.0 then return end
   local di, VA = sp.di, sp.VA
   fc:write(string.format("%8.3f %7.4f  %8.3f %8.3f %8.3f  %8.4f %8.4f %8.4f  %7.3f %7.3f %7.3f\n",
            step*tau*sp.Wci, born/N_Ba, (m.x - cx)/di, (m.y - cy)/di, (m.z - cz)/di,
            m.vx/VA, m.vy/VA, m.vz/VA, m.sx/di, m.sy/di, m.sz/di))
   fc:flush()
   if step == steps then
      plasma.log(string.format("barium: born %.3f N_Ba, centroid moved (%.2f, %.2f, %.2f) di, " ..
                               "mean v (%.3f, %.3f, %.3f) VA; peak |B|/B0 = %.3f\n",
                               born/N_Ba, (m.x - cx)/di, (m.y - cy)/di, (m.z - cz)/di,
                               m.vx/VA, m.vy/VA, m.vz/VA, mon.peak.B))
   end
end)
