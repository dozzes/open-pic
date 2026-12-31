--[[
   JET ACROSS B: a dense plasma jet injected across a magnetic field

   A cylindrical jet (density n_j, radius a, speed V along x) enters through
   the plane x = x_min into a tenuous background plasma (n0, at rest) with
   the field B0 along z. The jet is dense and fast: its kinetic pressure
   n_j m V^2 is far above B0^2/8pi, so it pushes the field aside at its
   front; behind the front it crosses the field by polarisation drift - the
   electric field E_y = V B / c that its own space charge would build is
   held, in the quasi-neutral hybrid model, by the electron E x B drift with
   the jet.

   The field lines through the jet also thread the background above and
   below it (along z). Moving them sets that plasma in motion: the jet
   launches Alfven waves along +-z (Alfven wings, as a conducting body in a
   flow - the Io-Jupiter or satellite-drag problem), and they carry its
   momentum away. A column of radius a loses momentum at the rate
   2 (n0 m VA V) (2 a) per unit length, so it slows down on the time
      t_d = pi n_j a / (4 n0 VA)
   and stops within L_d = V t_d (written to lua_params.txt) - this, and not
   the gyroradius, decides how far a dense, narrow jet gets across B. The
   stopped jet ions spread in y (the current j_y that slows the jet turns
   them) while the jet stays narrow in z. jet.txt follows its
   cross-section and speed along the path.

   Electrons are cold; resistivity as in CLOUD_IN_FLOW; Local_CFL holds the
   density floor. The background is loaded at rest; the jet only through the
   inflow plane (inflow_x with a disc cross-section).

   Parameters: h = di (background), 61 x 32 x 32 nodes, n_j = 4 n0,
   a = 3 h, V = 2 VA; the run lasts 1.6 times the time the jet front
   would need to cross the box at V.

   Output: x, y, z planes through the axis 10 times per run, monitor.txt,
   jet.txt: blocks at 5 times, one row per x bin of 2 h with
      x/di   N_jet/N_injected_per_di   rms y, rms z about the axis [di]   <vx>/V
      <y> - axis [di]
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
local NX, NY, NZ = 61, 32, 32
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

local x1, x2, y1, y2, z1, z2 = loading.domain(pic_grid)
local cy, cz = 0.5*(y1 + y2), 0.5*(z1 + z2)   -- node N/2, equally far from the side walls

local n_j = 4.0*n0
local a   = 3.0*h
local V   = 2.0*sp.VA

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("jet",    1.0, 1.0, Diagnostics.save_grid_values)

local parts = loading.lattice{ group = "backgr", dens = n0, d = h/2 }
local d_j = h/3
local inj = loading.inflow_x{
   group = "jet", dens = n_j, d = d_j, vx = V, x_front = x1 + 0.5*d_j,
   keep = function(y, z) return (y - cy)^2 + (z - cz)^2 <= a*a end,
}

local tau   = monitor.time_step{ sp = sp, h = h, V = 1.5*V, B_max = 2.0*B0 }
local t_end = 1.6*(x2 - x1)/V
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/10, x = math.floor(NX/2), y = math.floor(NY/2), z = math.floor(NZ/2) }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.5)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

-- ions entering per unit length of the path: n_j * (area on the lattice)
local area = 0.0
do
   local n = math.floor((y2 - y1)/d_j + 1e-9)
   for j = 0, n - 1 do
      for k = 0, n - 1 do
         local y, z = y1 + (j + 0.5)*d_j, z1 + (k + 0.5)*d_j
         if (y - cy)^2 + (z - cz)^2 <= a*a then area = area + d_j*d_j end
      end
   end
end
local N_per_di = n_j*area*sp.di

plasma.write_params("lua_params.txt", {
   {"case", "JET_ACROSS_B"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"n_j/n0", n_j/n0}, {"a/di", a/sp.di}, {"V/VA", V/sp.VA},
   {"kinetic beta of the jet", 2.0*n_j/n0*(V/sp.VA)^2},
   {"jet gyroradius V/Wci (di)", V/sp.Wci/sp.di},
   {"Alfven-wing drag time t_d*Wci", math.pi*n_j*a/(4.0*n0*sp.VA)*sp.Wci},
   {"stopping length L_d = V t_d (di)", V*math.pi*n_j*a/(4.0*n0*sp.VA)/sp.di},
   {"background particles", parts},
})

callbacks.install()
callbacks.on_end(function() inj:step() end)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

-- Cross-section of the jet along x, from its particles.
local bin = 2.0*h
local nb  = math.ceil((x2 - x1)/bin)
local fj  = io.open("jet.txt", "w")
fj:write("# x/di  N/(N_injected per di)  rms_y rms_z about the axis [di]  <vx>/V  <y>-axis [di]\n")
local gid = pic_particle_groups:get_group("jet").id
local function profile(step)
   local N, YY, ZZ, VX, YM = {}, {}, {}, {}, {}
   for b = 1, nb do N[b], YY[b], ZZ[b], VX[b], YM[b] = 0.0, 0.0, 0.0, 0.0, 0.0 end
   for i = 0, pic_particles.size - 1 do
      local p = pic_particles:at(i)
      if p.group_id == gid and not p.inactive then
         local r = p.r
         local b = math.floor((r.x - x1)/bin) + 1
         if b >= 1 and b <= nb then
            local w, dy, dz = p.ni, r.y - cy, r.z - cz
            N[b] = N[b] + w
            YY[b], ZZ[b] = YY[b] + w*dy*dy, ZZ[b] + w*dz*dz
            VX[b] = VX[b] + w*p.v.x
            YM[b] = YM[b] + w*dy
         end
      end
   end
   fj:write(string.format("# t*Wci = %.3f\n", step*tau*sp.Wci))
   local last = nil
   for b = 1, nb do
      if N[b] > 0.0 then
         local x = x1 + (b - 0.5)*bin
         local row = { x = x/sp.di, n = N[b]/(N_per_di*bin/sp.di),
                       sy = math.sqrt(YY[b]/N[b])/sp.di, sz = math.sqrt(ZZ[b]/N[b])/sp.di,
                       vx = VX[b]/N[b]/V, ym = YM[b]/N[b]/sp.di }
         fj:write(string.format("%7.2f %8.4f %7.3f %7.3f %8.4f %7.3f\n", row.x, row.n, row.sy, row.sz, row.vx, row.ym))
         if row.n > 0.1 then last = row end
      end
   end
   fj:write("\n")
   fj:flush()
   return last
end

callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % math.max(1, math.floor(steps/5)) ~= 0 and step ~= steps then return end
   local front = profile(step)
   if step == steps and front ~= nil then
      plasma.log(string.format("jet: front bin at x = %.1f di (ballistic %.1f di), there rms y/z = %.2f/%.2f di " ..
                               "(at the inlet %.2f), <vx>/V = %.3f; peak |B|/B0 = %.3f\n",
                               front.x, (x1 + V*steps*tau)/sp.di, front.sy, front.sz, a/2/sp.di,
                               front.vx, mon.peak.B))
   end
end)
