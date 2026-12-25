--[[
NAME
   monitor

FUNCTIONS
   install{sp=, every=, file=, margin=}   logs a time series of global grid values
   group_moments(name)                   -> moments of the active particles of a group
   time_step{sp=, h=, V=, B_max=, n_min=, safety=}
                                         -> tau from the particle CFL, the
                                            gyration and the whistler limits

NOTES
   The monitor scans the interior of pic_grid (solid cells left out) every `every` steps and writes

      step  t*Wci  max|B|/B0  max NP/n0  min NP/n0  max|UP|/VA  active

   to `file` (default monitor.txt) and to the log, normalised by the
   reference species sp. It is cheap (one pass over the grid in Lua) and
   shows at a glance whether a run stays sane: a field or a density growing
   without bound shows up long before the engine stops on the CFL check.

   install() returns the monitor; its `last` field keeps the newest row and
   its `peak` field the maxima over the run, for checks at the last step.
]]

local callbacks = require("callbacks")
local plasma    = require("plasma")

local P = {}

local function scan(grid, margin)
   local B2, nmax, nmin, U2 = 0.0, 0.0, math.huge, 0.0
   for i = margin, grid:size_x() - 1 - margin do
   for j = margin, grid:size_y() - 1 - margin do
   for k = margin, grid:size_z() - 1 - margin do
      local c = grid:at(i, j, k)
      if not c.solid then              -- a body (planet) is not plasma
         local B, U = c.B, c.UP
         local b2 = B.x*B.x + B.y*B.y + B.z*B.z
         local u2 = U.x*U.x + U.y*U.y + U.z*U.z
         local n = c.NP
         if b2 > B2 then B2 = b2 end
         if u2 > U2 then U2 = u2 end
         if n > nmax then nmax = n end
         if n < nmin then nmin = n end
      end
   end
   end
   end
   return math.sqrt(B2), nmax, nmin, math.sqrt(U2)
end

function P.install(o)
   local sp     = o.sp
   local every  = o.every or 10
   local margin = o.margin or 2
   local f = io.open(o.file or "monitor.txt", "w")
   f:write("# step  t*Wci  max|B|/B0  maxNP/n0  minNP/n0  max|UP|/VA  active\n")

   local m = { peak = { B = 0.0, n = 0.0, U = 0.0 } }

   local function sample()
      local step = pic_parameters.current_time_step
      local B, nmax, nmin, U = scan(pic_grid, margin)
      local row = {
         step = step, t = step*pic_parameters.tau*sp.Wci,
         B = B/sp.B, nmax = nmax/sp.dens, nmin = nmin/sp.dens, U = U/sp.VA,
         active = pic_particles:active_count(),
      }
      m.last = row
      m.peak.B = math.max(m.peak.B, row.B)
      m.peak.n = math.max(m.peak.n, row.nmax)
      m.peak.U = math.max(m.peak.U, row.U)
      local line = string.format("%6d %8.3f %10.4f %10.4f %10.4f %10.4f %9d\n",
                                 row.step, row.t, row.B, row.nmax, row.nmin, row.U, row.active)
      f:write(line); f:flush()
      plasma.log("monitor: ", line)
   end

   callbacks.on_end(function()
      local step = pic_parameters.current_time_step
      if step % every == 0 or step >= pic_parameters.time_steps then
         sample()
      end
   end)
   return m
end

--[[
   Moments of the active particles of group `name` (one pass in Lua; call it
   every few hundred steps, not every step):
      N          number of ions (sum of ni)
      x, y, z    centroid (cm)
      vx, vy, vz mean velocity (cm/s)
      sx, sy, sz rms spread of the positions about the centroid (cm)
      v2         mean square speed (cm^2/s^2)
   `select(p)` (optional) restricts the sum to the particles it accepts.
]]
function P.group_moments(name, select)
   local gid = pic_particle_groups:get_group(name).id
   local N, X, Y, Z, VX, VY, VZ, XX, YY, ZZ, V2 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
   for i = 0, pic_particles.size - 1 do
      local p = pic_particles:at(i)
      if p.group_id == gid and not p.inactive and (select == nil or select(p)) then
         local w, r, v = p.ni, p.r, p.v
         N = N + w
         X, Y, Z = X + w*r.x, Y + w*r.y, Z + w*r.z
         XX, YY, ZZ = XX + w*r.x*r.x, YY + w*r.y*r.y, ZZ + w*r.z*r.z
         VX, VY, VZ = VX + w*v.x, VY + w*v.y, VZ + w*v.z
         V2 = V2 + w*(v.x*v.x + v.y*v.y + v.z*v.z)
      end
   end
   local m = { N = N }
   if N <= 0.0 then return m end
   m.x, m.y, m.z = X/N, Y/N, Z/N
   m.vx, m.vy, m.vz = VX/N, VY/N, VZ/N
   m.sx = math.sqrt(math.max(0.0, XX/N - m.x*m.x))
   m.sy = math.sqrt(math.max(0.0, YY/N - m.y*m.y))
   m.sz = math.sqrt(math.max(0.0, ZZ/N - m.z*m.z))
   m.v2 = V2/N
   return m
end

--[[
   Time step of a run with flow speed V (cm/s), cell h (cm), largest field
   B_max (G, default sp.B) and lowest density n_min (cm^-3, default sp.dens;
   with GridThreshold.Local_CFL the engine raises the density of the cells
   where the whistler limit of this tau would be broken):

      particle CFL     (V + c_s) tau < h/2, c_s = sqrt(k Te / m_i) when Te
                       (K, isothermal electrons) is given
      gyration         Wci(B_max) tau < 0.1
      whistler         tau < (h/di_loc)^2 / (pi sqrt(3) Wci_loc),
                       di_loc^2 Wci_loc ~ B_max/n_min

   times `safety` (default 0.5).
]]
function P.time_step(o)
   local sp    = o.sp
   local h     = o.h
   local B_max = o.B_max or sp.B
   local n_min = o.n_min or sp.dens
   local safety = o.safety or 0.5

   local Wci_max = sp.Wci*B_max/sp.B
   local di2_min = sp.di*sp.di*sp.dens/n_min
   local c_s     = o.Te and plasma.sound_speed(sp, o.Te) or 0.0
   local t_cfl   = 0.5*h/(o.V + c_s)
   local t_gyro  = 0.1/Wci_max
   local t_wh    = h*h/(di2_min*math.pi*math.sqrt(3.0)*Wci_max)
   return safety*math.min(t_cfl, t_gyro, t_wh), { cfl = t_cfl, gyro = t_gyro, whistler = t_wh }
end

return P
