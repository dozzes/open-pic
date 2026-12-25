--[[
NAME
   plasma

FUNCTIONS
   constants()                        -> c, e, mp, me, kB (CGS, from the engine when available)
   species{dens=, B=, A=, Z=}         -> table of plasma parameters of one ion species
   set_scales(sp)                     sets pic_parameters.*_scale from a reference species
   steps(n)                           number of time steps, limited by OPIC_MAX_STEPS
   write_params(file_name, list)      writes {name, value} pairs to a text file
   log(...)                           prints on the root process only
   save_planes{every=, x=, y=, z=}    saves one grid plane per direction every `every` steps
   cell_resistivity(sp, h, alpha)     -> anomalous resistivity eta (s) with diffusion alpha*VA*h
   Te_of_beta(sp, beta_e)             -> electron temperature (K) with 8 pi n k Te / B^2 = beta_e
   sound_speed(sp, Te)                -> ion sound speed sqrt(Z k Te / m_i) (cm/s)
   isothermal_electrons(sp, Te)       sets pic_parameters.Te_isothermal = Te (K) and returns c_s

NOTES
   Plasma parameters and normalisation shared by the tasks. Every task
   normalises its output to the background (reference) species:
   L = c/Wpi, T = 1/Wci, U = V_A, N = n0, B = B0, E = V_A*B0/c.
]]

local P = {}

local function engine_constants()
   if PIC ~= nil and PIC.Constants ~= nil then
      return PIC.Constants
   end
   return require("cgs")
end

local K = engine_constants()

P.c  = K.c
P.e  = K.e
P.mp = K.mp
P.me = K.me
P.kB = 1.380649e-16  -- erg/K, same value as PIC::Constants::k_B()
P.eV = 11604.518     -- K per eV
P.pi = math.pi

function P.constants()
   return P.c, P.e, P.mp, P.me, P.kB
end

-- One ion species: density (cm^-3), magnetic field (G), mass number A, charge Z.
function P.species(s)
   local A = s.A or 1.0
   local Z = s.Z or 1.0
   local mi = A*P.mp
   local sp = { dens = s.dens, B = s.B, A = A, Z = Z, mi = mi }

   sp.Wpi = Z*P.e*2.0*math.sqrt(P.pi*s.dens/mi)        -- ion plasma frequency
   sp.di  = P.c/sp.Wpi                                  -- ion inertial length c/Wpi
   sp.Wci = Z*P.e*s.B/(mi*P.c)                          -- ion cyclotron frequency
   sp.VA  = s.B/math.sqrt(4.0*P.pi*s.dens*mi)           -- Alfven speed
   sp.rho = s.dens*mi                                   -- mass density
   return sp
end

-- Output normalisation by a reference species.
function P.set_scales(sp)
   pic_parameters.L_scale = sp.di
   pic_parameters.T_scale = 1.0/sp.Wci
   pic_parameters.U_scale = sp.VA
   pic_parameters.N_scale = sp.dens
   pic_parameters.B_scale = sp.B
   pic_parameters.E_scale = sp.VA*sp.B/P.c
end

-- Number of time steps: n, or less when the environment variable
-- OPIC_MAX_STEPS is set (smoke tests run every task for a few steps).
function P.steps(n)
   n = math.max(1, math.floor(n + 0.5))
   local limit = tonumber(os.getenv("OPIC_MAX_STEPS") or "")
   if limit ~= nil and limit > 0 and limit < n then
      P.log("OPIC_MAX_STEPS = ", limit, ": run shortened from ", n, " steps\n")
      return math.floor(limit)
   end
   return n
end

function P.log(...)
   if pic_parameters == nil or pic_parameters.process_idx == 0 then
      for _, v in ipairs({...}) do
         io.write(tostring(v))
      end
      io.flush()
   end
end

--[[
   Anomalous resistivity sized on the cell: the magnetic diffusion
   D = eta c^2/(4 pi) equals alpha*VA*h, i.e. the cell magnetic Reynolds
   number VA h / D is 1/alpha. With cold electrons nothing else damps the
   grid-scale whistlers that grow on a sharp density front (the edge of a
   magnetic cavity, a shock ramp), and a run without it ends with the field
   running away there. The explicit diffusion step needs tau < h/(6 alpha VA).
   Set pic_parameters.resistivity to the value returned (with
   Spitzer_Te_ref = 0 it is the same everywhere).
]]
function P.cell_resistivity(sp, h, alpha)
   return (alpha or 1.0)*4.0*P.pi*sp.VA*h/(P.c*P.c)
end

--[[
   Isothermal electrons: the engine adds -k Te grad(ln n)/e to E (a gradient,
   so it makes no magnetic field). Te is in K.
]]
function P.Te_of_beta(sp, beta_e)
   return beta_e*sp.B*sp.B/(8.0*P.pi*sp.dens*P.kB)
end

function P.sound_speed(sp, Te)
   return math.sqrt(sp.Z*P.kB*Te/sp.mi)
end

function P.isothermal_electrons(sp, Te)
   pic_parameters.Te_isothermal = Te
   return P.sound_speed(sp, Te)
end

-- One plane per direction (cell index; default the centre; false: none)
-- every `every` steps. The engine otherwise writes every level of a direction.
function P.save_planes(o)
   pic_parameters.save_time_steps = math.max(1, math.floor(o.every))
   local dirs = {
      { "x", pic_grid:size_x() }, { "y", pic_grid:size_y() }, { "z", pic_grid:size_z() },
   }
   for _, d in ipairs(dirs) do
      local name, n = d[1], d[2]
      local level = o[name]
      if level == nil then level = math.floor(n/2) end
      pic_parameters["save_grid_" .. name .. "_plains"] = (level ~= false)
      pic_parameters["save_grid_" .. name .. "_plain_index"] = (level ~= false) and level or -1
   end
   pic_parameters.save_whole_grid = false
   pic_parameters.save_all_particles = false
end

-- list = { {"name", value}, ... } keeps the order of the parameters.
function P.write_params(file_name, list)
   local f = io.open(file_name, "w")
   for _, kv in ipairs(list) do
      f:write(string.format("%-24s = %s\n", kv[1], tostring(kv[2])))
      P.log(string.format("%-24s = %s\n", kv[1], tostring(kv[2])))
   end
   f:close()
end

return P
