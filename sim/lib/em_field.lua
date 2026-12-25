--[[
NAME
   em_field

FUNCTIONS
   uniform_field(grid, Ex, Ey, Ez, Bx, By, Bz)
   outer_dipole(grid, Bz0, ratio_Bmax_to_Bmin, center_x, center_y, center_z)
   center_dipole(grid, p, rd, center_x, center_y, center_z)
   equator_dipole(grid, Bcloud, Bratio)
   planet_dipole(grid, B0, R, center_x, center_y, center_z)
   planet_dipole_imf{grid=, B_eq=, R=, cx=, cy=, cz=, R_mag=, B_imf=, E=}
   from_potential{grid=, Ax=, Ay=, B_add=}  B = curl A (A = (Ax, Ay, 0)), div B = 0 to round-off
   coil_potential{a=, B_c=, cx=, cy=, cz=, r_wire=}  -> Ax, Ay of a circular loop current (axis z)

NOTES
   Package for EM field initialization
]]

local P = {}

if _REQUIREDNAME == nil then
    em_field = P
else
    _G[_REQUIREDNAME] = P
end

require("print_mpi")

function P.uniform_field(grid, Ex, Ey, Ez, Bx, By, Bz)
   for i = 0, (grid:size_x() - 1) do
   for j = 0, (grid:size_y() - 1) do
   for k = 0, (grid:size_z() - 1) do
      grid:at(i, j, k).E.x = Ex
      grid:at(i, j, k).E.y = Ey
      grid:at(i, j, k).E.z = Ez
      grid:at(i, j, k).B.x = Bx
      grid:at(i, j, k).B.y = By
      grid:at(i, j, k).B.z = Bz
   end
   end
   end

   local B = math.sqrt(Bx*Bx + By*By + Bz*Bz)
   return B
end -- uniform_field

function P.outer_magnetic_dipole(grid, Bz_0, ratio_Bmax_to_Bmin, center_x, center_y, center_z)
   local B_min = math.huge
   local B_max = -math.huge

   local x_min = 0.0
   local y_min = 0.0
   local z_min = 0.0

   local x_max = 0.0
   local y_max = 0.0
   local z_max = 0.0

   local dipole_z = grid:length_z()/(ratio_Bmax_to_Bmin^(1.0/3.0) - 1.0);
   local p = 0.5*Bz_0*(dipole_z + center_z)^3.0;

   local h = grid.step
   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local x = i*h - center_x
      local y = j*h - center_y
      local z = k*h + dipole_z

      local r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + (z + 0.5*h)*(z + 0.5*h)
      local r5 = r2^2.5
      local Bx = 3.0*x*(z + 0.5*h)*p/r5
      grid:at(i, j, k).B.x = Bx

      r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + (z + 0.5*h)*(z + 0.5*h)
      r5 = r2^2.5
      local By =  3.0*y*(z + 0.5*h)*p/r5
      grid:at(i, j, k).B.y = By

      r2 = (x + 0.5*h)*(x + 0.5*h) + (y + 0.5*h)*(y + 0.5*h)  + z*z
      r5 = r2^2.5
      local Bz = (3.0*z*z - r2)*p/r5
      grid:at(i, j, k).B.z = Bz

      local B = math.sqrt(Bx*Bx + By*By + Bz*Bz)

      if B > B_max then
         B_max = B
         x_max = x
         y_max = y
         z_max = z
      end

      if B < B_min then
         B_min = B
         x_min = x
         y_min = y
         z_min = z
      end
   end
   end
   end

   print_mpi.print_root(0, "\nB_min = ", B_min, " x_min = ", x_min, " y_min = ", y_min,  " z_min = ", z_min, "\n")
   print_mpi.print_root(0, "\nB_max = ", B_max, " x_max = ", x_max, " y_max = ", y_max,  " z_max = ", z_max, "\n")

   return B_max
end -- outer_magnetic_dipole

function P.center_dipole(grid, p, rd, center_x, center_y, center_z)
   local B_min = math.huge
   local B_max = -math.huge

   local x_min = 0.0
   local y_min = 0.0
   local z_min = 0.0

   local x_max = 0.0
   local y_max = 0.0
   local z_max = 0.0

   local h = grid.step

   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local x = i*h - center_x
      local y = j*h - center_y
      local z = k*h - center_z

      local r2 = (x  + 0.5*h)*(x  + 0.5*h) + y*y + z*z
      local r5 = r2^2.5
      local Bx = 3*p*(x  + 0.5*h)*z/r5
      grid:at(i,j,k).B.x = Bx

      r2 = x*x + (y  + 0.5*h)*(y  + 0.5*h) + z*z
      r5 = r2^2.5
      local By = 3*p*(y  + 0.5*h)*z/r5
      grid:at(i,j,k).B.y = By

      r2 = x*x + y*y  + (z  + 0.5*h)*(z  + 0.5*h)
      r5 = r2^2.5
      local Bz = (3*(z  + 0.5*h)*(z  + 0.5*h) - r2)*p/r5
      grid:at(i,j,k).B.z = Bz

      local B = math.sqrt(Bx*Bx + By*By + Bz*Bz)

      if B > B_max then
         B_max = B
         x_max = x
         y_max = y
         z_max = z
      end

      if B < B_min then
         B_min = B
         x_min = x
         y_min = y
         z_min = z
      end

      local R = math.sqrt(x*x + y*y + z*z)
      if (R < rd) then
         grid:at(i,j,k).state = CellState.cs_absorptive
      end
   end
   end
   end

   print_mpi.print_root(0, "\nB_min = ", B_min, "\nx_min = ", x_min, "\ny_min = ", y_min,  "\nz_min = ", z_min, "\n")
   print_mpi.print_root(0, "\nB_max = ", B_max, "\nx_max = ", x_max, "\ny_max = ", y_max,  "\nz_max = ", z_max, "\n")

   return B_max
end  -- center_magnetic_dipole_field

-- Bratio - Bmax/Bmin along x-axis
function P.dipole_equator(grid, Bcloud, Bratio)
   local B_min = math.huge
   local B_max = -math.huge

   local x_min = 0.0
   local y_min = 0.0
   local z_min = 0.0

   local x_max = 0.0
   local y_max = 0.0
   local z_max = 0.0

   local h = grid.step

   local cloud_x_node = math.floor(0.5 * grid:size_x())
   local cloud_y_node = math.floor(0.5 * grid:size_y())
   local cloud_z_node = math.floor(0.5 * grid:size_z())

   local cloud_x = h * cloud_x_node
   local cloud_y = h * cloud_y_node
   local cloud_z = h * cloud_z_node

   local Lx = grid:length_x()
   local B_ratio_m3 =  Bratio^(1.0/3.0)
   local p = -0.125*Bcloud*Lx*Lx*Lx*((B_ratio_m3 + 1)/(B_ratio_m3 - 1))^3.0

   local dipole_x = Lx + Lx /(B_ratio_m3 - 1.0)

   for kx = 0, (grid:size_x() - 1) do
   for ky = 0, (grid:size_y() - 1) do
   for kz = 0, (grid:size_z() - 1) do

      grid:at(kx, ky, kz).E.x = 0.0
      grid:at(kx, ky, kz).E.y = 0.0
      grid:at(kx, ky, kz).E.z = 0.0

      local x = kx*h - dipole_x
      local y = ky*h - cloud_y
      local z = kz*h - cloud_z

      local r2 = (x + 0.5*h) * (x + 0.5*h) + y*y + z*z
      local r5 = r2^2.5
      local Bx = 3.0 *(x + 0.5*h) * z * p/r5
      grid:at(kx, ky, kz).B.x = Bx

      r2 = x*x + (y + 0.5*h) * (y + 0.5*h) + z*z
      r5 = r2^2.5
      local By =  3.0*(y + 0.5*h) * z * p/r5
      grid:at(kx, ky, kz).B.y = By

      r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
      r5 = r2^2.5
      local Bz = (3.0 * (z + 0.5*h) * (z + 0.5*h) - r2)*p/r5
      grid:at(kx, ky, kz).B.z = Bz

      local B = math.sqrt(Bx*Bx + By*By + Bz*Bz)

      if B > B_max then
         B_max = B
         x_max = x
         y_max = y
         z_max = z
      end

      if B < B_min then
         B_min = B
         x_min = x
         y_min = y
         z_min = z
      end
   end
   end
   end

   print_mpi.print_root(0, "\nB_min = ", B_min, "\nx_min = ", x_min, "\ny_min = ", y_min,  "\nz_min = ", z_min, "\n")
   print_mpi.print_root(0, "\nB_max = ", B_max, "\nx_max = ", x_max, "\ny_max = ", y_max,  "\nz_max = ", z_max, "\n")

   return B_max
end  -- equator_magnetic_dipole

function P.planet_dipole(grid, B0, R, center_x, center_y, center_z)
   local B_max = -math.huge

   local x_min = 0.0
   local y_min = 0.0
   local z_min = 0.0

   local x_max = 0.0
   local y_max = 0.0
   local z_max = 0.0

   local h = grid.step
   local BR = B0*R^3
   local R2 = R*R
   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local x = i*h - center_x
      local y = j*h - center_y
      local z = k*h - center_z

      local r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + z*z
      local r5 = r2^2.5
      local Bx = 3*BR*(x + 0.5*h)*z/r5
      grid:at(i,j,k).B.x = Bx

      r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + z*z
      r5 = r2^2.5
      local By = 3*BR*(y + 0.5*h)*z/r5
      grid:at(i,j,k).B.y = By

      r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
      r5 = r2^2.5
      local Bz = BR*(3*(z + 0.5*h)*(z + 0.5*h) - r2)/r5
      grid:at(i,j,k).B.z = Bz

      local B = math.sqrt(Bx*Bx + By*By + Bz*Bz)
      B_max = math.max(B, B_max)

      local r2 = x*x + y*y + z*z
      if (r2 < R2) then
         grid:at(i,j,k).state = CellState.cs_absorptive
      end
   end
   end
   end
   return B_max
end
--[[
   planet_dipole_imf: a conducting planet with a dipole (axis z) in an
   ambient (interplanetary) field.

   o.grid          the grid (default pic_grid)
   o.B_eq          z-field of the dipole on the equator at r = R (G):
                   > 0 is parallel to +z there (the Earth's orientation, so a
                   +z ambient field is "northward"), < 0 antiparallel
   o.R             body radius (cm); cells whose centre is inside are made
                   absorptive (particles removed) and solid (E = 0, the field
                   inside the body is held)
   o.cx, o.cy, o.cz  centre of the body (cm)
   o.R_mag         radius of the magnetised core (default R - 1.5 h): outside
                   it the field is the vacuum dipole, inside it the uniform
                   field of a magnetised sphere, so the plasma never sees the
                   1/r^3 singularity and outside the core curl B = 0
   o.B_imf         DblVector, ambient field added everywhere (default 0)
   o.E             DblVector, initial E outside the body (default 0)

   B = curl A is computed from the vector potential on the faces (where E
   lives) with the same differences as the Faraday update, so the discrete
   div B of the initial field is zero to round-off:

      A = m (-y, x, 0) / max(r, R_mag)^3,   m = -B_eq R^3.

   Returns the largest |B| outside the body.
]]
function P.planet_dipole_imf(o)
   local grid = o.grid or pic_grid
   local h = grid.step
   local R = o.R
   local R_mag = o.R_mag or (R - 1.5*h)
   local m = -o.B_eq*R^3
   local cx, cy, cz = o.cx, o.cy, o.cz
   local Bi = o.B_imf or DblVector(0.0, 0.0, 0.0)
   local E0 = o.E or DblVector(0.0, 0.0, 0.0)
   local Rm3 = R_mag^3

   -- f(r) = m / max(r, R_mag)^3 at the point (x, y, z) relative to the centre
   local function f(x, y, z)
      local r = math.sqrt(x*x + y*y + z*z)
      if r < R_mag then return m/Rm3 end
      return m/(r*r*r)
   end
   -- Ax on the x-face (i, j+1/2, k+1/2), Ay on the y-face (i+1/2, j, k+1/2)
   local function Ax(i, j, k)
      local x, y, z = i*h - cx, (j + 0.5)*h - cy, (k + 0.5)*h - cz
      return -y*f(x, y, z)
   end
   local function Ay(i, j, k)
      local x, y, z = (i + 0.5)*h - cx, j*h - cy, (k + 0.5)*h - cz
      return x*f(x, y, z)
   end

   local B_max = 0.0
   local R2 = R*R
   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local cell = grid:at(i, j, k)
      -- Faraday's differences (calc_magnetic_field_half_time), Az = 0
      local Bx = -(Ay(i, j, k) - Ay(i, j, k - 1))/h
      local By =  (Ax(i, j, k) - Ax(i, j, k - 1))/h
      local Bz =  (Ay(i, j, k) - Ay(i - 1, j, k))/h - (Ax(i, j, k) - Ax(i, j - 1, k))/h
      Bx, By, Bz = Bx + Bi.x, By + Bi.y, Bz + Bi.z
      cell.B.x, cell.B.y, cell.B.z = Bx, By, Bz

      local x, y, z = (i + 0.5)*h - cx, (j + 0.5)*h - cy, (k + 0.5)*h - cz
      if x*x + y*y + z*z < R2 then
         cell.state = CellState.cs_absorptive
         cell.solid = true
         cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
      else
         cell.E.x, cell.E.y, cell.E.z = E0.x, E0.y, E0.z
         B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
      end
   end
   end
   end
   return B_max
end

--[[
   B = curl A of a vector potential A = (Ax, Ay, 0) given as functions of
   (x, y, z) in cm. Ax is taken on the x-faces (i, j+1/2, k+1/2), Ay on the
   y-faces (i+1/2, j, k+1/2), and B is formed with the differences of the
   Faraday update (as in planet_dipole_imf), so its discrete divergence is
   zero to round-off. o.B_add (DblVector) is added everywhere; E is not
   touched. Returns the largest |B| over the grid.
]]
function P.from_potential(o)
   local grid = o.grid or pic_grid
   local h = grid.step
   local Bi = o.B_add or DblVector(0.0, 0.0, 0.0)
   local fAx = o.Ax or function() return 0.0 end
   local fAy = o.Ay or function() return 0.0 end
   local function Ax(i, j, k) return fAx(i*h, (j + 0.5)*h, (k + 0.5)*h) end
   local function Ay(i, j, k) return fAy((i + 0.5)*h, j*h, (k + 0.5)*h) end

   local B_max = 0.0
   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local Bx = -(Ay(i, j, k) - Ay(i, j, k - 1))/h
      local By =  (Ax(i, j, k) - Ax(i, j, k - 1))/h
      local Bz =  (Ay(i, j, k) - Ay(i - 1, j, k))/h - (Ax(i, j, k) - Ax(i, j - 1, k))/h
      Bx, By, Bz = Bx + Bi.x, By + Bi.y, Bz + Bi.z
      local B = grid:at(i, j, k).B
      B.x, B.y, B.z = Bx, By, Bz
      B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
   end
   end
   end
   return B_max
end

-- Complete elliptic integrals K(k), E(k) by the arithmetic-geometric mean.
local function ellipke(k2)
   local a, b = 1.0, math.sqrt(1.0 - k2)
   local c2sum, pow = 0.5*k2, 0.5      -- sum of 2^(n-1) c_n^2, c_0^2 = k2
   for _ = 1, 40 do
      local an = 0.5*(a + b)
      local cn = 0.5*(a - b)
      b = math.sqrt(a*b)
      a = an
      pow = 2.0*pow
      c2sum = c2sum + pow*cn*cn
      if math.abs(cn) < 1e-16 then break end
   end
   local K = 0.5*math.pi/a
   return K, K*(1.0 - c2sum)
end

--[[
   Vector potential of a circular loop current (radius a, axis z, centre
   cx, cy, cz; Jackson 5.37):

      A_phi = 4 I a / (c s) ((2 - k^2) K(k) - 2 E(k)) / k^2,
      s^2 = (a + rho)^2 + z^2,  k^2 = 4 a rho / s^2,

   with I = B_c c a / (2 pi) from the field B_c at the centre (B_c > 0 is
   +z there). Within r_wire of the wire, A_phi is taken on the circle of
   radius r_wire round it, so the field stays finite (|B| ~ 2 I/(c r_wire)).
   Returns Ax(x, y, z), Ay(x, y, z) for from_potential; potentials of several
   coils add.
]]
function P.coil_potential(o)
   local a, cx, cy, cz = o.a, o.cx, o.cy, o.cz
   local rw = o.r_wire or 0.0
   local I_c = o.B_c*a/(2.0*math.pi)          -- I/c
   local function A_phi(rho, z)
      local dr, dz = rho - a, z
      local dw = math.sqrt(dr*dr + dz*dz)
      if dw < rw then
         if dw > 0.0 then
            rho, z = a + dr*rw/dw, dz*rw/dw
         else
            rho, z = a - rw, 0.0
         end
      end
      local s2 = (a + rho)^2 + z*z
      local s  = math.sqrt(s2)
      local k2 = 4.0*a*rho/s2
      local g
      if k2 < 1e-5 then
         g = math.pi*k2/16.0
      else
         local K, E = ellipke(k2)
         g = ((2.0 - k2)*K - 2.0*E)/k2
      end
      return 4.0*I_c*a/s*g
   end
   -- A = A_phi (-y, x, 0)/rho, with A_phi/rho -> pi I a^2/(c s^3) on the axis
   local function f(x, y, z)
      local rho = math.sqrt(x*x + y*y)
      if rho < 1e-12*a then
         local s = math.sqrt(a*a + z*z)
         return math.pi*I_c*a*a/(s*s*s)
      end
      return A_phi(rho, z)/rho
   end
   local Ax = function(x, y, z)
      local X, Y, Z = x - cx, y - cy, z - cz
      return -Y*f(X, Y, Z)
   end
   local Ay = function(x, y, z)
      local X, Y, Z = x - cx, y - cy, z - cz
      return X*f(X, Y, Z)
   end
   return Ax, Ay
end

-- true if (x, y, z) lies in a cell made solid by planet_dipole_imf
function P.in_body(grid, x, y, z)
   local h = grid.step
   local i, j, k = math.floor(x/h), math.floor(y/h), math.floor(z/h)
   return grid:at(i, j, k).solid
end

return P
