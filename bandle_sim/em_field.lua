--[[
NAME
   em_field

FUNCTIONS
   uniform_field(grid, Ex, Ey, Ez, Bx, By, Bz)
   outer_dipole(grid, Bz0, ratio_Bmax_to_Bmin, center_x, center_y, center_z)
   center_dipole(grid, p, rd, center_x, center_y, center_z)
   equator_dipole(grid, Bcloud, Bratio)
   planet_dipole(grid, B0, R, center_x, center_y, center_z)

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

   local dipole_z = grid:length_z()/(math.pow(ratio_Bmax_to_Bmin, 1.0/3.0) - 1.0);
   local p = 0.5*Bz_0*math.pow((dipole_z + center_z), 3.0);

   local h = grid.step
   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local x = i*h - center_x
      local y = j*h - center_y
      local z = k*h + dipole_z

      local r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + (z + 0.5*h)*(z + 0.5*h)
      local r5 = math.pow(r2, 2.5)
      local Bx = 3.0*x*(z + 0.5*h)*p/r5
      grid:at(i, j, k).B.x = Bx

      r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + (z + 0.5*h)*(z + 0.5*h)
      r5 = math.pow(r2, 2.5)
      local By =  3.0*y*(z + 0.5*h)*p/r5
      grid:at(i, j, k).B.y = By

      r2 = (x + 0.5*h)*(x + 0.5*h) + (y + 0.5*h)*(y + 0.5*h)  + z*z
      r5 = math.pow(r2, 2.5)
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
   print_mpi.print_root(0, "\nB_max = ", B_max, " x_max = ", x_max, " y_max = ", y_max,  " z_max = ", z_min, "\n")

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
      local r5 = math.pow(r2, 2.5)
      local Bx = 3*p*(x  + 0.5*h)*z/r5
      grid:at(i,j,k).B.x = Bx

      r2 = x*x + (y  + 0.5*h)*(y  + 0.5*h) + z*z
      r5 = math.pow(r2, 2.5)
      local By = 3*p*(y  + 0.5*h)*z/r5
      grid:at(i,j,k).B.y = By

      r2 = x*x + y*y  + (z  + 0.5*h)*(z  + 0.5*h)
      r5 = math.pow(r2, 2.5)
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
         grid:at(i,j,k).state = Cell.cs_absorptive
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
   local B_ratio_m3 =  math.pow(Bratio, 1.0/3.0)
   local p = -0.125*Bcloud*Lx*Lx*Lx*math.pow(((B_ratio_m3 + 1)/(B_ratio_m3 - 1)), 3.0)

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
      local r5 = math.pow(r2, 2.5)
      local Bx = 3.0 *(x + 0.5*h) * z * p/r5
      grid:at(kx, ky, kz).B.x = Bx

      r2 = x*x + (y + 0.5*h) * (y + 0.5*h) + z*z
      r5 = math.pow(r2, 2.5)
      local By =  3.0*(y + 0.5*h) * z * p/r5
      grid:at(kx, ky, kz).B.y = By

      r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
      r5 = math.pow(r2, 2.5)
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
   local BR = B0*math.pow(R, 3)
   local R2 = R*R
   for i = 0, grid:size_x() - 1 do
   for j = 0, grid:size_y() - 1 do
   for k = 0, grid:size_z() - 1 do
      local x = i*h - center_x
      local y = j*h - center_y
      local z = k*h - center_z

      local r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + z*z
      local r5 = math.pow(r2, 2.5)
      local Bx = 3*BR*(x + 0.5*h)*z/r5
      grid:at(i,j,k).B.x = Bx

      r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + z*z
      r5 = math.pow(r2, 2.5)
      local By = 3*BR*(y + 0.5*h)*z/r5
      grid:at(i,j,k).B.y = By

      r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
      r5 = math.pow(r2, 2.5)
      local Bz = BR*(3*(z + 0.5*h)*(z + 0.5*h) - r2)/r5
      grid:at(i,j,k).B.z = Bz

      local B = math.sqrt(Bx*Bx + By*By + Bz*Bz)
      B_max = math.max(B, B_max)

      local r2 = x*x + y*y + z*z
      if (r2 < R2) then
         grid:at(i,j,k).state = Cell.cs_absorptive
      end
   end
   end
   end
   return B_max
end