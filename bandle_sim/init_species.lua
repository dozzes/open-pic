--[[
NAME
  print_mpi

FUNCTIONS
  print_root
  fprint_root

NOTES
    Package for print to standard output (stdout) and file
]]

local P = {}

if _REQUIREDNAME == nil then
   species = P
else
   _G[_REQUIREDNAME] = P
end

function get_bunch_parts_count(h, b_r, b_x1, b_x2, b_dist)
   local parts_num = 0

   for x = b_x2, b_x1, -b_dist do
   for y =-b_r, b_r, b_dist do
   for z =-b_r, b_r, b_dist do
      local r = math.sqrt(y*y + z*z)
      if (r <= b_r) then
         parts_num = parts_num + 1
      end
   end
   end
   end

   return parts_num
end

inj_shift = 0
inj_delta = 0

function P.inject_bunch(grid, particles, parameters, V)
   inj_shift = inj_shift + tau*V

   local bunch_parts_on_step = 4;
   local h = grid.step
   local b_dist = h/bunch_parts_on_step

   if (inj_shift < b_dist) then
      return
   end

   local cell_volume =h*h*h
   local bunch_ni = bunch_dens*cell_volume/math.pow(bunch_parts_on_step, 3)
   local b_r = (math.floor(0.5*pic_grid:size_x()) - 4)*h

   local t = parameters.current_time_step

   local b_y = bunch_y_node*h
   local b_z = bunch_z_node*h

   local b_x1 = h
   local b_x2 = b_x1 + inj_shift - b_dist

   local b_parts_count = get_bunch_parts_count(h, b_r, b_x1, b_x2, b_dist)

   print_mpi.print_root(proc_idx, "\n\tb_x1 = ", b_x1, "\n")
   print_mpi.print_root(proc_idx, "\tb_x2 = ", b_x2, "\n")
   print_mpi.print_root(proc_idx, "\tb_r = ", b_r, "\n")
   print_mpi.print_root(proc_idx, "\tb_dist = ", b_dist, "\n")
   print_mpi.print_root(proc_idx, "\tb_parts_count = ", b_parts_count, "\n")
   print_mpi.print_root(proc_idx, "\tinj_shift = ", inj_shift, "\n")
   print_mpi.print_root(proc_idx, "\tinject particles\n")

   local inj_v = DblVector(V_x, 0.0, 0.0)

   for x = b_x2, b_x1, -b_dist do
      inj_shift = inj_shift - b_dist
      for y = -b_r, b_r, b_dist do
      for z = -b_r, b_r, b_dist do
         local r = math.sqrt(y*y + z*z)
         if (r <= b_r) then
            r = DblVector(x, (b_y + y), (b_z + z))
            particles:add("inject", r, inj_v, bunch_ni)
         end
      end
      end
   end

   print_mpi.print_root(proc_idx, "\ttau*V_max = ", tau*V_max, "\n")

   if (t == 0) then
      print_mpi.print_root(proc_idx, "\tV_max = ", V_max, "\n")
      print_mpi.print_root(proc_idx, "\tV_x = ", V_x, "\n")
      print_mpi.print_root(proc_idx, "\tpic_particles = ", pic_particles.size, "\n")
   end

   print_mpi.print_root(proc_idx, "\n")
end