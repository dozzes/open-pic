--[[
   We can try the following parameters:
   plasma beta of 0.5 for ions and Ti=Te
   box size of 100 x 100 x 100 c/wpi with a cell size of 1.0 c/wpi.  You
   can start by using 10 particles/cell.
   a plasma flow in the x-direction of 8 VA/c.

   A dipole moment of 10 at the center of the simulation box with a radius
   of 10 c/Wpi.  Inside this radius we don't solve for the fields or
   particles, instead we just keep the initial value of the field.
   Particles that hit this boundary get absorbed.

   Please let me know if you need additional info.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

require("print_mpi")


function on_iteration_begin() -- called in the beginning of each iteration on time

end

function on_iteration_end() -- called in the end of each iteration on time

end

function on_particles_moved_half_time()

end

function on_particles_moved_full_time()

end

function on_set_boundary_NP()
   require("bound_cond")
   bound_cond.nonperturbed_NP(pic_grid)
end

function on_set_boundary_group_NP(grid)
   require("bound_cond")
   bound_cond.nonperturbed_grp_NP(grid)
end

function on_set_boundary_UP()
   require("bound_cond")
   bound_cond.nonperturbed_UP(pic_grid)
end

function on_set_boundary_group_UP(grid)
   require("bound_cond")
   bound_cond.nonperturbed_grp_UP(grid)
end

function on_set_boundary_UE()
   require("bound_cond")
   bound_cond.nonperturbed_UE(pic_grid)
end

function on_set_boundary_EF()
   require("bound_cond")
   bound_cond.nonperturbed_EF(pic_grid)
end

function on_set_boundary_MF()
   require("bound_cond")
   bound_cond.nonperturbed_MF(pic_grid)
end

-- Start script
io.write("\n*** start ***\n\n")

proc_idx = pic_parameters.process_idx

inj_shift = 0.0
inj_delta = 0.0

-- Physical constants
local cgs = require("cgs")
c  = cgs.c  -- light velocity for vacuum (cm/sec)
e  = cgs.e  -- electron charge
mp = cgs.mp -- proton mass

pi = math.pi
c_4pi_e = c/(4*pi*e)

-- Background parameters
backgr_mi = 1*mp    -- background ions mass (in proton mass units)
backgr_dens = 1.0e+14 -- background ions density (cm^-3)
bunch_dens = backgr_dens
backgr_Z = 1 -- background ions charge (in proton charge units)

-- Simulation parameters
backgr_parts_on_step = 4 -- simulation particle for background per spatial step
backgr_Wpi = backgr_Z*e*2*math.sqrt(pi * backgr_dens / backgr_mi) -- background ion plasma frequency
backgr_c_Wpi = c / backgr_Wpi -- background ion inertial length

B0 = 100
V_A0 = B0 / math.sqrt(4*pi*backgr_dens*backgr_mi) -- Alfven velocity in background

V_max = 2.0e+7

RL = backgr_mi*V_max*c/(backgr_Z*e*B0) -- Larmour radius
points_on_RL = 10

h  =  math.max(2.0*backgr_c_Wpi, RL / points_on_RL)
pic_grid.step = h

V_0 = math.max(V_max, V_A0)
backgr_Wci = backgr_Z*e*B0/(backgr_mi*c) -- background ion cyclotron frequency

CFL_tau = h/(math.sqrt(3)*V_0) -- timestep from linear CLF condition
Wci_tau = 0.1/backgr_Wci   -- timestep must be < Wci_max^(-1)
CFL_tau_loc = (h/backgr_c_Wpi)^2 / (pi*math.sqrt(3)*backgr_Wci)

tau = 0.2*math.min(0.2*CFL_tau, Wci_tau, CFL_tau_loc) -- best tau

pic_parameters.tau = tau -- set pic simulation time step

-- print physical parameters
local f = io.open("lua_params.txt", "w")
f:write("h = ", h, "\n")
f:write("RL = ", RL, "\n")
f:write("backgr_c_Wpi = ", backgr_c_Wpi, "\n")
f:write("backgr_Wpi = ", backgr_Wpi, "\n")
f:write("tau = ", tau, "\n")
f:write("CFL_tau = ", CFL_tau, "\n")
f:write("Wci_tau = ", Wci_tau, "\n")
f:write("CFL_tau_loc = ", CFL_tau_loc, "\n")
f:write("Ma = ", V_max/V_A0, "\n")
f:write("V_A0 = ", V_A0, "\n")
f:write("V_max = ", V_max, "\n")

-- calculate simulation grid size
x_nodes = 30
if x_nodes % 2 == 0 then
   x_nodes = x_nodes + 1
end

y_nodes = x_nodes
z_nodes = x_nodes
--x_nodes = 2*x_nodes

print_mpi.print_root(proc_idx,"x_nodes = ", x_nodes, "\n")
print_mpi.print_root(proc_idx,"y_nodes = ", y_nodes, "\n")
print_mpi.print_root(proc_idx,"z_nodes = ", z_nodes, "\n")

f:write("x_nodes = ", x_nodes, "\n")
f:write("y_nodes = ", y_nodes, "\n")
f:write("z_nodes = ", z_nodes, "\n")

bunch_y_node = math.floor(y_nodes/2)
bunch_z_node = math.floor(z_nodes/2)

f:write("bunch_y_node = ", bunch_y_node, "\n")
f:write("bunch_z_node = ", bunch_z_node, "\n")

-- set grid size
pic_grid:resize(x_nodes, y_nodes, z_nodes)

backgr_part_dist = h / backgr_parts_on_step -- distance between nearest background "macroparticle"
f:write("backgr_part_dist = ", backgr_part_dist, "\n")

length_x = pic_grid:length_x()
length_y = pic_grid:length_y()
length_z = pic_grid:length_z()

pic_parameters.time_steps = 2*length_x/V_max/tau
print_mpi.print_root(proc_idx,"\nsimulation time steps = ", pic_parameters.time_steps, "\n")

x1 = h
x2 = length_x - h

y1 = h
y2 = length_y - h

z1 = h
z2 = length_z - h

backgr_parts_num = 0

for x = x1, x2, backgr_part_dist do
for y = y1, y2, backgr_part_dist do
for z = z1, z2, backgr_part_dist do
   backgr_parts_num = backgr_parts_num + 1
end
end
end

print_mpi.print_root(proc_idx, "\nbackgr_parts_num = ", backgr_parts_num, "\n")

 -- check if memory available (change for you purpose)
mem_bytes_needed = (backgr_parts_num*96 + x_nodes*y_nodes*z_nodes*80)
print_mpi.print_root(proc_idx, "\n", (math.ceil(mem_bytes_needed/1024/1024)), " MB needed.\n")
if (mem_bytes_needed > 2e+9)then
   print_mpi.print_root(proc_idx, "\nMemory allocation fail is possible. Proceed anyway? [y/n] ")
   yn = io.read()
   if (yn ~= "y") and (yn ~= "Y") then return end
end

pic_particles.size = backgr_parts_num
pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)

cell_volume = h*h*h
ni = backgr_dens*cell_volume/backgr_parts_on_step^3

pk = 0
v = DblVector(0.0, 0.0, 0.0)
for x = x1, x2, backgr_part_dist do
for y = y1, y2, backgr_part_dist do
for z = z1, z2, backgr_part_dist do
   r = DblVector(x, y, z)
   pic_particles:set(pk, "backgr", r, v, ni)
   pk = pk + 1
end
end
end

-- initialize EM field
print_mpi.print_root(proc_idx,"\n*** initialize EM field ***\n")
require("em_field")

center_x = 0.5*length_x
center_y = 0.5*length_y
center_z = 0.5*length_z

f:write("length_x = ", length_x, "\n")
f:write("length_y = ", length_y, "\n")
f:write("length_z = ", length_z, "\n")
f:write("center_x = ", center_x, "\n")
f:write("center_y = ", center_y, "\n")
f:write("center_z = ", center_z, "\n")

-- p = 100000
-- local B_max = em_field.center_magnetic_dipole(pic_grid, p, 5.0*h, center_x, center_y, center_z)
-- local B_max = em_field.planet_magnetic_dipole(pic_grid, B0, 5.0*h, center_x, center_y, center_z)
-- local B_max = em_field.dipole_equator(pic_grid, B0, 100)
local B_max = em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0, 0.0, 0,0)
f:write("B_max = ", B_max, "\n")
print_mpi.print_root(proc_idx, "B_max = ", B_max, "\n")

pic_parameters.save_time_steps = 50
pic_parameters.save_all_particles = false
pic_parameters.save_whole_grid = false

pic_parameters.save_grid_x_plains = true
pic_parameters.save_grid_y_plains = true
pic_parameters.save_grid_z_plains = true

pic_particle_groups:create_group("inject", 1.0, 1.0, Diagnostics.save_grid_values)

pic_parameters.L_scale = backgr_c_Wpi
pic_parameters.T_scale = 1.0/backgr_Wci
pic_parameters.U_scale = V_A0

pic_parameters.N_scale = backgr_dens
pic_parameters.E_scale = (V_A0/c)*B0
pic_parameters.B_scale = B0

pic_parameters.cfl_severity = CFLSeverity.Stop
pic_parameters.push_method = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.dens_cutoff = 0.05*backgr_dens

local Ld = pic_parameters.L_scale
local fp = io.open("_post.txt", "w")

fp:write((h/Ld), " // h\n",
         y_nodes, " // y_nodes\n",
         z_nodes, " // z_nodes\n",
         (bunch_y_node*h/Ld), " // center_y\n",
         (0), " // center_z\n",
         " // h_out\n",
         " // y^x angle in Grads\n")

fp:flush()

print_mpi.print_root(0, "\n*** end ***\n\n")

io.flush()
f:flush()
