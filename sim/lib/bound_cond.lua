--[[
NAME
   bound_cond

FUNCTIONS
   nonperturbed_NP(grid)
   nonperturbed_UP(grid)
   nonperturbed_UE(grid)
   nonperturbed_MF(grid)
   nonperturbed_EF(grid)
   nonperturbed_grp_NP(grid)
   nonperturbed_grp_UP(grid)

NOTES
   Package for boundary conditions
]]

local P = {}

if _REQUIREDNAME == nil then
   bound_cond = P
else
   _G[_REQUIREDNAME] = P
end

function P.nonperturbed_NP(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local NP = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      NP = grid:at(i, j, (to_z - 3)).NP
      grid:at(i, j, (to_z - 2)).NP, grid:at(i, j, (to_z - 1)).NP, grid:at(i,j,to_z).NP = NP, NP, NP

      NP = grid:at(i, j, 2).NP;
      grid:at(i, j, 1).NP, grid:at(i, j, 0).NP = NP, NP
   end
   end

   -- Y
   for i = 0, to_x do
   for k = 0, to_z do
      NP = grid:at(i, (to_y - 3), k).NP
      grid:at(i, (to_y - 2), k).NP, grid:at(i, (to_y - 1), k).NP, grid:at(i, to_y, k).NP = NP, NP, NP

      NP = grid:at(i, 2, k).NP;
      grid:at(i, 1, k).NP, grid:at(i, 0, k).NP = NP, NP
   end
   end

   --X
   for j = 0, to_y do
   for k = 0, to_z do
      NP = grid:at((to_x - 3), j, k).NP
      grid:at((to_x - 2), j, k).NP, grid:at((to_x - 1), j, k).NP, grid:at(to_x, j, k).NP = NP, NP, NP

      NP = grid:at(2, j, k).NP
      grid:at(1, j, k).NP, grid:at(0, j, k).NP = NP, NP
   end
   end
end

function P.nonperturbed_UP(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local UPx = 0.0
   local UPy = 0.0
   local UPz = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      UPx = grid:at(i, j, (to_z - 3)).UP.x
      grid:at(i, j, (to_z - 2)).UP.x, grid:at(i, j, (to_z - 1)).UP.x, grid:at(i, j, to_z).UP.x = UPx, UPx, UPx

      UPy = grid:at(i, j, (to_z - 3)).UP.y
      grid:at(i, j, (to_z - 2)).UP.y, grid:at(i, j, (to_z - 1)).UP.y, grid:at(i, j, to_z).UP.y = UPy, UPy, UPy

      UPz = grid:at(i, j, (to_z - 3)).UP.z
      grid:at(i, j, (to_z - 2)).UP.z, grid:at(i, j, (to_z - 1)).UP.z, grid:at(i, j, to_z).UP.z = UPz, UPz, UPz

      UPx = grid:at(i, j, 2).UP.x
      grid:at(i, j, 1).UP.x, grid:at(i, j, 0).UP.x = UPx, UPx

      UPy = grid:at(i, j, 2).UP.y
      grid:at(i, j, 1).UP.y, grid:at(i, j, 0).UP.y = UPy, UPy

      UPz = grid:at(i, j, 2).UP.z
      grid:at(i, j, 1).UP.z, grid:at(i, j, 0).UP.z = UPz, UPz
   end
   end

   -- Y
   for i = 0, to_x do
   for k = 0, to_z do
      UPx = grid:at(i, (to_y - 3), k).UP.x
      grid:at(i, (to_y - 2), k).UP.x, grid:at(i, (to_y - 1), k).UP.x, grid:at(i, to_y, k).UP.x = UPx, UPx, UPx

      UPy = grid:at(i, (to_y - 3), k).UP.y
      grid:at(i, (to_y - 2), k).UP.y, grid:at(i, (to_y - 1), k).UP.y, grid:at(i, to_y, k).UP.y = UPy, UPy, UPy

      UPz = grid:at(i, (to_y - 3), k).UP.z
      grid:at(i, (to_y - 2), k).UP.z, grid:at(i, (to_y - 1), k).UP.z, grid:at(i, to_y, k).UP.z = UPz, UPz, UPz

      UPx = grid:at(i, 2, k).UP.x
      grid:at(i, 1, k).UP.x, grid:at(i, 0, k).UP.x = UPx, UPx

      UPy = grid:at(i, 2, k).UP.y
      grid:at(i, 1, k).UP.y, grid:at(i, 0, k).UP.y = UPy, UPy

      UPz = grid:at(i, 2, k).UP.z
      grid:at(i, 1, k).UP.z, grid:at(i, 0, k).UP.z = UPz, UPz
   end
   end

   --X
   for j = 0, to_y do
   for k = 0, to_z do
      UPx = grid:at((to_x - 2), j, k).UP.x
      grid:at((to_x - 1), j, k).UP.x, grid:at(to_x, j, k).UP.x = UPx, UPx

      UPy = grid:at((to_x - 2), j, k).UP.y
      grid:at((to_x - 1), j, k).UP.y, grid:at(to_x, j, k).UP.y = UPy, UPy

      UPz = grid:at((to_x - 2), j, k).UP.z
      grid:at((to_x - 1), j, k).UP.z, grid:at(to_x, j, k).UP.z = UPz, UPz

      UPx = grid:at(2, j, k).UP.x
      grid:at(1, j, k).UP.x, grid:at(0, j, k).UP.x = UPx, UPx

      UPy = grid:at(2, j, k).UP.y
      grid:at(1, j, k).UP.y, grid:at(0, j, k).UP.y = UPy, UPy

      UPz = grid:at(2, j, k).UP.z
      grid:at(1, j, k).UP.z, grid:at(0, j, k).UP.z = UPz, UPz
   end
   end
end

function P.nonperturbed_UE(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local UEx = 0.0
   local UEy = 0.0
   local UEz = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      UEx = grid:at(i, j, (to_z - 3)).UE.x
      grid:at(i ,j, (to_z - 2)).UE.x, grid:at(i ,j, (to_z - 1)).UE.x, grid:at(i, j, to_z).UE.x = UEx, UEx, UEx

      UEy = grid:at(i, j, (to_z - 3)).UE.y
      grid:at(i ,j, (to_z - 2)).UE.y, grid:at(i ,j, (to_z - 1)).UE.y, grid:at(i, j, to_z).UE.y = UEy, UEy, UEy

      UEz = grid:at(i, j, (to_z - 3)).UE.z
      grid:at(i ,j, (to_z - 2)).UE.z, grid:at(i ,j, (to_z - 1)).UE.z, grid:at(i, j, to_z).UE.z = UEz, UEz, UEz

      UEx = grid:at(i, j, 2).UE.x
      grid:at(i, j, 1).UE.x, grid:at(i, j, 0).UE.x = UEx, UEx

      UEy = grid:at(i, j, 2).UE.y
      grid:at(i, j, 1).UE.y, grid:at(i, j, 0).UE.y = UEy, UEy

      UEz = grid:at(i, j, 2).UE.z
      grid:at(i, j, 1).UE.z, grid:at(i, j, 0).UE.z = UEz, UEz
  end
  end

  -- Y
  for i = 0, to_x do
  for k = 0, to_z do
     UEx = grid:at(i, (to_y - 3), k).UE.x
     grid:at(i, (to_y - 2), k).UE.x, grid:at(i, (to_y - 1), k).UE.x, grid:at(i, to_y ,k).UE.x = UEx, UEx, UEx

     UEy = grid:at(i, (to_y - 3), k).UE.y
     grid:at(i, (to_y - 2), k).UE.y, grid:at(i, (to_y - 1), k).UE.y, grid:at(i, to_y ,k).UE.y = UEy, UEy, UEy

     UEz = grid:at(i, (to_y - 3), k).UE.z
     grid:at(i, (to_y - 2), k).UE.z, grid:at(i, (to_y - 1), k).UE.z, grid:at(i, to_y ,k).UE.z = UEz, UEz, UEz

     UEx = grid:at(i, 2, k).UE.x
     grid:at(i, 1, k).UE.x, grid:at(i, 0, k).UE.x = UEx, UEx

     UEy = grid:at(i, 2, k).UE.y
     grid:at(i, 1, k).UE.y, grid:at(i, 0, k).UE.y = UEy, UEy

     UEz = grid:at(i, 2, k).UE.z
     grid:at(i, 1, k).UE.z, grid:at(i, 0, k).UE.z = UEz, UEz
  end
  end

  --X
  for j = 0, to_y do
  for k = 0, to_z do
     UEx = grid:at(to_x - 2, j, k).UE.x
     grid:at((to_x - 1), j, k).UE.x, grid:at(to_x, j, k).UE.x = UEx, UEx

     UEy = grid:at((to_x - 2), j, k).UE.y
     grid:at((to_x - 1), j, k).UE.y, grid:at(to_x, j, k).UE.y = UEy, UEy

     UEz = grid:at((to_x - 2), j, k).UE.z
     grid:at((to_x - 1), j, k).UE.z, grid:at(to_x, j, k).UE.z = UEz, UEz

     UEx = grid:at(2, j, k).UE.x
     grid:at(1, j, k).UE.x, grid:at(0, j, k).UE.x = UEx, UEx

     UEy = grid:at(2, j, k).UE.y
     grid:at(1, j, k).UE.y, grid:at(0, j, k).UE.y = UEy, UEy

     UEz = grid:at(2, j, k).UE.z
     grid:at(1, j, k).UE.z, grid:at(0, j, k).UE.z = UEz, UEz
  end
  end
end

function P.nonperturbed_MF(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local Bx = 0.0
   local By = 0.0
   local Bz = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      Bx = grid:at(i, j, (to_z - 3)).B.x
      grid:at(i ,j, (to_z - 2)).B.x, grid:at(i ,j, (to_z - 1)).B.x, grid:at(i, j, to_z).B.x = Bx, Bx, Bx

      By = grid:at(i, j, (to_z - 3)).B.y
      grid:at(i ,j, (to_z - 2)).B.y, grid:at(i ,j, (to_z - 1)).B.y, grid:at(i, j, to_z).B.y = By, By, By

      Bz = grid:at(i, j, (to_z - 3)).B.z
      grid:at(i ,j, (to_z - 2)).B.z, grid:at(i ,j, (to_z - 1)).B.z, grid:at(i, j, to_z).B.z = Bz, Bz, Bz

      Bx = grid:at(i, j, 2).B.x
      grid:at(i, j, 1).B.x, grid:at(i, j, 0).B.x = Bx, Bx

      By = grid:at(i, j, 2).B.y
      grid:at(i, j, 1).B.y, grid:at(i, j, 0).B.y = By, By

      Bz = grid:at(i, j, 2).B.z
      grid:at(i, j, 1).B.z, grid:at(i, j, 0).B.z = Bz, Bz
  end
  end

  -- Y
  for i = 0, to_x do
  for k = 0, to_z do
     Bx = grid:at(i, (to_y - 3), k).B.x
     grid:at(i, (to_y - 2), k).B.x, grid:at(i, (to_y - 1), k).B.x, grid:at(i, to_y ,k).B.x = Bx, Bx, Bx

     By = grid:at(i, (to_y - 3), k).B.y
     grid:at(i, (to_y - 2), k).B.y, grid:at(i, (to_y - 1), k).B.y, grid:at(i, to_y ,k).B.y = By, By, By

     Bz = grid:at(i, (to_y - 3), k).B.z
     grid:at(i, (to_y - 2), k).B.z, grid:at(i, (to_y - 1), k).B.z, grid:at(i, to_y ,k).B.z = Bz, Bz, Bz

     Bx = grid:at(i, 2, k).B.x
     grid:at(i, 1, k).B.x, grid:at(i, 0, k).B.x = Bx, Bx

     By = grid:at(i, 2, k).B.y
     grid:at(i, 1, k).B.y, grid:at(i, 0, k).B.y = By, By

     Bz = grid:at(i, 2, k).B.z
     grid:at(i, 1, k).B.z, grid:at(i, 0, k).B.z = Bz, Bz
  end
  end

  --X
  for j = 0, to_y do
  for k = 0, to_z do
     Bx = grid:at(to_x - 2, j, k).B.x
     grid:at((to_x - 1), j, k).B.x, grid:at(to_x, j, k).B.x = Bx, Bx

     By = grid:at((to_x - 2), j, k).B.y
     grid:at((to_x - 1), j, k).B.y, grid:at(to_x, j, k).B.y = By, By

     Bz = grid:at((to_x - 2), j, k).B.z
     grid:at((to_x - 1), j, k).B.z, grid:at(to_x, j, k).B.z = Bz, Bz

     Bx = grid:at(2, j, k).B.x
     grid:at(1, j, k).B.x, grid:at(0, j, k).B.x = Bx, Bx

     By = grid:at(2, j, k).B.y
     grid:at(1, j, k).B.y, grid:at(0, j, k).B.y = By, By

     Bz = grid:at(2, j, k).B.z
     grid:at(1, j, k).B.z, grid:at(0, j, k).B.z = Bz, Bz
  end
  end
end

function P.nonperturbed_EF(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local Ex = 0.0
   local Ey = 0.0
   local Ez = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      Ex = grid:at(i, j, (to_z - 3)).E.x
      grid:at(i, j, (to_z - 2)).E.x, grid:at(i, j, (to_z - 1)).E.x, grid:at(i, j, to_z).E.x = Ex, Ex, Ex

      Ey = grid:at(i, j, (to_z - 3)).E.y
      grid:at(i, j, (to_z - 2)).E.y, grid:at(i, j, (to_z - 1)).E.y, grid:at(i, j, to_z).E.y = Ey, Ey, Ey

      Ez = grid:at(i, j, (to_z - 3)).E.z
      grid:at(i, j, (to_z - 2)).E.z, grid:at(i, j, (to_z - 1)).E.z, grid:at(i, j, to_z).E.z = Ez, Ez, Ez

      Ex = grid:at(i, j, 2).E.x
      grid:at(i, j, 1).E.x, grid:at(i, j, 0).E.x = Ex, Ex

      Ey = grid:at(i, j, 2).E.y
      grid:at(i, j, 1).E.y, grid:at(i, j, 0).E.y = Ey, Ey

      Ez = grid:at(i, j, 2).E.z
      grid:at(i, j, 1).E.z, grid:at(i, j, 0).E.z = Ez, Ez
   end
   end

   -- Y
   for i = 0, to_x do
   for k = 0, to_z do
      Ex = grid:at(i, (to_y - 3), k).E.x
      grid:at(i, (to_y - 2), k).E.x, grid:at(i, (to_y - 1), k).E.x, grid:at(i, to_y, k).E.x = Ex, Ex, Ex

      Ey = grid:at(i, (to_y - 3), k).E.y
      grid:at(i, (to_y - 2), k).E.y, grid:at(i, (to_y - 1), k).E.y, grid:at(i, to_y, k).E.y = Ey, Ey, Ey

      Ez = grid:at(i, (to_y - 3), k).E.z
      grid:at(i, (to_y - 2), k).E.z, grid:at(i, (to_y - 1), k).E.z, grid:at(i, to_y, k).E.z = Ez, Ez, Ez

      Ex = grid:at(i, 2, k).E.x
      grid:at(i, 1, k).E.x, grid:at(i, 0, k).E.x = Ex, Ex

      Ey = grid:at(i, 2, k).E.y
      grid:at(i, 1, k).E.y, grid:at(i, 0, k).E.y = Ey, Ey

      Ez = grid:at(i, 2, k).E.z
      grid:at(i, 1, k).E.z, grid:at(i, 0, k).E.z = Ez, Ez
   end
   end

   --X
   for j = 0, to_y do
   for k = 0, to_z do
      Ex = grid:at((to_x - 2), j, k).E.x
      grid:at((to_x - 1), j, k).E.x, grid:at(to_x, j, k).E.x = Ex, Ex

      Ey = grid:at((to_x - 2), j, k).E.y
      grid:at((to_x - 1), j, k).E.y, grid:at(to_x, j, k).E.y = Ey, Ey

      Ez = grid:at((to_x - 2), j, k).E.z
      grid:at((to_x - 1), j, k).E.z, grid:at(to_x, j, k).E.z = Ez, Ez

      Ex = grid:at(2, j, k).E.x
      grid:at(1, j, k).E.x, grid:at(0, j, k).E.x = Ex, Ex

      Ey = grid:at(2, j, k).E.y
      grid:at(1, j, k).E.y, grid:at(0, j, k).E.y = Ey, Ey

      Ez = grid:at(2, j, k).E.z
      grid:at(1, j, k).E.z, grid:at(0, j, k).E.z = Ez, Ez
   end
   end
end

function P.nonperturbed_grp_NP(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local NP = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      NP = grid:at(i, j, (to_z - 3)).NP
      grid:at(i, j, (to_z - 2)).NP, grid:at(i, j, (to_z - 1)).NP, grid:at(i,j,to_z).NP = NP, NP, NP

      NP = grid:at(i, j, 2).NP;
      grid:at(i, j, 1).NP, grid:at(i, j, 0).NP = NP, NP
   end
   end

   -- Y
   for i = 0, to_x do
   for k = 0, to_z do
      NP = grid:at(i, (to_y - 3), k).NP
      grid:at(i, (to_y - 2), k).NP, grid:at(i, (to_y - 1), k).NP, grid:at(i, to_y, k).NP = NP, NP, NP

      NP = grid:at(i, 2, k).NP;
      grid:at(i, 1, k).NP, grid:at(i, 0, k).NP = NP, NP
   end
   end

   --X
   for j = 0, to_y do
   for k = 0, to_z do
      NP = grid:at((to_x - 3), j, k).NP
      grid:at((to_x - 2), j, k).NP, grid:at((to_x - 1), j, k).NP, grid:at(to_x, j, k).NP = NP, NP, NP

      NP = grid:at(2, j, k).NP
      grid:at(1, j, k).NP, grid:at(0, j, k).NP = NP, NP
   end
   end
end

function P.nonperturbed_grp_UP(grid)
   local to_x = grid:size_x() - 1
   local to_y = grid:size_y() - 1
   local to_z = grid:size_z() - 1

   local UPx = 0.0
   local UPy = 0.0
   local UPz = 0.0

   -- Z
   for i = 0, to_x do
   for j = 0, to_y do
      UPx = grid:at(i, j, (to_z - 3)).UP.x
      grid:at(i, j, (to_z - 2)).UP.x, grid:at(i, j, (to_z - 1)).UP.x, grid:at(i, j, to_z).UP.x = UPx, UPx, UPx

      UPy = grid:at(i, j, (to_z - 3)).UP.y
      grid:at(i, j, (to_z - 2)).UP.y, grid:at(i, j, (to_z - 1)).UP.y, grid:at(i, j, to_z).UP.y = UPy, UPy, UPy

      UPz = grid:at(i, j, (to_z - 3)).UP.z
      grid:at(i, j, (to_z - 2)).UP.z, grid:at(i, j, (to_z - 1)).UP.z, grid:at(i, j, to_z).UP.z = UPz, UPz, UPz

      UPx = grid:at(i, j, 2).UP.x
      grid:at(i, j, 1).UP.x, grid:at(i, j, 0).UP.x = UPx, UPx

      UPy = grid:at(i, j, 2).UP.y
      grid:at(i, j, 1).UP.y, grid:at(i, j, 0).UP.y = UPy, UPy

      UPz = grid:at(i, j, 2).UP.z
      grid:at(i, j, 1).UP.z, grid:at(i, j, 0).UP.z = UPz, UPz
   end
   end

   -- Y
   for i = 0, to_x do
   for k = 0, to_z do
      UPx = grid:at(i, (to_y - 3), k).UP.x
      grid:at(i, (to_y - 2), k).UP.x, grid:at(i, (to_y - 1), k).UP.x, grid:at(i, to_y, k).UP.x = UPx, UPx, UPx

      UPy = grid:at(i, (to_y - 3), k).UP.y
      grid:at(i, (to_y - 2), k).UP.y, grid:at(i, (to_y - 1), k).UP.y, grid:at(i, to_y, k).UP.y = UPy, UPy, UPy

      UPz = grid:at(i, (to_y - 3), k).UP.z
      grid:at(i, (to_y - 2), k).UP.z, grid:at(i, (to_y - 1), k).UP.z, grid:at(i, to_y, k).UP.z = UPz, UPz, UPz

      UPx = grid:at(i, 2, k).UP.x
      grid:at(i, 1, k).UP.x, grid:at(i, 0, k).UP.x = UPx, UPx

      UPy = grid:at(i, 2, k).UP.y
      grid:at(i, 1, k).UP.y, grid:at(i, 0, k).UP.y = UPy, UPy

      UPz = grid:at(i, 2, k).UP.z
      grid:at(i, 1, k).UP.z, grid:at(i, 0, k).UP.z = UPz, UPz
   end
   end

   --X
   for j = 0, to_y do
   for k = 0, to_z do
      UPx = grid:at((to_x - 2), j, k).UP.x
      grid:at((to_x - 1), j, k).UP.x, grid:at(to_x, j, k).UP.x = UPx, UPx

      UPy = grid:at((to_x - 2), j, k).UP.y
      grid:at((to_x - 1), j, k).UP.y, grid:at(to_x, j, k).UP.y = UPy, UPy

      UPz = grid:at((to_x - 2), j, k).UP.z
      grid:at((to_x - 1), j, k).UP.z, grid:at(to_x, j, k).UP.z = UPz, UPz

      UPx = grid:at(2, j, k).UP.x
      grid:at(1, j, k).UP.x, grid:at(0, j, k).UP.x = UPx, UPx

      UPy = grid:at(2, j, k).UP.y
      grid:at(1, j, k).UP.y, grid:at(0, j, k).UP.y = UPy, UPy

      UPz = grid:at(2, j, k).UP.z
      grid:at(1, j, k).UP.z, grid:at(0, j, k).UP.z = UPz, UPz
   end
   end
end

return P
