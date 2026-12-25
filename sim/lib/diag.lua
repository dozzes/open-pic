--[[
NAME
  diag

FUNCTIONS
  backup

NOTES
    Package for print to standard output (stdout) and file
]]

local P = {}

if _REQUIREDNAME == nil then
   backup = P
else
   _G[_REQUIREDNAME] = P
end

function store_output(params)
   local t = params.current_time_step
   local st = params.save_time_steps

   if (t == 0) then
      os.execute("mkdir diag")
   end

   local ts = (t % st)

   if (ts == 0) or (t == params.time_steps) then
      os.execute("copy /Y *markers*.dat .\\diag")
      os.execute("copy /Y at*.dat .\\diag")
      os.execute("copy /Y *part*.dat .\\diag")

     if (params.save_grid_x_plains) then
        os.execute("copy /Y *_x_*_grd_*.dat .\\diag")
     end

      if (params.save_grid_y_plains) then
         os.execute("copy /Y *_y_" .. bunch_y_node .. "_grd_*.dat .\\diag")
      end

      if (params.save_grid_z_plains) then
         os.execute("copy /Y *_z_" .. bunch_z_node .. "_grd_*.dat .\\diag")
      end

      if (params.save_whole_grid) then
         os.execute("copy /Y *xyz*.dat .\\diag")
      end

      os.execute("rar.exe m -idq -mt4 -m5 " .. t .. " *.dat")
   end
end
return P
