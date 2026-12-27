--[[
NAME
   verify

FUNCTIONS
   start(name)                       starts a verification case
   at_last_step(f)                   runs f() at the end of the last time step, then finish()
   check(label, value, limit)        passes when |value| <= limit
   check_true(label, cond)           passes when cond is true
   check_close(label, got, want, rel)  passes when |got - want| <= rel*|want|
   check_previous(label, got, previous, rel)  the same against a result of an earlier
                                     run of this engine: a regression check, used where
                                     no theory or independent result exists
   finish()                          prints the report and sets the exit code

   max_abs(grid, i1, i2, j1, j2, k1, k2, f)  max of |f(cell)| over a block of cells
   interior(grid, margin)            -> i1, i2, j1, j2, k1, k2 without margin boundary layers
   div_B(grid, i, j, k)              discrete div B kept exactly by the Faraday update
   fit_slope(t, y)                   least-squares slope of y(t)
   series(name, columns)             -> s; s.add(v1, v2, ...) appends a row to series_<name>.csv

NOTES
   The report goes to stdout and to verification_result.txt. The last line is
   "VERIFICATION PASSED: <name>" or "VERIFICATION FAILED: <name>"; CTest
   matches these lines. finish() also sets the global opic_exit_code, which
   the engine returns as the process exit code.

   The series files hold the curves of tools/make_verification_page.py
   (docs/verification.html): one header line with the column names, then
   one comma-separated row per sample. finish() closes them.
]]

local P = {}

local case_name = "unnamed"
local results = {}
local open_series = {}

function P.start(name)
   case_name = name
   results = {}
end

function P.series(name, columns)
   local f = io.open("series_" .. name .. ".csv", "w")
   f:write(table.concat(columns, ","), "\n")
   table.insert(open_series, f)
   local s = {}
   function s.add(...)
      local row = { ... }
      for i = 1, #row do row[i] = string.format("%.10g", row[i]) end
      f:write(table.concat(row, ","), "\n")
   end
   return s
end

local function add(ok, text)
   table.insert(results, { ok = ok, text = text })
   io.write((ok and "  [ok]   " or "  [FAIL] ") .. text .. "\n")
end

function P.check(label, value, limit)
   local ok = (value == value) and math.abs(value) <= limit   -- NaN fails
   add(ok, string.format("%-44s |%.3e| <= %.3e", label, value, limit))
   return ok
end

-- Pass when cond is true; for yes/no conditions such as "particle kept".
function P.check_true(label, cond)
   add(cond and true or false, string.format("%-44s %s", label, cond and "true" or "false"))
   return cond and true or false
end

function P.check_close(label, got, want, rel)
   local err = math.abs(got - want)
   local ok = (got == got) and err <= rel*math.abs(want)
   add(ok, string.format("%-44s %.6g vs %.6g (rel. err %.2e, tol %.1e)",
                         label, got, want, err/math.abs(want), rel))
   return ok
end

-- Regression only: it shows that the result has not changed, not that it is right.
function P.check_previous(label, got, previous, rel)
   return P.check_close("[regression] " .. label, got, previous, rel)
end

function P.info(text)
   io.write("  [info] " .. text .. "\n")
   table.insert(results, { info = true, text = text })
end

function P.finish()
   for _, f in ipairs(open_series) do f:close() end
   open_series = {}
   local passed = #results > 0
   for _, r in ipairs(results) do
      if not r.info and not r.ok then passed = false end
   end

   local f = io.open("verification_result.txt", "w")
   f:write("case: ", case_name, "\n")
   for _, r in ipairs(results) do
      local tag = r.info and "info" or (r.ok and "ok" or "FAIL")
      f:write(string.format("%-5s %s\n", tag, r.text))
   end
   local verdict = (passed and "VERIFICATION PASSED: " or "VERIFICATION FAILED: ") .. case_name
   f:write(verdict, "\n")
   f:close()

   io.write("\n", verdict, "\n")
   io.flush()
   opic_exit_code = passed and 0 or 1
   return passed
end

function P.at_last_step(f)
   local done = false
   return function()
      if not done and pic_parameters.current_time_step >= pic_parameters.time_steps then
         done = true
         local ok, err = pcall(f)
         if not ok then
            add(false, "check raised an error: " .. tostring(err))
         end
         P.finish()
      end
   end
end

function P.interior(grid, margin)
   return margin, grid:size_x() - 1 - margin,
          margin, grid:size_y() - 1 - margin,
          margin, grid:size_z() - 1 - margin
end

function P.max_abs(grid, i1, i2, j1, j2, k1, k2, f)
   local m = 0.0
   for i = i1, i2 do
   for j = j1, j2 do
   for k = k1, k2 do
      local v = math.abs(f(grid:at(i, j, k), i, j, k))
      if v ~= v then return v end   -- NaN
      if v > m then m = v end
   end
   end
   end
   return m
end

-- Backward-difference divergence (times h): the Yee update in
-- calc_magnetic_field_half_time keeps it constant in time exactly.
function P.div_B(grid, i, j, k)
   local B = grid:at(i, j, k).B
   return (B.x - grid:at(i - 1, j, k).B.x)
        + (B.y - grid:at(i, j - 1, k).B.y)
        + (B.z - grid:at(i, j, k - 1).B.z)
end

function P.fit_slope(t, y)
   local n = #t
   local st, sy, stt, sty = 0.0, 0.0, 0.0, 0.0
   for i = 1, n do
      st = st + t[i]; sy = sy + y[i]
      stt = stt + t[i]*t[i]; sty = sty + t[i]*y[i]
   end
   return (n*sty - st*sy)/(n*stt - st*st)
end

return P
