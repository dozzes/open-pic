#include "lua/call_lua_function.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"
#include "particles/particles.h"

#include <fmt/core.h>

#include <stdexcept>

bool call_lua_function(const char* func_name)
{
    auto& lua = get_lua_state();
    sol::state_view sv(static_cast<lua_State*>(lua));

    try {
        sol::protected_function f = sv[func_name];
        if (!f.valid()) {
            fmt::print("Function '{}' not found in main.lua\n", func_name);
            return false;
        }

        auto result = f();
        if (!result.valid()) {
            sol::error err = result;
            fmt::print("Lua Runtime Error in '{}': {}\n", func_name, err.what());
            return false;
        }
    }
    catch (const std::exception& e) {
        fmt::print("C++ Exception: {}\n", e.what());
        return false;
    }
    return true;
}

void call_lua_hook(const char* func_name)
{
    auto& lua = get_lua_state();
    sol::state_view sv(static_cast<lua_State*>(lua));

    sol::protected_function f = sv[func_name];
    if (!f.valid())
        return;

    auto result = f();
    if (!result.valid())
    {
        const sol::error err = result;
        throw std::runtime_error(fmt::format("Lua Runtime Error in '{}': {}", func_name, err.what()));
    }
}

bool lua_validate_particle(const Particle& particle)
{
    auto& lua = get_lua_state();

    bool ok = true;

    try
    {
        ok = ScriptBridge::Call<bool>(lua, "validate_particle", particle);
    }
    catch (std::exception& /*e*/)
    {
        std::string msg = fmt::format("Function <validate_particle()> not defined or invalid in \"{}\".", PIC::Config::cfg_script_name());
        print(msg);
        ok = false;
    }

    return ok;
}
