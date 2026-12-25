#include "config/config.h"
#include "lua/use_lua.h"
#include "lua/bind_to_lua.h"
#include "io/io_utilities.h"
#include "particles/particles.h"
#include "grid/grid.h"
#include "core/simulate.h"
#include <fmt/core.h>
#include <cstdlib>

namespace {

// Interactive runs keep the console open on failure; batch runs (CTest, scripts)
// set OPIC_NO_PAUSE to any value.
void pause_on_error()
{
    if (std::getenv("OPIC_NO_PAUSE") == nullptr)
    {
        std::cerr << "\nPress any key to exit ...";
        std::cin.get();
    }
}

} // namespace

int main(int argc, char* argv[])
{
    print_header();

    auto& lua = get_lua_state();

    // grid and particles objects
    Particles particles;
    Grid grid;
    int exit_code = 0;

    try
    {
        if (argc != 2)
        {
            std::cerr << "Usage: opic <setup script in Lua>\n";
            pause_on_error();
            return 2;
        }

        std::cout << "\nRun configuration script: \"" << argv[1] << "\" ...\n\n";
        if (!bind_to_lua(lua, argv[1], grid, particles))
        {
            std::cerr << "\nLua script running failed.";
            pause_on_error();
            return 1;
        }

        PIC::Config::to_stream(std::cout);
        std::ofstream ofs_params("opic_config.txt");
        if (ofs_params)
        {
            ofs_params << std::boolalpha;
            PIC::Config::to_stream(ofs_params);
        }

        long start_time = elapsed_seconds();

        PIC::simulate(grid, particles);

        long run_time = (elapsed_seconds() - start_time);

        std::cout << "\nRun time: " << run_time << " sec.\nFinished!";

        PIC::Config::logger() << "\nRun time: " << run_time << " sec.\nFinished!";

        // A script may report its own result (verification tasks do) by setting
        // the global opic_exit_code; non-zero means the check failed.
        sol::object script_code = lua["opic_exit_code"];
        if (script_code.is<int>())
            exit_code = script_code.as<int>();
    }
    catch (const sol::error& e)
    {
        auto& lua = get_lua_state();
        log(lua_tostring(lua, -1), true);
        log(e.what(), true);
        exit_code = 1;
    }
    catch (const std::exception& e)
    {
        log(e.what(), true);
        exit_code = 1;
    }
    catch (...)
    {
        std::cerr << "\nUndefined error occurred."
                     "\nPlease check \""
                  << argv[1] << "\"" << std::endl;
        exit_code = 1;
    }

    return exit_code;
}
