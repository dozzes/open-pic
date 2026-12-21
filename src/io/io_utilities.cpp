#include "io/io_utilities.h"

#include <fmt/core.h>
#include <string>
#include <ctime>


void print_header()
{
    fmt::print(R"(
"======================================================\n"
" *                                                  * \n"
"           _ \                  _ \_ _|  __|          \n
"          (   |_ \  -_)   \____|__/  |  (             \n
"         \___/.__/\___|_| _|   _|  ___|\___|          \n
"             _|                                       \n
" *                                                  * \n"
"======================================================\n"
"  3D hybrid particle-in-cell plasma simulation tool.  \n"
"                                                      \n"
"  Institute of Radiophysics and Electronics NAS RA.   \n"
"                    www.irphe.am                      \n"
"                                                      \n"
"  version 2.0 05/08/2018         osipyan@gmail.com    \n"
"======================================================\n"
)");
}

clock_t elapsed_seconds()
{
    static time_t start = time(0);
    return (time(0) - start);
}

std::string create_out_file_name(const std::string& prefix, const std::string& type_name,
    index_t step)
{
    static size_t time_steps_width = fmt::formatted_size("{}", PIC::Config::time_steps());
    return fmt::format("{}_{}_{:0{}}.dat", prefix, type_name, step, time_steps_width);
}
