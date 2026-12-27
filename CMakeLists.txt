cmake_minimum_required(VERSION 3.18)
project(open-pic LANGUAGES CXX C)

set(CMAKE_CONFIGURATION_TYPES "Debug;Release;RelWithDebInfo" CACHE STRING "" FORCE)

# 1. GLOBAL SETTINGS
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Mute "unsafe" function warnings in MSVC
if(MSVC)
    add_definitions(-D_CRT_SECURE_NO_WARNINGS)
endif()

# 2. THIRD-PARTY DEPENDENCIES (downloaded at configure time)
# Same versions as open-pic-2. SOURCE_SUBDIR points at a folder without a
# CMakeLists.txt, so FetchContent only downloads and unpacks the sources and
# never runs the libraries' own build scripts.
include(FetchContent)

FetchContent_Declare(lua
    URL      https://www.lua.org/ftp/lua-5.4.8.tar.gz
    URL_HASH SHA256=4f18ddae154e793e46eeab727c59ef1c0c0c2b744e7b94219710d76f530629ae
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    SOURCE_SUBDIR _none
)
FetchContent_Declare(sol2
    URL      https://github.com/ThePhD/sol2/archive/refs/tags/v3.3.0.tar.gz
    URL_HASH SHA256=b82c5de030e18cb2bcbcefcd5f45afd526920c517a96413f0b59b4332d752a1e
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    SOURCE_SUBDIR _none
)
FetchContent_Declare(fmt
    URL      https://github.com/fmtlib/fmt/releases/download/10.2.1/fmt-10.2.1.zip
    URL_HASH SHA256=312151a2d13c8327f5c9c586ac6cf7cddc1658e8f53edae0ec56509c8fa516c9
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    SOURCE_SUBDIR _none
)
FetchContent_MakeAvailable(lua sol2 fmt)

# Lua: static library from the core and standard-library sources
# (lua.c and luac.c are left out: they define their own main()).
set(LUA_SRC_DIR "${lua_SOURCE_DIR}/src")
add_library(liblua STATIC
    ${LUA_SRC_DIR}/lapi.c     ${LUA_SRC_DIR}/lcode.c    ${LUA_SRC_DIR}/lctype.c
    ${LUA_SRC_DIR}/ldebug.c   ${LUA_SRC_DIR}/ldo.c      ${LUA_SRC_DIR}/ldump.c
    ${LUA_SRC_DIR}/lfunc.c    ${LUA_SRC_DIR}/lgc.c      ${LUA_SRC_DIR}/llex.c
    ${LUA_SRC_DIR}/lmem.c     ${LUA_SRC_DIR}/lobject.c  ${LUA_SRC_DIR}/lopcodes.c
    ${LUA_SRC_DIR}/lparser.c  ${LUA_SRC_DIR}/lstate.c   ${LUA_SRC_DIR}/lstring.c
    ${LUA_SRC_DIR}/ltable.c   ${LUA_SRC_DIR}/ltm.c      ${LUA_SRC_DIR}/lundump.c
    ${LUA_SRC_DIR}/lvm.c      ${LUA_SRC_DIR}/lzio.c
    ${LUA_SRC_DIR}/lauxlib.c  ${LUA_SRC_DIR}/lbaselib.c ${LUA_SRC_DIR}/lcorolib.c
    ${LUA_SRC_DIR}/ldblib.c   ${LUA_SRC_DIR}/liolib.c   ${LUA_SRC_DIR}/lmathlib.c
    ${LUA_SRC_DIR}/loadlib.c  ${LUA_SRC_DIR}/loslib.c   ${LUA_SRC_DIR}/lstrlib.c
    ${LUA_SRC_DIR}/ltablib.c  ${LUA_SRC_DIR}/lutf8lib.c ${LUA_SRC_DIR}/linit.c
)
target_include_directories(liblua PUBLIC "${LUA_SRC_DIR}")

# 3. DEFINE THE EXECUTABLE
file(GLOB_RECURSE SOURCES "src/*.cpp")
file(GLOB_RECURSE HEADERS "src/*.h")
add_executable(${PROJECT_NAME} ${SOURCES} ${HEADERS})
source_group(TREE "${CMAKE_SOURCE_DIR}/src" FILES ${SOURCES} ${HEADERS})

# 5. OPTIMIZATION AND COMPILER FLAGS
if(MSVC)
    target_compile_options(${PROJECT_NAME} PRIVATE 
        /W3 /GR /EHsc /permissive- /Zc:__cplusplus /Zc:twoPhase- /arch:AVX2 /bigobj
    )

    # Debug: no optimizations, full checks
    target_compile_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:Debug>:/Od;/Zi;/RTC1;/D_DEBUG>"
    )

    # Release: maximum performance
    target_compile_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:Release>:/Ox;/GL;/fp:precise;/DNDEBUG>"
    )

    # RelWithDebInfo: optimized but debuggable (NO /GL!)
    target_compile_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:RelWithDebInfo>:/Ox;/fp:precise;/DNDEBUG;/Zi>"
    )

    # Link options
    target_link_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:Release>:/LTCG>"
        "$<$<CONFIG:RelWithDebInfo>:/DEBUG>"
    )

else()
    # GCC/Clang
    target_compile_options(${PROJECT_NAME} PRIVATE -Wall -Wextra)

    target_compile_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:Debug>:-Og;-g>"
    )

    # Release: max perf
    target_compile_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:Release>:-O3;-march=native;-DNDEBUG>"
    )

    # RelWithDebInfo: optimized + debuggable (NO fast-math!)
    target_compile_options(${PROJECT_NAME} PRIVATE 
        "$<$<CONFIG:RelWithDebInfo>:-O3;-march=native;-g;-DNDEBUG>"
    )
endif()

# 6. INCLUDE DIRECTORIES
target_include_directories(${PROJECT_NAME} PRIVATE
    "${CMAKE_SOURCE_DIR}/src"
    "${sol2_SOURCE_DIR}/include"
    "${fmt_SOURCE_DIR}/include"
)

target_compile_definitions(${PROJECT_NAME} PRIVATE FMT_HEADER_ONLY)

# 7. LINK LIBRARIES
target_link_libraries(${PROJECT_NAME} PRIVATE 
    liblua
)

# 8. OPENMP SUPPORT (Using LLVM backend for MSVC 2022)
find_package(OpenMP REQUIRED)
if(OpenMP_CXX_FOUND)
    if(MSVC)
        # Use LLVM-based OpenMP for better performance and C++11/14/17 support
        target_compile_options(${PROJECT_NAME} PRIVATE /openmp:llvm)
        # Explicitly link the OpenMP runtime for LLVM-MSVC
        target_link_libraries(${PROJECT_NAME} PRIVATE libomp)
    else()
        target_link_libraries(${PROJECT_NAME} PRIVATE OpenMP::OpenMP_CXX)
    endif()
endif()

# 9. OUTPUT AND DEBUGGER PROPERTIES
set_target_properties(${PROJECT_NAME} PROPERTIES 
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
)

if(MSVC)
    set_target_properties(${PROJECT_NAME} PROPERTIES
        VS_DEBUGGER_COMMAND_ARGUMENTS "main.lua"
        VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    )
endif()

# 10. TESTS (ctest -C Release)
# Every case under sim/tasks/04_VERIFICATION checks itself and prints
# "VERIFICATION PASSED"; each runs in its own directory under the build tree.
# The simulations under sim/tasks are smoke-tested for a few steps
# (label "smoke"): ctest -C Release -L verification | -L smoke.
option(OPIC_SMOKE_TESTS "Add few-step smoke runs of the simulations to CTest" ON)
enable_testing()

file(GLOB OPIC_VERIFICATION_CASES LIST_DIRECTORIES true
     "${CMAKE_SOURCE_DIR}/sim/tasks/04_VERIFICATION/*")
foreach(case_dir ${OPIC_VERIFICATION_CASES})
    if(EXISTS "${case_dir}/main.lua")
        get_filename_component(case_name "${case_dir}" NAME)
        set(work_dir "${CMAKE_BINARY_DIR}/tests/verification/${case_name}")
        file(MAKE_DIRECTORY "${work_dir}")
        add_test(NAME verification.${case_name}
                 COMMAND $<TARGET_FILE:${PROJECT_NAME}> "${case_dir}/main.lua"
                 WORKING_DIRECTORY "${work_dir}")
        set_tests_properties(verification.${case_name} PROPERTIES
            ENVIRONMENT "OPIC_NO_PAUSE=1"
            PASS_REGULAR_EXPRESSION "VERIFICATION PASSED"
            FAIL_REGULAR_EXPRESSION "VERIFICATION FAILED;Lua Runtime Error"
            LABELS verification
            TIMEOUT 1200)
    endif()
endforeach()

if(OPIC_SMOKE_TESTS)
    file(GLOB OPIC_SIM_CASES LIST_DIRECTORIES false
         "${CMAKE_SOURCE_DIR}/sim/tasks/*/*/main.lua")
    foreach(script ${OPIC_SIM_CASES})
        get_filename_component(case_dir "${script}" DIRECTORY)
        get_filename_component(case_name "${case_dir}" NAME)
        get_filename_component(group_dir "${case_dir}" DIRECTORY)
        get_filename_component(group_name "${group_dir}" NAME)
        if(NOT group_name STREQUAL "04_VERIFICATION")
            set(work_dir "${CMAKE_BINARY_DIR}/tests/smoke/${group_name}_${case_name}")
            file(MAKE_DIRECTORY "${work_dir}")
            add_test(NAME smoke.${group_name}.${case_name}
                     COMMAND $<TARGET_FILE:${PROJECT_NAME}> "${script}"
                     WORKING_DIRECTORY "${work_dir}")
            set_tests_properties(smoke.${group_name}.${case_name} PROPERTIES
                ENVIRONMENT "OPIC_NO_PAUSE=1;OPIC_MAX_STEPS=5"
                FAIL_REGULAR_EXPRESSION "Lua Runtime Error"
                LABELS smoke
                TIMEOUT 600)
        endif()
    endforeach()
endif()