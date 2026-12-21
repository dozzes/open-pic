cmake_minimum_required(VERSION 3.13)
project(open-pic LANGUAGES CXX C)

set(CMAKE_CONFIGURATION_TYPES "Debug;Release;RelWithDebInfo" CACHE STRING "" FORCE)

# 1. GLOBAL SETTINGS
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Mute "unsafe" function warnings in MSVC
if(MSVC)
    add_definitions(-D_CRT_SECURE_NO_WARNINGS)
endif()

# Fetch fmtlib automatically
include(FetchContent)
FetchContent_Declare(
    fmt
    GIT_REPOSITORY https://github.com/fmtlib/fmt.git
    GIT_TAG 10.2.1 
)
FetchContent_MakeAvailable(fmt)

# 2. ADD SUBDIRECTORIES
add_subdirectory(3rdparty/lua-5.4.8)

# 3. DEFINE THE EXECUTABLE
file(GLOB_RECURSE SOURCES "src/*.cpp")
file(GLOB_RECURSE HEADERS "src/*.h")
add_executable(${PROJECT_NAME} ${SOURCES} ${HEADERS})
source_group(TREE "${CMAKE_SOURCE_DIR}/src" FILES ${SOURCES} ${HEADERS})

# 4. PATHS
set(SOL2_INCLUDE_DIR "${CMAKE_SOURCE_DIR}/3rdparty/sol2-3.3.0/include")
set(BOOST_INCLUDE_DIR "${CMAKE_SOURCE_DIR}/3rdparty/Boost/include/boost-1_88")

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
    "${SOL2_INCLUDE_DIR}"
    "${BOOST_INCLUDE_DIR}"
    "${CMAKE_SOURCE_DIR}/3rdparty/lua-5.4.8/src"
)

# 7. LINK LIBRARIES
target_link_libraries(${PROJECT_NAME} PRIVATE 
    liblua
    fmt::fmt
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