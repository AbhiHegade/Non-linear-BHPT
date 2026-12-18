cmake_minimum_required(VERSION 3.19)

project(ResummedBHPT LANGUAGES CXX)

# ==========================================================================
# General configuration
# ==========================================================================

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default to Release unless a build type was explicitly supplied.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set_property(
    CACHE CMAKE_BUILD_TYPE
    PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel
)

set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

option(
    ENABLE_NATIVE_OPTIMIZATION
    "Enable architecture-specific optimization with -march=native"
    ON
)

# ==========================================================================
# Compiler warnings and optimization
# ==========================================================================

if(MSVC)
    add_compile_options(/W4)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)

    if(ENABLE_NATIVE_OPTIMIZATION)
        include(CheckCXXCompilerFlag)
        check_cxx_compiler_flag("-march=native" CXX_SUPPORTS_MARCH_NATIVE)
        if(CXX_SUPPORTS_MARCH_NATIVE)
            add_compile_options(
                $<$<CONFIG:Release>:-march=native>
                $<$<CONFIG:RelWithDebInfo>:-march=native>
            )
        else()
            message(STATUS "Compiler does not support -march=native; using default architecture")
        endif()
    endif()
endif()

# ==========================================================================
# Shared sources
# ==========================================================================

# The background library currently uses only the C++ standard library.
set(BACKGROUND_METRIC_SRCS
    src/Background_Metric/schwarzschild_hyperboloidal.cpp
)

set(BACKGROUND_METRIC_HEADERS
    src/Background_Metric/bkg_metric.hpp
    src/Background_Metric/schwarzschild_hyperboloidal.hpp
    src/Basic_Structs/tensors.hpp
    src/Geometry_Operations/geometry.hpp
)

# ==========================================================================
# Background geometry library
# ==========================================================================

add_library(
    background_metric
    ${BACKGROUND_METRIC_SRCS}
    ${BACKGROUND_METRIC_HEADERS}
)

target_include_directories(
    background_metric
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}/src/Background_Metric
        ${CMAKE_CURRENT_SOURCE_DIR}/src/Basic_Structs
        ${CMAKE_CURRENT_SOURCE_DIR}/src/Geometry_Operations
)

# ==========================================================================
# Background geometry test
# ==========================================================================

include(CTest)

if(BUILD_TESTING)
    add_executable(
        test_bkg_metric
        tests/test_bkg_metric.cpp
    )

    target_link_libraries(
        test_bkg_metric
        PRIVATE
            background_metric
    )

    add_test(NAME background_geometry COMMAND test_bkg_metric)
endif()

# ==========================================================================
# Summary
# ==========================================================================

message(STATUS "C++ compiler: ${CMAKE_CXX_COMPILER}")
message(STATUS "C++ standard: ${CMAKE_CXX_STANDARD}")
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Library: background_metric")
message(STATUS "Background test enabled: ${BUILD_TESTING}")
