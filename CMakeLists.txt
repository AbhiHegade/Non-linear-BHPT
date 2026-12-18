cmake_minimum_required(VERSION 3.16)
project(ResummedBHPT LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(GSL REQUIRED)

add_library(rwz src/Linear_Theory/rwz.cpp src/Linear_Theory/leaver.cpp)
target_link_libraries(rwz PUBLIC GSL::gsl GSL::gslcblas)
target_include_directories(rwz PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)

add_library(sim_params src/IO/sim_params.cpp)
add_executable(linear_qnm Executables/Linear_Theory/main.cpp)
set_target_properties(linear_qnm PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/Executables/Linear_Theory")
target_link_libraries(linear_qnm PRIVATE rwz sim_params)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    foreach(target rwz sim_params linear_qnm)
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endforeach()
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(test_bkg_metric tests/test_bkg_metric.cpp)
    add_test(NAME background_geometry COMMAND test_bkg_metric)
    add_executable(test_linear_theory tests/test_linear_theory.cpp)
    target_link_libraries(test_linear_theory PRIVATE rwz)
    add_test(NAME linear_theory COMMAND test_linear_theory)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/linear_qnm_test")
    configure_file(examples/linear_qnm/sim_params.txt
                   "${CMAKE_CURRENT_BINARY_DIR}/linear_qnm_test/sim_params.txt" COPYONLY)
    add_test(NAME linear_qnm_cli COMMAND linear_qnm "${CMAKE_CURRENT_BINARY_DIR}/linear_qnm_test")
    add_test(NAME linear_qnm_missing_parameters
             COMMAND linear_qnm "${CMAKE_CURRENT_BINARY_DIR}/missing_qnm_directory")
    set_tests_properties(linear_qnm_missing_parameters PROPERTIES WILL_FAIL TRUE)
endif()
