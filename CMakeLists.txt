# Odeysseus-C: A modern C library for solving Ordinary Differential Equations
cmake_minimum_required(VERSION 3.15)
project(odeysseus C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)


# Generate `compile_commands.json` file for IDEs and tools.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Project Options
option(ODEYSSEUS_BUILD_TESTS "Build the tests for the library" ON)
option(ODEYSSEUS_BUILD_EXAMPLES "Build the example programs" ON)

# This creates the 'odeysseus' library target.
add_subdirectory(src)

# Make public headers from 'include' directory available to the project.
include_directories(include)

# Testing (with CTest)
if(ODEYSSEUS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Examples
if(ODEYSSEUS_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()
