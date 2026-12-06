# set minimum cmake version
cmake_minimum_required(VERSION 3.18...3.20)

# project name
project(VeloxChem LANGUAGES CXX)

# do not rebuild if rules (compiler flags) change
set(CMAKE_SKIP_RULE_DEPENDENCY TRUE)

# if CMAKE_BUILD_TYPE undefined, we set it to Release
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release")
endif()

# Options handling utilities
include(CMakeDependentOption)
# Macro for printing an option in a consistent manner
# Written by Lori A. Burns (@loriab) and Ryan M. Richard (@ryanmrichard)
# Syntax: print_option(<option to print> <was specified>)
function(print_option variable default)
  if(NOT DEFINED ${variable} OR "${${variable}}" STREQUAL "")
    message(STATUS "Setting (unspecified) option ${variable}: ${default}")
  else()
    message(STATUS "Setting option ${variable}: ${${variable}}")
  endif()
endfunction()

# Wraps an option with default ON/OFF. Adds nice messaging to option()
# Written by Lori A. Burns (@loriab) and Ryan M. Richard (@ryanmrichard)
# Syntax: option_with_print(<option name> <description> <default value>)
macro(option_with_print variable msge default)
  print_option(${variable} ${default})
  option(${variable} ${msge} ${default})
endmacro()

# Wraps an option with a default other than ON/OFF and prints it
# Written by Lori A. Burns (@loriab) and Ryan M. Richard (@ryanmrichard)
# NOTE
#  1. Can't combine with above b/c CMake handles ON/OFF options specially
#  2. CMake variables are always defined so need to further check for if
#     they are the NULL string. This is also why we need the force
# Syntax: option_with_default(<option name> <description> <default value>)
macro(option_with_default variable msge default)
  print_option(${variable} "${default}")
  if(NOT DEFINED ${variable} OR "${${variable}}" STREQUAL "")
    set(${variable} "${default}" CACHE STRING ${msge} FORCE)
  endif()
endmacro()

# included cmake modules
include(${PROJECT_SOURCE_DIR}/cmake/downloaded/autocmake_default_build_paths.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/downloaded/autocmake_safeguards.cmake)
# OpenMP must be found before the compiler flags are set up: the vector math
# library probe in CXXFlags.cmake links its test program against the
# OpenMP::OpenMP_CXX imported target.
find_package(OpenMP 4.5 REQUIRED COMPONENTS CXX)
include(${PROJECT_SOURCE_DIR}/cmake/compiler_flags/CXXFlags.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/custom/eigen.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/custom/mathlib.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/custom/boostmath.cmake)

# find external dependencies
# Python 3.11+
find_package(Python 3.11 REQUIRED COMPONENTS Interpreter Development)
# pybind11
find_package(pybind11 2.13 CONFIG REQUIRED)
# pybind11 supports Python 3.14 from version 3.0
if(Python_VERSION VERSION_GREATER_EQUAL "3.14" AND pybind11_VERSION VERSION_LESS "3.0")
  message(FATAL_ERROR "Python ${Python_VERSION} requires pybind11 3.0 or higher (found ${pybind11_VERSION})!")
endif()
# Libxc
find_package(Libxc CONFIG REQUIRED COMPONENTS C)
if(Libxc_VERSION VERSION_LESS "7")
  message(FATAL_ERROR "Libxc version must be 7 or higher!")
endif()
get_property(_loc TARGET Libxc::xc PROPERTY LOCATION)
message(STATUS "Found Libxc: ${_loc} (found version \"${Libxc_VERSION}\")") 

# VeloxChem-specific configuration
include(${PROJECT_SOURCE_DIR}/cmake/custom/vlx.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/downloaded/autocmake_save_flags.cmake)
