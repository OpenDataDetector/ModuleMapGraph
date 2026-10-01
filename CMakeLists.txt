cmake_minimum_required(VERSION 3.25)

# Project's name
project (ModuleMapGraph
         VERSION 1.4.2
         LANGUAGES CXX)

cmake_policy(SET CMP0115 NEW)

# Install project in standard bin/include/lib directories
include(GNUInstallDirs)

# Setup compile options
option(MMG_USE_MPI OFF "Build MPI version")
option(MMG_USE_CUDA OFF "Build CUDA version")
option(MMG_ENABLE_TRIPLET_BENCHMARK "Instrument existing triplet kernel for benchmarking only" OFF)
option(MMG_ENABLE_TIMING OFF "Enable code timing measurements")
option(MMG_ENABLE_DEBUG OFF "Enable code debugging functions")
option(MMG_USE_CUDA_LAUNCH_BOUNDS "Whether to use launch bounds to optimize performance")
option(MMG_WITH_NUMPY_EXPORT ON "Add methods to export to numpy *.npz")
option(MMG_WITH_PYTORCH_EXPORT OFF "Add methods to export to pytorch *.pyg")
option(MMG_BUILD_EXECUTABLES "Build executables (set to OFF for library-only usage)" ON)
option(MMG_WITH_COLLIDERML_IMPORT "Add support for reading ColliderML Parquet files (requires Arrow/Parquet C++)" ON)

# minimal dependency versions. they are defined here in a single place so
# they can be easily upgraded, although they might not be used if the
# dependency is included via `add_subdirectory(...)`.
set (boost_version 1.75)
set (root_version 6.28)

# Set C++ standard
set(CMAKE_CXX_STANDARD 20 CACHE STRING "C++ standard used for compiling")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)


#####################
# Required packages #
#####################

find_package (Boost ${boost_version} REQUIRED CONFIG COMPONENTS program_options unit_test_framework graph regex)
find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Core Geom GenVector Hist Tree TreePlayer)
find_package(Threads)

if(MMG_WITH_NUMPY_EXPORT)
  message(STATUS "Compile with numpy export enabled")
  find_package (Boost ${boost_version} REQUIRED CONFIG COMPONENTS python numpy)
  find_package(Python COMPONENTS Interpreter Development NumPy)
endif()

if(MMG_WITH_PYTORCH_EXPORT)
  message(STATUS "Compile with pytorch export enabled")
  find_package(Torch REQUIRED)
endif()

if(MMG_WITH_COLLIDERML_IMPORT)
  message(STATUS "Compile with ColliderML Parquet import enabled")
  find_package(Arrow REQUIRED CONFIG)
  find_package(Parquet REQUIRED CONFIG)
endif()


#####################
# Setup subprojects #
#####################

add_subdirectory(CPU)

if (${MMG_USE_MPI})
  add_subdirectory(MPI)
endif()

if(${MMG_USE_CUDA})
  enable_language(CUDA)
  add_subdirectory(GPU)
  add_subdirectory(python)
endif()


# ===================
# Handle installation
# ===================

set(CMAKE_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/ModuleMapGraph")

# This file is used in the installation process to find the dependencies
include(CMakePackageConfigHelpers)
configure_package_config_file(
  cmake/ModuleMapGraphConfig.cmake.in
  ${CMAKE_BINARY_DIR}/ModuleMapGraphConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_CMAKEDIR}
  PATH_VARS
    CMAKE_INSTALL_INCLUDEDIR CMAKE_INSTALL_LIBDIR
    CMAKE_INSTALL_BINDIR CMAKE_INSTALL_CMAKEDIR
)

install(
  FILES ${CMAKE_BINARY_DIR}/ModuleMapGraphConfig.cmake
  DESTINATION ${CMAKE_INSTALL_CMAKEDIR}
)

# Finally install the target
install(
  EXPORT ModuleMapGraph
  NAMESPACE ModuleMapGraph::
  FILE ModuleMapGraphConfig-targets.cmake
  DESTINATION ${CMAKE_INSTALL_CMAKEDIR}
)
