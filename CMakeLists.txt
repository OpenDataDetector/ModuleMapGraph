#set(MAKE_SOURCE_DIR /sps/l2it/collard/code/charline)
#set(MAKE_SOURCE_DIR pwd/src)

cmake_minimum_required(VERSION 3.25)
set (compiler ${CMAKE_CXX_COMPILER})
message ("Using compiler: " ${compiler})
# Project's name

project (GraphCreator
         VERSION 0.2
         LANGUAGES CXX)

cmake_policy(SET CMP0115 NEW)
#cmake_policy(SET CMP0144 NEW)

# Set the output folder where your program will be created
#set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
#set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})
#set(LIBRARY_OUTPUT_PATH ${CMAKE_BINARY_DIR})

# minimal dependency versions. they are defined here in a single place so
# they can be easily upgraded, although they might not be used if the
# dependency is included via `add_subdirectory(...)`.
#set (boost_version 1.79)
set (boost_version 1.82)
#set (boost_version 1.84)
set (root_version 6.28)
#set(CMAKE_CUDA_ARCHITECTURES 75)

# define if compiler is mpic++ to build parallel libraries
set(CPU OFF)
if ("${compiler}" STREQUAL "g++")
  message("compiling libraries with g++")
  set(CPU ON)
  set(vs g++)
  project (LANGUAGES CXX)
endif()

if ("${compiler}" STREQUAL "icpc")
    message("compiling libraries with intel")
    set(CPU ON)
    set(vs intel)
endif()

set(MPI OFF)
if ("${compiler}" STREQUAL "mpic++")
    message("compiling parallel libraries")
    set(CPU ON)
    set(MPI ON)
    set(vs mpi)
endif()

set(NVCC OFF)
if ("${compiler}" STREQUAL "nvcc")
    message("compiling libraries with nvcc")
    set(NVCC ON)
    set(vs nvcc)
    find_package (CUDA REQUIRED)
    enable_language(CUDA)
    include_directories( ${CUDA_INCLUDE_DIRS} )
#    set ( CXX_SUPPORTS_FPIC false)
endif()

set(NVC++ OFF)
if ("${compiler}" STREQUAL "nvc++")
    message("compiling libraries with nvc++")
    set(NVC++ ON)
    set(vs nvc++)
    find_package (CUDA REQUIRED)
    enable_language(CUDA)
    include_directories( ${CUDA_INCLUDE_DIRS} )
endif()

set(CMAKE_CXX_STANDARD 17)
# required packages
# NOTE we use boost::filesystem instead of std::filesystem since the later
#   is not uniformly supported even on compilers that nominally support C++17 

if (${NVCC})
  find_package (Boost ${boost_version} REQUIRED CONFIG COMPONENTS filesystem program_options unit_test_framework graph python)
else()
  find_package (Boost ${boost_version} REQUIRED CONFIG COMPONENTS filesystem program_options unit_test_framework graph python numpy)
endif()

include_directories (${Boost_INCLUDE_DIRS})

find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Geom)
find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Core Geom GenVector Hist Tree TreePlayer)
include_directories (${ROOT_INCLUDE_DIRS})
find_package(Threads)
find_package(PythonLibs REQUIRED)
include_directories(${PYTHON_INCLUDE_DIRS})

message(CMakePrefixPath ${CMAKE_PREFIX_PATH})
set (TORCH_DIR ${CMAKE_PREFIX_PATH}/torch/include)
message(TorchAPI ${CMAKE_PREFIX_PATH}/torch/include/torch/csrc/api/include)
set (TORCH_API_DIR ${CMAKE_PREFIX_PATH}/torch/include/torch/csrc/api/include)
include_directories(${TORCH_DIR})
include_directories(${TORCH_API_DIR})
if (${CPU})
  find_package(Torch REQUIRED)
endif()
add_compile_options(-std=c++17)

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${TORCH_CXX_FLAGS}")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++17")
#set (CMAKE_PREFIX_PATH "/cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/python3.9/site-packages/torch")

# Set the output folder where your program will be created
set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/build/${vs}/bin)
set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})

#add_subdirectory (include)
#add_subdirectory (src)

# =====================
# Graph Creator Library
# =====================

#set(SOURCE_FILES src/common\ options.cpp)
#target_include_directories (run.exe PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
#include_directories(include)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17 CACHE STRING "C++ standard used for compiling")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CFLAGS} ${Boost_CFLAGS} ${TORCH_CXX_FLAGS}")

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/headers/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src/)

#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/../simula+/)

add_library(
GraphCreator SHARED
include/colors.hpp
include/common_options.hpp
src/common_options.cpp
headers/colors
headers/common_options
headers/parameters
)

# add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../simula+ Simula+)
#add_subdirectory(/sps/l2it/collard/python.env/lib64/python3.9/site-packages/torch/include/torch/csrc/ Python)

#target_compile_features (MOL++ INTERFACE cxx_std_17)
#set_target_properties(STL++ PROPERTIES LINKER_LANGUAGE CXX)
#   set_target_properties(MOL++ PROPERTIES LINKER_LANGUAGE CXX)

# ============
# Hits Library
# ============

add_library(
Hits SHARED
include/TTree_hits.hpp
include/hit.hpp
include/hits.hpp
include/hits_infos.hpp
src/TTree_hits.cpp
src/hit.cpp
src/hits.cpp
src/hits_infos.cpp
headers/TTree_hits
headers/hit
headers/hits
headers/hits_infos
)

# =================
# Particles Library
# =================

add_library(
Particles SHARED
include/TTree_particles.hpp
include/particle.hpp
include/particles.hpp
src/TTree_particles.cpp
src/particle.cpp
src/particles.cpp
headers/TTree_particles
headers/particle
headers/particles
)

# ==================
# Module Map Library 
# ==================

add_library(
ModuleMap SHARED
include/module_doublet.hpp
include/module_triplet.hpp
include/module_map_triplet.hpp
src/module_doublet.cpp
src/module_triplet.cpp
src/module_map_triplet.cpp
headers/module_doublet
headers/module_triplet
headers/module_map_triplet
)

# =============
# Graph Library
# =============

add_library(
Graph SHARED
include/edge.hpp
include/edge_true.hpp
include/vertex.hpp
include/vertex_true.hpp
include/graph.hpp
include/graph_true.hpp
include/graph_creator.hpp
include/geometric_cuts.hpp
include/strip_hit_pair.hpp
include/strip_module_DB.hpp
include/event_id.hpp
src/edge.cpp
src/edge_true.cpp
src/vertex.cpp
src/graph.cpp
src/graph_true.cpp
src/graph_creator.cpp
src/geometric_cuts.cpp
src/strip_hit_pair.cpp
src/strip_module_DB.cpp
src/event_id.cpp
headers/edge
headers/edge_true
headers/vertex
headers/vertex_true
headers/graph
headers/graph_true
headers/graph_creator
headers/geometric_cuts
headers/strip_hit_pair
headers/strip_module_DB
)

# ===========
# GPU Library
# ===========

#add_library(
#GPU SHARED
#GPU/src/cuda_kernels.cu
#)

# ===============
# CPU Executables
# ===============
target_compile_options(GraphCreator PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler -Werror>)

if (${CPU})
  target_compile_features (GraphCreator INTERFACE cxx_std_17)
  target_compile_options (GraphCreator INTERFACE -O3 -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)
  target_compile_options (Hits INTERFACE -O3)
  target_compile_features (Hits INTERFACE cxx_std_17)
  target_compile_options (Particles INTERFACE -O3)
  target_compile_features (Particles INTERFACE cxx_std_17)
  target_compile_options (ModuleMap INTERFACE -O3)
  target_compile_features (ModuleMap INTERFACE cxx_std_17)
  target_compile_options (Graph INTERFACE -O3)
  target_compile_features (Graph INTERFACE cxx_std_17)
  
  #target_compile_options (GraphCreator INTERFACE -O3 -I libtorch/include -I libtorch/include/torch/csrc/api/include -D_GLIBCXX_USE_CXX11_ABI=1 -std=gnu++11 -L./libtorch/lib/ -ltorch -ltorch_cpu -lc10)
  #target_compile_features (MOL++ INTERFACE cxx_std_17)
  #set_target_properties(STL++ PROPERTIES LINKER_LANGUAGE CXX)
  #   set_target_properties(MOL++ PROPERTIES LINKER_LANGUAGE CXX)

  # removes leading or trailing whitespace
  #string (STRIP ${SOURCE_FILES} SOURCE_FILES)
  # defines how to build the executable from source files

  #add_executable (tracking.exe main.cpp)
  add_executable (c++.vs.exe utils/c++.vs.cpp)
  add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
  add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
  add_executable (converter.exe utils/root_converter.cpp)
  add_executable (ModuleMapFileMerger.exe utils/ModuleMapFileMerger.cpp)
  add_executable (ModuleMapCyclesCleaner.exe utils/ModuleMapCyclesCleaner.cpp)
  add_executable (ModuleMapRoot2Txt.exe utils/ModuleMapRoot2Txt.cpp)
  message(Boost libraries ${Boost_LIBRARIES})

  #target_link_libraries (tracking.exe Hits Particles GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
  target_link_libraries (c++.vs.exe)
  target_link_libraries (ModuleMapCreator.exe Hits Particles GraphCreator ModuleMap ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
  target_link_libraries (GraphBuilder.exe Hits Particles GraphCreator Graph ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
  target_link_libraries (converter.exe Hits Particles GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
  target_link_libraries (ModuleMapFileMerger.exe ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})
  target_link_libraries (ModuleMapCyclesCleaner.exe ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES})
  target_link_libraries (ModuleMapRoot2Txt.exe ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES})

  # target source files are added separately
endif()

# =============
# MPI libraries
# =============

if (${MPI})
    message ("Compiling MPI libraries")
    include_directories(${CMAKE_CURRENT_SOURCE_DIR}/MPI/headers/)
    include_directories(${CMAKE_CURRENT_SOURCE_DIR}/MPI/include/)
    include_directories(${CMAKE_CURRENT_SOURCE_DIR}/MPI/src/)

    add_library (
        MPI SHARED
        MPI/src/send.cpp
        MPI/src/receive.cpp
        MPI/headers/send
        MPI/headers/receive
    )
    add_executable (ModuleMapCreator.mpi.exe MPI/utils/ModuleMapCreator.mpi.cpp)
    add_executable (ModuleMapScheduler.exe MPI/utils/ModuleMapScheduler.cpp)
    add_executable (ModuleMapReschedule.exe MPI/utils/ModuleMapReschedule.cpp)
    target_link_libraries (ModuleMapCreator.mpi.exe Hits Particles GraphCreator ModuleMap MPI ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
    target_link_libraries (ModuleMapScheduler.exe ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})
    target_link_libraries (ModuleMapReschedule.exe ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})
    endif()

# =============
# GPU Libraries
# =============

if (${NVC++})
  add_library (
    GPU SHARED
    GPU/include/graph_creator.cuh
    GPU/src/graph_creator.cu
    GPU/headers/CUDA_graph_creator
  )

##  set_property(TARGET GraphCreator PROPERTY CUDA_ARCHITECTURES native)
  target_compile_features (GraphCreator INTERFACE cxx_std_17)
  target_compile_options (GraphCreator INTERFACE -O3 -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)
  target_compile_options (GPU INTERFACE -O3)
  target_compile_features (GPU INTERFACE cxx_std_17)
  message ("Compiling NVC++ libraries")
##  message("mytarget_LINK_OPTIONS: ${CMAKE_LINK_OPTIONS}")
  include_directories(${CMAKE_CURRENT_SOURCE_DIR}/GPU/headers/)
  include_directories(${CMAKE_CURRENT_SOURCE_DIR}/GPU/include/)
  include_directories(${CMAKE_CURRENT_SOURCE_DIR}/GPU/src/)

  target_compile_options (GraphCreator INTERFACE -std=c++17 -lstdc++fs -O3 -allow-unsupported-compiler -lCore -lTree -lRIO -Xlinker -MMD --cudart shared)#// -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)
#  set_target_properties(GraphCreator PROPERTIES CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
  #set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -Wl,--no-as-needed")
    #  string (REPLACE "-Wl" " " CMAKE_CXX_LINK_FLAGS ${CMAKE_CXX_LINK_FLAGS})
    #  set_target_properties (GraphCreator PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
#  set_property(TARGET GraphCreator APPEND PROPERTY INTERFACE_POSITION_INDEPENDENT_CODE "ON" LINKER_LANGUAGE "GCC")
#  SET_TARGET_PROPERTIES (GraphCreator PROPERTIES CUDA_SEPARABLE_COMPILATION ON LINKER_LANGUAGE "GCC")
  #  set_target_properties (GraphBuilder.cu.exe PROPERTIES LINKER_LANGUAGE ${CUDA_C_OR_CXX})
  #  set_target_properties (GraphBuilder.cu.exe PROPERTIES LINKER_LANGUAGE ${CUDA_C_OR_CXX})

  add_executable (GraphBuilder.cu.exe GPU/utils/GraphBuilder.cu)
#  target_link_options (GraphBuilder.cu.exe PRIVATE "LINKER:Xcompile")

  #  set_property (TARGET GraphBuilder.cu.exe PROPERTY CUDA_SEPARABLE_COMPILATION ON)
  #  target_link_libraries (GraphBuilder.cu.exe Hits Particles GraphCreator Graph NVCC ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
  target_link_libraries (GraphBuilder.cu.exe Hits GraphCreator GPU ${CUDA_LIBRARIES} ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${TBB_LIBRARY} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
endif()

  #execute_process(COMMAND bash root-config --cflags OUTPUT_VARIABLE ROOT_CFLAGS)
#string(STRIP ${ROOT_CFLAGS} ROOT_CFLAGS)
#message(STATUS "Root CXX flags: ${ROOT_CFLAGS}")

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CFLAGS}") #cxx flags needed to be consistent with ROOT cflags
#message(STATUS "Using CXX flags: ${CMAKE_CXX_FLAGS}")

#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/ActsExamples/Io/GraphCreator/)

#add_library(ModuleMap ${TYPE} src/ModuleMap.cpp)

#target_include_directories(
#  ModuleMap
#  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRE

#execute_process(COMMAND bash root-config --cflags OUTPUT_VARIABLE ROOT_CFLAGS)
#string(STRIP ${ROOT_CFLAGS} ROOT_CFLAGS)
#message(STATUS "Root CXX flags: ${ROOT_CFLAGS}")

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CFLAGS}") #cxx flags needed to be consistent with ROOT cflags
#message(STATUS "Using CXX flags: ${CMAKE_CXX_FLAGS}")

#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/ActsExamples/Io/GraphCreator/)

#add_library(ModuleMap SHARED src/ModuleMap.cpp)

#target_include_directories(
#  ModuleMap
#  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRE