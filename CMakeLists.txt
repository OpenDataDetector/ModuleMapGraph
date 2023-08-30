#set(MAKE_SOURCE_DIR /sps/l2it/collard/code/charline)
#set(MAKE_SOURCE_DIR pwd/src)

cmake_minimum_required(VERSION 3.20)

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
set (boost_version 1.79)
set (root_version 6.28)
#set(CMAKE_CUDA_ARCHITECTURES 75)

# required packages
# NOTE we use boost::filesystem instead of std::filesystem since the later
#   is not uniformly supported even on compilers that nominally support C++17 

find_package (Boost ${boost_version} REQUIRED CONFIG COMPONENTS filesystem program_options unit_test_framework graph python numpy)
include_directories (${Boost_INCLUDE_DIRS})# {/cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/cmake/boost_numpy-1.81.0/})

find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Geom)
find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Core Geom GenVector Hist Tree TreePlayer)
include_directories (${ROOT_INCLUDE_DIRS})

find_package(Threads)
find_package(PythonLibs REQUIRED)
include_directories(${PYTHON_INCLUDE_DIRS})

#set(CMAKE_PREFIX_PATH "python.env/lib64/python3.9/site-packages/torch/share/cmake/Torch") /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/python3.9/site-packages/torch
set (TORCH_DIR /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/python3.9/site-packages/torch/include)
set (TORCH_API_DIR /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/python3.9/site-packages/torch/include/torch/csrc/api/include)
#set (TORCH_DIR /sps/l2it/collard/Tracking/libtorch/lib/python3.9/site-packages/torch/include)
#set (TORCH_API_DIR /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/python3.9/site-packages/torch/include/torch/csrc/api/include) 
include_directories(${TORCH_DIR})
include_directories(${TORCH_API_DIR})
find_package(Torch REQUIRED)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${TORCH_CXX_FLAGS}")
#set (CMAKE_PREFIX_PATH "/cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc11-opt/lib/python3.9/site-packages/torch")

# Set the output folder where your program will be created
set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/build/bin)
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

# removes leading or trailing whitespace
#string (STRIP ${SOURCE_FILES} SOURCE_FILES)
# defines how to build the executable from source files
#add_executable (tracking.exe main.cpp ${SOURCE_FILES})
#add_executable (tracking.exe main.cpp)
<<<<<<< HEAD
#add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
#add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
#dd_executable (converter.exe utils/root_converter.cpp)
=======
add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
add_executable (converter.exe utils/root_converter.cpp)
>>>>>>> master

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

target_compile_features (GraphCreator INTERFACE cxx_std_17)
target_compile_options (GraphCreator INTERFACE -O3 -D_GLIBCXX_USE_CXX11_ABI=1)#// -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)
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

target_compile_options (Hits INTERFACE -O3)
target_compile_features (Hits INTERFACE cxx_std_17)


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
include/module_duet.hpp
include/module_triplet.hpp
include/module_map_triplet.hpp
src/module_duet.cpp
src/module_triplet.cpp
src/module_map_triplet.cpp
headers/module_duet
headers/module_triplet
headers/module_map_triplet
)

target_compile_options (ModuleMap INTERFACE -O3)
target_compile_features (ModuleMap INTERFACE cxx_std_17)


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
src/edge.cpp
src/edge_true.cpp
src/vertex.cpp
src/graph.cpp
src/graph_true.cpp
src/graph_creator.cpp
src/geometric_cuts.cpp
headers/edge
headers/edge_true
headers/vertex
headers/vertex_true
headers/graph
headers/graph_true
headers/graph_creator
headers/geometric_cuts
)

target_compile_options (Graph INTERFACE -O3)
target_compile_features (Graph INTERFACE cxx_std_17)


<<<<<<< HEAD
# ===========
# Executables
# ===========
=======
target_compile_features (GraphCreator INTERFACE cxx_std_17)
#target_compile_options (GraphCreator INTERFACE -O3 -I libtorch/include -I libtorch/include/torch/csrc/api/include -D_GLIBCXX_USE_CXX11_ABI=1 -std=gnu++11 -L./libtorch/lib/ -ltorch -ltorch_cpu -lc10)
target_compile_options (GraphCreator INTERFACE -O3)#// -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)
#target_compile_features (MOL++ INTERFACE cxx_std_17)
#set_target_properties(STL++ PROPERTIES LINKER_LANGUAGE CXX)
#   set_target_properties(MOL++ PROPERTIES LINKER_LANGUAGE CXX)
#target_link_libraries(tracking.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(converter.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#//target_link_libraries(tracking.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(tracking.exe Boost::program_options)
#target_link_libraries(tracking.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(tracking.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(ModuleMapCreator.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(GraphBuilder.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(converter.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})

#add_subdirectory (examples/ModuleMap TrackingExamples)
>>>>>>> master

add_executable (tracking.exe main.cpp)
add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
add_executable (converter.exe utils/root_converter.cpp)

target_link_libraries (tracking.exe Hits Particles GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries (ModuleMapCreator.exe Hits Particles GraphCreator ModuleMap ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries (GraphBuilder.exe Hits Particles GraphCreator Graph ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries (converter.exe Hits Particles GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES} ${PYTHON_LIBRARIES} ${TORCH_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})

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