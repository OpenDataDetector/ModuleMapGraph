#set(MAKE_SOURCE_DIR /sps/l2it/collard/code/charline)
#set(MAKE_SOURCE_DIR pwd/src)

cmake_minimum_required(VERSION 3.20)

# Project's name

project (GraphCreator
         VERSION 0.1
         LANGUAGES CXX)


cmake_policy(SET CMP0115 NEW)

# Set the output folder where your program will be created
#set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
#set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})
#set(LIBRARY_OUTPUT_PATH ${CMAKE_BINARY_DIR})

set (TORCH_DIR python.env/lib64/python3.9/site-packages/torch/include)
set (TORCH_API_DIR python.env/lib64/python3.9/site-packages/torch/include/torch/csrc/api/include)

# minimal dependency versions. they are defined here in a single place so
# they can be easily upgraded, although they might not be used if the
# dependency is included via `add_subdirectory(...)`.
set (boost_version 1.71)
set (root_version 6.20)

# required packages
# NOTE we use boost::filesystem instead of std::filesystem since the later
#   is not uniformly supported even on compilers that nominally support C++17 

find_package (Boost ${boost_version} REQUIRED CONFIG COMPONENTS filesystem program_options unit_test_framework graph)
include_directories (${Boost_INCLUDE_DIRS})

find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Geom)
find_package(ROOT ${root_version} REQUIRED CONFIG COMPONENTS Core Geom GenVector Hist Tree TreePlayer)

#find_package(Torch REQUIRED)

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
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${TORCH_CXX_FLAGS}")

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/headers/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src/)
include_directories(${TORCH_DIR})
include_directories(${TORCH_API_DIR})

#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/../simula+/)

# removes leading or trailing whitespace
#string (STRIP ${SOURCE_FILES} SOURCE_FILES)
# defines how to build the executable from source files
#add_executable (tracking.exe main.cpp ${SOURCE_FILES})
add_executable (tracking.exe main.cpp)
add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
add_executable (converter.exe utils/root_converter.cpp)

add_library(
GraphCreator SHARED
include/colors.hpp
include/TTree_hits.hpp
#include/array\ hits.hpp
#include/event.hpp
include/hit.hpp
include/hits.hpp
include/TTree_particles.hpp
include/particle.hpp
include/particles.hpp
include/hits_infos.hpp
include/edge.hpp
include/edge_true.hpp
include/vertex.hpp
include/vertex_true.hpp
include/graph_creator.hpp
include/geometric_cuts.hpp
include/module_duet.hpp
include/module_triplet.hpp
include/module_map_triplet.hpp
include/common_options.hpp
src/TTree_hits.cpp
#src/array\ hits.cpp
#src/event.hpp
src/hit.cpp
src/hits.cpp
src/TTree_particles.cpp
src/particle.cpp
src/particles.cpp
src/hits_infos.cpp
src/edge.cpp
src/edge_true.cpp
src/vertex.cpp
src/graph_creator.cpp
src/geometric_cuts.cpp
src/module_duet.cpp
src/module_triplet.cpp
src/module_map_triplet.cpp
src/common_options.cpp
headers/colors
headers/TTree_hits
#headers/array\ hits
headers/hit
headers/hits
headers/TTree_particles
headers/particle
headers/particles
headers/hits_infos
headers/edge
headers/edge_true
headers/graph_creator
headers/geometric_cuts
headers/module_duet
headers/module_triplet
headers/module_map_triplet
headers/common_options
headers/parameters
)

#add_library(
#    Python39 SHARED
#)

# add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../simula+ Simula+)
#add_subdirectory(/sps/l2it/collard/python.env/lib64/python3.9/site-packages/torch/include/torch/csrc/ Python)

target_compile_features (GraphCreator INTERFACE cxx_std_17)
target_compile_options (GraphCreator INTERFACE -O3)
# target_compile_features (MOL++ INTERFACE cxx_std_17)
#set_target_properties(STL++ PROPERTIES LINKER_LANGUAGE CXX)
#   set_target_properties(MOL++ PROPERTIES LINKER_LANGUAGE CXX)
#target_link_libraries(tracking.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(converter.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(tracking.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(ModuleMapCreator.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(GraphBuilder.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(converter.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})

#add_subdirectory (examples/ModuleMap TrackingExamples)

# ==================
# Module Map Library 
# ==================

#execute_process(COMMAND bash root-config --cflags OUTPUT_VARIABLE ROOT_CFLAGS)
#string(STRIP ${ROOT_CFLAGS} ROOT_CFLAGS)
#message(STATUS "Root CXX flags: ${ROOT_CFLAGS}")

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CFLAGS}") #cxx flags needed to be consistent with ROOT cflags
#message(STATUS "Using CXX flags: ${CMAKE_CXX_FLAGS}")

#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/ActsExamples/Io/GraphCreator/)

#add_library(ModuleMap SHARED src/ModuleMap.cpp)

#target_include_directories(
#  ModuleMap
#  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)

#target_link_libraries(ModuleMap PUBLIC ROOT::RIO)
#ROOT_GENERATE_DICTIONARY(ModuleMapDict ModuleMap.hpp LINKDEF include/ActsExamples/Io/GraphCreator/ModuleMapLinkDef.hpp MODULE ModuleMap)

# https://discourse.cmake.org/t/static-and-dynamic-libraries-single-compile/2855/3
#packageProject(
#  NAME ${PROJECT_NAME}
#  VERSION ${PROJECT_VERSION}
#  BINARY_DIR ${PROJECT_BINARY_DIR}
#  INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include
#  INCLUDE_DESTINATION include/${PROJECT_NAME}-${PROJECT_VERSION}
#  DEPENDENCIES ""
#)
