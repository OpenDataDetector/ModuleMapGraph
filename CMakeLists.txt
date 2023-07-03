#set(MAKE_SOURCE_DIR /sps/l2it/collard/code/charline)
#set(MAKE_SOURCE_DIR pwd/src)

cmake_minimum_required(VERSION 3.14)

# Project's name

project (GraphCreator
         VERSION 0.1
         LANGUAGES CXX)

# Set the output folder where your program will be created
#set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
#set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})
#set(LIBRARY_OUTPUT_PATH ${CMAKE_BINARY_DIR})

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

# Set the output folder where your program will be created
set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/build/bin)
set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})
set(LIBRARY_OUTPUT_PATH ${CMAKE_SOURCE_DIR}/build/lib)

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

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/headers/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src/)
#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/../simula+/)

# removes leading or trailing whitespace
#string (STRIP ${SOURCE_FILES} SOURCE_FILES)
# defines how to build the executable from source files
#add_executable (tracking.exe main.cpp ${SOURCE_FILES})
#add_executable (tracking.exe main.cpp)
add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
add_executable (converter.exe utils/root\ converter.cpp)

add_library(
GraphCreator SHARED
include/colors.hpp
include/TTree\ hits.hpp
#include/array\ hits.hpp
#include/event.hpp
include/hit.hpp
include/hits.hpp
include/TTree\ particles
include/particle.hpp
include/particles.hpp
include/hits\ infos.hpp
include/edge.hpp
include/edge\ true.hpp
include/vertex.hpp
include/vertex\ true.hpp
include/graph\ creator.hpp
include/geometric\ cuts.hpp
include/module\ duet.hpp
include/module\ triplet.hpp
include/module\ map\ triplet.hpp
include/common\ options.hpp
src/TTree\ hits.cpp
#src/array\ hits.cpp
#src/event.hpp
src/hit.cpp
src/hits.cpp
src/TTree\ particles
src/particle.cpp
src/particles.cpp
src/hits\ infos.cpp
src/edge.cpp
src/edge\ true.cpp
src/vertex.cpp
src/graph\ creator.cpp
src/geometric\ cuts.cpp
src/module\ duet.cpp
src/module\ triplet.cpp
src/module\ map\ triplet.cpp
src/common\ options.cpp
headers/colors
headers/TTree\ hits
#headers/array\ hits
headers/hit
headers/hits
headers/TTree\ particles
headers/particle
headers/particles
headers/hits\ infos
headers/edge
headers/edge\ true
headers/graph\ creator
headers/geometric\ cuts
headers/module\ duet
headers/module\ triplet
headers/module\ map\ triplet
headers/common\ options
headers/parameters
)

# add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../simula+ Simula+)

target_compile_features (GraphCreator INTERFACE cxx_std_17)
target_compile_options (GraphCreator INTERFACE -O3)
# target_compile_features (MOL++ INTERFACE cxx_std_17)
#set_target_properties(STL++ PROPERTIES LINKER_LANGUAGE CXX)
#   set_target_properties(MOL++ PROPERTIES LINKER_LANGUAGE CXX)
#target_link_libraries(tracking.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(converter.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(tracking.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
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
