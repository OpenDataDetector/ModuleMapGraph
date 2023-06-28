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
get_filename_component(EXAMPLE_DIR ${CMAKE_CURRENT_SOURCE_DIR} DIRECTORY)
get_filename_component(PROJECT_SOURCE_DIR ${EXAMPLE_DIR} DIRECTORY)
set(CMAKE_LIBRARY_PATH $PROJECT_SOURCE_DIR)

message(STATUS "project dir: ${PROJECT_SOURCE_DIR}")
message(STATUS "current src dir: ${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "project src dir: ${PROJECT_SOURCE_DIR}")
include_directories(${PROJECT_SOURCE_DIR}/headers/)
#include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/)
include_directories(${PROJECT_SOURCE_DIR}/include/)
include_directories(${PROJECT_SOURCE_DIR}/src/)
message(STATUS "include dir: ${PROJECT_SOURCE_DIR}"/include)

# removes leading or trailing whitespace
#string (STRIP ${SOURCE_FILES} SOURCE_FILES)
# defines how to build the executable from source files
add_executable (tracking.exe main.graph.cpp)
#add_executable (converter.exe ${PROJECT_SOURCE_DIR}/src/root\ converter.cpp)

add_library(
GraphCreator SHARED
${PROJECT_SOURCE_DIR}/include/colors.hpp
${PROJECT_SOURCE_DIR}/include/TTree\ hits.hpp
#include/array\ hits.hpp
#include/event.hpp
${PROJECT_SOURCE_DIR}/include/hit.hpp
${PROJECT_SOURCE_DIR}/include/hits.hpp
${PROJECT_SOURCE_DIR}/include/TTree\ particles
${PROJECT_SOURCE_DIR}/include/particle.hpp
${PROJECT_SOURCE_DIR}/include/particles.hpp
${PROJECT_SOURCE_DIR}/include/hits\ infos.hpp
${PROJECT_SOURCE_DIR}/include/edge.hpp
${PROJECT_SOURCE_DIR}/include/edge\ true.hpp
${PROJECT_SOURCE_DIR}/include/vertex.hpp
${PROJECT_SOURCE_DIR}/include/vertex\ true.hpp
${PROJECT_SOURCE_DIR}/include/graph\ creator.hpp
${PROJECT_SOURCE_DIR}/include/geometric\ cuts.hpp
${PROJECT_SOURCE_DIR}/include/module\ duet.hpp
${PROJECT_SOURCE_DIR}/include/module\ triplet.hpp
${PROJECT_SOURCE_DIR}/include/module\ map\ triplet.hpp
${PROJECT_SOURCE_DIR}/include/common\ options.hpp
${PROJECT_SOURCE_DIR}/src/TTree\ hits.cpp
#src/array\ hits.cpp
#src/event.hpp
${PROJECT_SOURCE_DIR}/src/hit.cpp
${PROJECT_SOURCE_DIR}/src/hits.cpp
${PROJECT_SOURCE_DIR}/src/TTree\ particles
${PROJECT_SOURCE_DIR}/src/particle.cpp
${PROJECT_SOURCE_DIR}/src/particles.cpp
${PROJECT_SOURCE_DIR}/src/hits\ infos.cpp
${PROJECT_SOURCE_DIR}/src/edge.cpp
${PROJECT_SOURCE_DIR}/src/edge\ true.cpp
${PROJECT_SOURCE_DIR}/src/vertex.cpp
${PROJECT_SOURCE_DIR}/src/graph\ creator.cpp
${PROJECT_SOURCE_DIR}/src/geometric\ cuts.cpp
${PROJECT_SOURCE_DIR}/src/module\ duet.cpp
${PROJECT_SOURCE_DIR}/src/module\ triplet.cpp
${PROJECT_SOURCE_DIR}/src/module\ map\ triplet.cpp
${PROJECT_SOURCE_DIR}/src/common\ options.cpp
${PROJECT_SOURCE_DIR}/headers/colors
${PROJECT_SOURCE_DIR}/headers/TTree\ hits
${PROJECT_SOURCE_DIR}/#headers/array\ hits
${PROJECT_SOURCE_DIR}/headers/hit
${PROJECT_SOURCE_DIR}/headers/hits
${PROJECT_SOURCE_DIR}/headers/TTree\ particles
${PROJECT_SOURCE_DIR}/headers/particle
${PROJECT_SOURCE_DIR}/headers/particles
${PROJECT_SOURCE_DIR}/headers/hits\ infos
${PROJECT_SOURCE_DIR}/headers/edge
${PROJECT_SOURCE_DIR}/headers/edge\ true
${PROJECT_SOURCE_DIR}/headers/graph\ creator
${PROJECT_SOURCE_DIR}/headers/geometric\ cuts
${PROJECT_SOURCE_DIR}/headers/module\ duet
${PROJECT_SOURCE_DIR}/headers/module\ triplet
${PROJECT_SOURCE_DIR}/headers/module\ map\ triplet
${PROJECT_SOURCE_DIR}/headers/common\ options
${PROJECT_SOURCE_DIR}/headers/parameters
)

# add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../simula+ Simula+)

target_compile_features (GraphCreator INTERFACE cxx_std_17)
target_compile_options (GraphCreator INTERFACE -O3)
# target_compile_features (MOL++ INTERFACE cxx_std_17)
#set_target_properties(STL++ PROPERTIES LINKER_LANGUAGE CXX)
#   set_target_properties(MOL++ PROPERTIES LINKER_LANGUAGE CXX)
#target_link_libraries(tracking.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(converter.exe GraphCreator STL++ MOL++ ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
target_link_libraries(tracking.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})
#target_link_libraries(converter.exe GraphCreator ${Boost_LIBRARIES} ${ROOT_LIBRARIES})# ${ROOT_EXE_LINKER_FLAGS})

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
