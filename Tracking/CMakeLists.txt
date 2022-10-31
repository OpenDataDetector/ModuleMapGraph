#set(MAKE_SOURCE_DIR /sps/l2it/collard/code/charline)
#set(MAKE_SOURCE_DIR pwd/src)

cmake_minimum_required(VERSION 3.14)

# Project's name

project (GraphCreation
         VERSION 0.1
         LANGUAGES CXX)

# Set the output folder where your program will be created
#set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
#set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR})
#set(LIBRARY_OUTPUT_PATH ${CMAKE_BINARY_DIR})

# minimal dependency versions. they are defined here in a single place so
# they can be easily upgraded, although they might not be used if the
# dependency is included via `add_subdirectory(...)`.
set(boost_version 1.71)

# required packages
# NOTE we use boost::filesystem instead of std::filesystem since the later
#   is not uniformly supported even on compilers that nominally support C++17 

find_package(Boost ${boost_version} REQUIRED CONFIG COMPONENTS filesystem program_options unit_test_framework graph)
include_directories( ${Boost_INCLUDE_DIRS} )

#add_subdirectory (include)
#add_subdirectory (src)

# =====================
# Graph Creator Library
# =====================

#set(SOURCE_FILES src/common\ options.cpp)
#target_include_directories (run.exe PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
#include_directories(include)

add_executable (tracking.exe main.cpp ${SOURCE_FILES})

add_library(
GraphCreation SHARED
include/common\ options.hpp
include/graph\ creation.hpp
src/common\ options.cpp
src/graph\ creation.cpp
)

target_compile_features (GraphCreation INTERFACE cxx_std_17)
target_link_libraries(tracking.exe GraphCreation ${Boost_LIBRARIES})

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