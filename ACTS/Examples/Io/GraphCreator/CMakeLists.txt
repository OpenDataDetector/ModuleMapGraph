# ==================
# Module Map Library 
# ==================

execute_process(COMMAND bash root-config --cflags OUTPUT_VARIABLE ROOT_CFLAGS)
string(STRIP ${ROOT_CFLAGS} ROOT_CFLAGS)
message(STATUS "Root CXX flags: ${ROOT_CFLAGS}")

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CFLAGS}") #cxx flags needed to be consistent with ROOT cflags
message(STATUS "Using CXX flags: ${CMAKE_CXX_FLAGS}")

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/ActsExamples/Io/GraphCreator/)

add_library(ModuleMap SHARED src/ModuleMap.cpp)

target_include_directories(
  ModuleMap
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)

target_link_libraries(ModuleMap PUBLIC ROOT::RIO)
ROOT_GENERATE_DICTIONARY(ModuleMapDict ModuleMap.hpp LINKDEF include/ActsExamples/Io/GraphCreator/ModuleMapLinkDef.hpp MODULE ModuleMap)

# =======================
# Module Map Util Library 
# =======================
add_library(ModuleMapUtil SHARED src/ModuleMapUtil.cpp)
target_include_directories(
  ModuleMapUtil
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_link_libraries(ModuleMapUtil PUBLIC ModuleMap)


# ==================
# Module Map Triplet Library 
# ==================

execute_process(COMMAND bash root-config --cflags OUTPUT_VARIABLE ROOT_CFLAGS)
string(STRIP ${ROOT_CFLAGS} ROOT_CFLAGS)
message(STATUS "Root CXX flags: ${ROOT_CFLAGS}")

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${ROOT_CFLAGS}") #cxx flags needed to be consistent with ROOT cflags
message(STATUS "Using CXX flags: ${CMAKE_CXX_FLAGS}")

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include/ActsExamples/Io/GraphCreator/)

add_library(ModuleMapTriplet SHARED src/ModuleMapTriplet.cpp)

target_include_directories(
  ModuleMapTriplet
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)

target_link_libraries(ModuleMapTriplet PUBLIC ROOT::RIO ROOT::Hist
PRIVATE
    ActsExamplesIoCsv
    ActsCore ActsPluginDigitization
    ActsExamplesFramework)
ROOT_GENERATE_DICTIONARY(ModuleMapDictTriplet ModuleMapTriplet.hpp LINKDEF include/ActsExamples/Io/GraphCreator/ModuleMapTripletDef.hpp MODULE ModuleMapTriplet)


# =====================
# Graph Creator Library
# =====================

add_library(
  ActsExamplesIoGraphCreator SHARED
  src/ModuleMapCreatorWriter.cpp
  src/GraphCreatorWriter.cpp
  src/GraphCreationOptions.cpp
  src/RootReader.cpp 
  src/ModuleMapCreatorWriter_athenaDataCsv.cpp
  src/GraphCreatorWriter_athenaDataCsv.cpp
  src/EfficiencyMM.cpp
  src/EdgeFeatureUtil.cpp
  src/GraphCreationUtil.cpp
  src/EDAgraph.cpp
  src/AnalysePredictedTrack.cpp
  src/GraphCreatorWriterModuleTriplet.cpp
  src/ModuleMapTripletCreatorWriter.cpp
  src/EfficiencyMMTriplet.cpp
  src/GraphsReader.cpp
  src/PerEdgePerformances.cpp
  src/ClassificationCutStudy.cpp
  src/graphEfficiency.cpp
  )
  #src/GraphCreatorWriterTFinference.cpp)
  

# add debug/test flag in GNN codes
option(TEST_GRAPH "test" OFF)
if (TEST_GRAPH)
  add_definitions(-DGRAPH)
endif()


target_include_directories(
  ActsExamplesIoGraphCreator
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
  
target_link_libraries(
  ActsExamplesIoGraphCreator
  PRIVATE
    ActsExamplesIoCsv
    ActsCore ActsPluginDigitization
    ActsExamplesFramework ${PYTHON_LIBRARIES}
    Threads::Threads Boost::program_options dfelibs
    Boost::graph
    ModuleMap
    ModuleMapTriplet 
)
  #PUBLIC
    #tensorflow_cc
    #tensorflow_framework)    

target_include_directories(ActsExamplesIoGraphCreator PRIVATE ${PYTHON_INCLUDE_DIRS})

install(
  TARGETS ActsExamplesIoGraphCreator
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
