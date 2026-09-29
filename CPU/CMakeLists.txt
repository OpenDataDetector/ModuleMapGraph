message(STATUS "Compile CPU libraries")

# Set this up to propagate options to libraries
add_library(CPU_deps INTERFACE)

target_include_directories(CPU_deps INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>
)

target_compile_options (CPU_deps INTERFACE -O3)
target_compile_features (CPU_deps INTERFACE cxx_std_20)

target_link_libraries(CPU_deps INTERFACE
    ROOT::Core ROOT::Tree
    Boost::program_options
    Boost::regex
)

add_library(
ModuleMapGraphMMG SHARED
include/MMG/colors.hpp
include/MMG/common_options.hpp
include/MMG/string_utils.hpp
src/common_options.cpp
src/string_utils.cpp
include/MMG/colors
include/MMG/common_options
include/MMG/parameters
include/MMG/string_utils
)

if(MMG_WITH_COLLIDERML_IMPORT)
  target_sources(ModuleMapGraphMMG PRIVATE
    include/MMG/TTree_colliderml.hpp
    src/TTree_colliderml.cpp
    include/MMG/TTree_colliderml
  )
  target_compile_definitions(ModuleMapGraphMMG PUBLIC MMG_WITH_COLLIDERML_IMPORT)
  target_link_libraries(ModuleMapGraphMMG PUBLIC Arrow::arrow_shared Parquet::parquet_shared)
endif()

target_link_libraries(ModuleMapGraphMMG PUBLIC CPU_deps)
target_compile_options(ModuleMapGraphMMG PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler -Werror>)
target_compile_options (ModuleMapGraphMMG INTERFACE -O3 -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)
set_target_properties(ModuleMapGraphMMG PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR})

# ============
# Hits Library
# ============

add_library(
ModuleMapGraphHits SHARED
include/MMG/TTree_dump.hpp
include/MMG/TTree_hits.hpp
include/MMG/hit.hpp
include/MMG/hits.hpp
include/MMG/hits_infos.hpp
src/TTree_dump.cpp
src/TTree_hits.cpp
src/hit.cpp
src/hits.cpp
src/hits_infos.cpp
include/MMG/TTree_dump
include/MMG/TTree_hits
include/MMG/hit
include/MMG/hits
include/MMG/hits_infos
)

target_link_libraries(ModuleMapGraphHits PUBLIC CPU_deps)

# =================
# Particles Library
# =================

add_library(
ModuleMapGraphParticles SHARED
include/MMG/TTree_particles.hpp
include/MMG/particle.hpp
include/MMG/particles.hpp
src/TTree_particles.cpp
src/particle.cpp
src/particles.cpp
include/MMG/TTree_particles
include/MMG/particle
include/MMG/particles
)

target_link_libraries(ModuleMapGraphParticles PUBLIC CPU_deps)

# ==================
# Module Map Library
# ==================

add_library(
ModuleMapGraphModuleMap SHARED
include/MMG/module_doublet.hpp
include/MMG/module_triplet.hpp
include/MMG/module_map_triplet.hpp
src/module_doublet.cpp
src/module_triplet.cpp
src/module_map_triplet.cpp
include/MMG/module_doublet
include/MMG/module_triplet
include/MMG/module_map_triplet
)

target_link_libraries(ModuleMapGraphModuleMap PUBLIC CPU_deps)

# =============
# Graph Library
# =============

add_library(
ModuleMapGraphGraph SHARED
include/MMG/edge.hpp
include/MMG/edge_true.hpp
include/MMG/vertex.hpp
include/MMG/vertex_true.hpp
include/MMG/graph.hpp
include/MMG/graph_true.hpp
include/MMG/graph_creator.hpp
include/MMG/geometric_cuts.hpp
include/MMG/strip_hit_pair.hpp
include/MMG/strip_module_DB.hpp
include/MMG/event_id.hpp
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
include/MMG/edge
include/MMG/edge_true
include/MMG/vertex
include/MMG/vertex_true
include/MMG/graph
include/MMG/graph_true
include/MMG/graph_creator
include/MMG/geometric_cuts
include/MMG/strip_hit_pair
include/MMG/strip_module_DB
)

target_link_libraries(ModuleMapGraphGraph PUBLIC CPU_deps)

if(MMG_WITH_NUMPY_EXPORT)
  target_compile_definitions(ModuleMapGraphGraph PUBLIC MMG_WITH_NUMPY_EXPORT)
  target_link_libraries(ModuleMapGraphGraph PUBLIC Boost::python Boost::numpy Python::Python Python::NumPy)
endif()

if(MMG_WITH_PYTORCH_EXPORT)
  target_compile_definitions(ModuleMapGraphGraph PUBLIC MMG_WITH_PYTORCH_EXPORT)
  target_link_libraries(ModuleMapGraphGraph PUBLIC ${TORCH_LIBRARIES})
endif()

# This library allows conveiently adding all the sublibraries as one target
# TODO maybe refactor them into one actual shared library?
add_library(CPU INTERFACE)
target_link_libraries(CPU INTERFACE ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphModuleMap ModuleMapGraphGraph)

# Add an alias target so we can also link to ModuleMapGraph::CPU when using FetchContent
add_library(ModuleMapGraph::CPU ALIAS CPU)

# ===============
# CPU Executables
# ===============

if(MMG_BUILD_EXECUTABLES)
  add_executable (c++.vs.exe utils/c++.vs.cpp)
  add_executable (ModuleMapCreator.exe utils/ModuleMapCreator.cpp)
  add_executable (ModuleMapCreatorDouble.exe utils/ModuleMapCreatorDouble.cpp)
  add_executable (GraphBuilder.exe utils/GraphBuilder.cpp)
  add_executable (converter.exe utils/root_converter.cpp)
  add_executable (ModuleMapFileMerger.exe utils/ModuleMapFileMerger.cpp)
  add_executable (ModuleMapFileMergerDouble.exe utils/ModuleMapFileMergerDouble.cpp)
  add_executable (ModuleMapCyclesCleaner.exe utils/ModuleMapCyclesCleaner.cpp)
  add_executable (ModuleMapRoot2Txt.exe utils/ModuleMapRoot2Txt.cpp)
  add_executable (StripHitPair.exe utils/StripHitPair.cpp)
  if(MMG_WITH_COLLIDERML_IMPORT)
    add_executable (ModuleMapCreatorColliderML.exe utils/ModuleMapCreatorColliderML.cpp)
  endif()

  target_link_libraries (c++.vs.exe)
  target_link_libraries (ModuleMapCreator.exe ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphMMG ModuleMapGraphModuleMap)
  target_link_libraries (ModuleMapCreatorDouble.exe ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphMMG ModuleMapGraphModuleMap)
  target_link_libraries (GraphBuilder.exe ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphMMG ModuleMapGraphGraph)
  target_link_libraries (converter.exe ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphMMG)
  target_link_libraries (ModuleMapFileMerger.exe CPU_deps)
  target_link_libraries (ModuleMapFileMergerDouble.exe CPU_deps)
  target_link_libraries (ModuleMapCyclesCleaner.exe CPU_deps)
  target_link_libraries (ModuleMapRoot2Txt.exe CPU_deps)
  target_link_libraries (StripHitPair.exe ModuleMapGraphHits ModuleMapGraphGraph)
  if(MMG_WITH_COLLIDERML_IMPORT)
    target_link_libraries (ModuleMapCreatorColliderML.exe ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphMMG ModuleMapGraphModuleMap)
  endif()
endif()

# =======
# Install
# =======

add_library(ModuleMapGraphScalarPhysics SHARED utils/triplet_physics_c.cpp)
target_include_directories(ModuleMapGraphScalarPhysics PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(ModuleMapGraphScalarPhysics PRIVATE -O3)

install(
  TARGETS
    CPU CPU_deps ModuleMapGraphMMG ModuleMapGraphHits ModuleMapGraphGraph ModuleMapGraphParticles ModuleMapGraphModuleMap ModuleMapGraphScalarPhysics
  EXPORT ModuleMapGraph
  COMPONENT CPU
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

if(MMG_BUILD_EXECUTABLES)
  install(
    TARGETS
      c++.vs.exe ModuleMapCreator.exe ModuleMapCreatorDouble.exe GraphBuilder.exe StripHitPair.exe converter.exe
      ModuleMapFileMerger.exe ModuleMapFileMergerDouble.exe ModuleMapCyclesCleaner.exe ModuleMapRoot2Txt.exe
    EXPORT ModuleMapGraph
    COMPONENT CPU
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  if(MMG_WITH_COLLIDERML_IMPORT)
    install(
      TARGETS ModuleMapCreatorColliderML.exe
      EXPORT ModuleMapGraph
      COMPONENT CPU
      RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  endif()
endif()
install(
  DIRECTORY include/
  COMPONENT CPU
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(
  DIRECTORY src/
  COMPONENT CPU
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
