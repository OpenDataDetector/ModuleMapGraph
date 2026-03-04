message (STATUS "Compiling MPI libraries")

find_package(MPI REQUIRED)

add_library (
    ModuleMapGraphMPI SHARED
    src/send.cpp
    src/receive.cpp
    include/MMG/send
    include/MMG/receive
)

target_link_libraries(ModuleMapGraphMPI PUBLIC CPU_deps MPI::MPI_CXX)

target_include_directories(ModuleMapGraphMPI PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>
)


if(MMG_BUILD_EXECUTABLES)
  add_executable (ModuleMapCreator.mpi.exe utils/ModuleMapCreator.mpi.cpp)
  add_executable (ModuleMapScheduler.exe utils/ModuleMapScheduler.cpp)
  add_executable (ModuleMapReschedule.exe utils/ModuleMapReschedule.cpp)

  #target_link_libraries (ModuleMapCreator.mpi.exe ModuleMapGraphHits ModuleMapGraphParticles GraphCreator ModuleMapGraphModuleMap ModuleMapGraphMPI CPU_deps MPI::MPI_CXX)
  target_link_libraries (ModuleMapCreator.mpi.exe ModuleMapGraphHits ModuleMapGraphParticles ModuleMapGraphModuleMap ModuleMapGraphMMG ModuleMapGraphMPI CPU_deps MPI::MPI_CXX)
  target_link_libraries (ModuleMapScheduler.exe MPI::MPI_CXX CPU_deps)
  target_link_libraries (ModuleMapReschedule.exe MPI::MPI_CXX CPU_deps)
endif()


### Install
install(
  TARGETS ModuleMapGraphMPI
  EXPORT ModuleMapGraph
  COMPONENT MPI
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)

if(MMG_BUILD_EXECUTABLES)
  install(
    TARGETS ModuleMapCreator.mpi.exe ModuleMapScheduler.exe ModuleMapReschedule.exe
    EXPORT ModuleMapGraph
    COMPONENT MPI
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  )
endif()
install(
  DIRECTORY include/
  COMPONENT MPI
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
