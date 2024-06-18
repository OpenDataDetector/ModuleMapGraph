message ("Compiling MPI libraries")

find_package(MPI REQUIRED)

message(WARNING "Found MPI CXX? ${MPI_CXX_FOUND}")

add_library (
    MPI SHARED
    src/send.cpp
    src/receive.cpp
    headers/send
    headers/receive
)

target_link_libraries(MPI PUBLIC CPU_deps MPI::MPI_CXX)

target_include_directories(MPI PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/headers/)
target_include_directories(MPI PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include/)
target_include_directories(MPI PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/)

add_executable (ModuleMapCreator.mpi.exe utils/ModuleMapCreator.mpi.cpp)
add_executable (ModuleMapScheduler.exe utils/ModuleMapScheduler.cpp)
add_executable (ModuleMapReschedule.exe utils/ModuleMapReschedule.cpp)

target_link_libraries (ModuleMapCreator.mpi.exe Hits Particles GraphCreator ModuleMap MPI CPU_deps MPI::MPI_CXX)
target_link_libraries (ModuleMapScheduler.exe MPI::MPI_CXX CPU_deps)
target_link_libraries (ModuleMapReschedule.exe MPI::MPI_CXX CPU_deps)
