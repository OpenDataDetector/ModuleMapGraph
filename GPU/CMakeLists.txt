message (STATUS "Compiling CUDA libraries")

# TODO workaround since passing this via target_compile_options did not work
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --extended-lambda")

#enable_language(CUDA)

add_library (
    GraphBuilder SHARED
    include/graph_creator.cuh
    src/graph_creator.cu
    headers/CUDA_graph_creator
)

# Add an alias target so we can also link to ModuleMapGraph::CPU when using FetchContent
add_library(ModuleMapGraph::GraphBuilder ALIAS GraphBuilder)

# TODO change infrastructure such that we can install in subdirectories of include
target_include_directories(GraphBuilder PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/headers>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(GraphBuilder CPU_deps)

target_compile_options (GraphBuilder INTERFACE -O3)
target_compile_features (GraphBuilder INTERFACE cxx_std_17)
set_target_properties(GraphBuilder PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

if(USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (GraphBuilder PUBLIC USE_CUDA_LAUNCH_BOUNDS)
endif()

if(WITH_NUMPY_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_NUMPY_EXPORT)
  target_link_libraries(Graph PUBLIC Boost::python Boost::numpy Python::Python Python::NumPy)
endif()

if(WITH_PYTORCH_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_PYTORCH_EXPORT)
  target_link_libraries(Graph PUBLIC ${TORCH_LIBRARIES})
endif()

add_executable (GraphBuilder.cu.exe utils/GraphBuilder.cu)

target_link_libraries (GraphBuilder.cu.exe Hits GraphBuilder)

### Install
install(
  TARGETS GraphBuilder GraphBuilder.cu.exe
  EXPORT ModuleMapGraph
  COMPONENT GraphBuilder
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(
  DIRECTORY include/
  COMPONENT GraphBuilder
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
install(
  DIRECTORY headers/
  COMPONENT GraphBuilder
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(
  DIRECTORY src/
  COMPONENT GraphBuilder
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
