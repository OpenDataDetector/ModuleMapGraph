message (STATUS "Compiling CUDA libraries")

# TODO workaround since passing this via target_compile_options did not work
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --extended-lambda")

enable_language(CUDA)

add_library (
    GPU SHARED
    include/graph_creator.cuh
    src/graph_creator.cu
    headers/CUDA_graph_creator
)

# Add an alias target so we can also link to ModuleMapGraph::CPU when using FetchContent
add_library(ModuleMapGraph::GPU ALIAS GPU)

# TODO change infrastructure such that we can install in subdirectories of include
target_include_directories(GPU PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/headers>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(GPU CPU_deps)

target_compile_options (GPU INTERFACE -O3)
target_compile_features (GPU INTERFACE cxx_std_20)
set_target_properties(GPU PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

if(USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (GPU PUBLIC USE_CUDA_LAUNCH_BOUNDS)
endif()

if(WITH_NUMPY_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_NUMPY_EXPORT)
  target_link_libraries(Graph PUBLIC Boost::python Boost::numpy Python::Python Python::NumPy)
endif()

if(WITH_PYTORCH_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_PYTORCH_EXPORT)
  target_link_libraries(Graph PUBLIC ${TORCH_LIBRARIES} Boost::program_options)
endif()

add_executable (GraphBuilder.cu.exe utils/GraphBuilder.cu)
add_executable (GraphBuilder.threads.cu.exe utils/GraphBuilder.threads.cu)
add_executable (EdgeLayerConnector.cu.exe utils/EdgeLayerConnector.cu)

target_link_libraries (GraphBuilder.cu.exe Hits GPU)
target_link_libraries (GraphBuilder.threads.cu.exe Hits GPU)
target_link_libraries (EdgeLayerConnector.cu.exe Hits GPU)

### Install
install(
  TARGETS GPU GraphBuilder.cu.exe GraphBuilder.threads.cu.exe
  EXPORT ModuleMapGraph
  COMPONENT GPU
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(
  TARGETS EdgeLayerConnector.cu.exe
  EXPORT ModuleMapGraph
  COMPONENT GPU
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(
  DIRECTORY include/
  COMPONENT GPU
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
install(
  DIRECTORY headers/
  COMPONENT GPU
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(
  DIRECTORY src/
  COMPONENT GPU
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
