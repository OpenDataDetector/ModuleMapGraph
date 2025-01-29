message (STATUS "Compiling CUDA libraries")

enable_language(CUDA)

add_library (
    GPU SHARED
    include/graph_creator.cuh
    src/graph_creator.cu
    headers/CUDA_graph_creator
)

# TODO change infrastructure such that we can install in subdirectories of include
target_include_directories(GPU PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/headers>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(GPU CPU_deps)

target_compile_options (GPU INTERFACE -O3)
target_compile_features (GPU INTERFACE cxx_std_17)

# target_compile_options (GraphCreator INTERFACE -std=c++17 -lstdc++fs -O3 -allow-unsupported-compiler -lCore -lTree -lRIO -Xlinker -MMD --cudart shared)
# target_compile_features (GraphCreator INTERFACE cxx_std_17)
# target_compile_options (GraphCreator INTERFACE -O3 -D_GLIBCXX_USE_CXX11_ABI=1 -ltorch_cpu -lc10)

if(WITH_NUMPY_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_NUMPY_EXPORT)
  target_link_libraries(Graph PUBLIC Boost::python Boost::numpy Python::Python Python::NumPy)
endif()

if(WITH_PYTORCH_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_PYTORCH_EXPORT)
  target_link_libraries(Graph PUBLIC ${TORCH_LIBRARIES})
endif()

add_executable (GraphBuilder.cu.exe utils/GraphBuilder.cu)

target_link_libraries (GraphBuilder.cu.exe Hits GraphCreator GPU)

add_executable (TestNewApi.cu.exe utils/TestNewApi.cu)
target_link_libraries (TestNewApi.cu.exe Hits GraphCreator GPU)


### Install
install(
  TARGETS GPU GraphBuilder.cu.exe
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
