message (STATUS "Compiling CUDA libraries")

# TODO workaround since passing this via target_compile_options did not work
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --extended-lambda")

add_library (
  CuPyGraphBuilder SHARED
  GraphBuilder.double.pywrapper.cu
)

add_library (
  CuPyWalkthrough SHARED
  Walkthrough.pywrapper.cu
)

target_link_libraries(CuPyGraphBuilder GPU)
target_link_libraries(CuPyWalkthrough GPU)

target_compile_options (CuPyGraphBuilder INTERFACE -O3)
target_compile_features (CuPyGraphBuilder INTERFACE cxx_std_20)
set_target_properties(CuPyGraphBuilder PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

target_compile_options (CuPyWalkthrough INTERFACE -O3)
target_compile_features (CuPyWalkthrough INTERFACE cxx_std_20)
set_target_properties(CuPyWalkthrough PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

if(WITH_PYTORCH_EXPORT)
  target_compile_definitions(Graph PUBLIC WITH_PYTORCH_EXPORT)
  target_link_libraries(CuPyGraphBuilder PUBLIC ${TORCH_LIBRARIES})
  target_link_libraries(CuPyWalkthrough PUBLIC ${TORCH_LIBRARIES})
endif()

if(USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (CuPyGraphBuilder PUBLIC USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (CuPyWalkthrough PUBLIC USE_CUDA_LAUNCH_BOUNDS)
endif()

### Install
install(
  TARGETS CuPyGraphBuilder
  EXPORT ModuleMapGraph
  COMPONENT CuPyGraphBuilder
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(
  TARGETS CuPyWalkthrough
  EXPORT ModuleMapGraph
  COMPONENT CuPyWalkthrough
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
