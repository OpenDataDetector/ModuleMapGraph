message (STATUS "Compiling CUDA libraries")

# TODO workaround since passing this via target_compile_options did not work
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --extended-lambda --expt-relaxed-constexpr")

add_library (
  ModuleMapGraphCuPyGraphBuilder SHARED
  GraphBuilder.double.pywrapper.cu
)

add_library (
  ModuleMapGraphCuPyEdgeLayerConnector SHARED
  EdgeLayerConnector.pywrapper.cu
)

target_link_libraries(ModuleMapGraphCuPyGraphBuilder PUBLIC ModuleMapGraphGPU)
target_link_libraries(ModuleMapGraphCuPyEdgeLayerConnector PUBLIC ModuleMapGraphGPU)

target_compile_options (ModuleMapGraphCuPyGraphBuilder INTERFACE -O3)
target_compile_features (ModuleMapGraphCuPyGraphBuilder INTERFACE cxx_std_20)
set_target_properties(ModuleMapGraphCuPyGraphBuilder PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

target_compile_options (ModuleMapGraphCuPyEdgeLayerConnector INTERFACE -O3)
target_compile_features (ModuleMapGraphCuPyEdgeLayerConnector INTERFACE cxx_std_20)
set_target_properties(ModuleMapGraphCuPyEdgeLayerConnector PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

if(MMG_WITH_PYTORCH_EXPORT)
  target_compile_definitions(ModuleMapGraphGraph PUBLIC MMG_WITH_PYTORCH_EXPORT)
  target_link_libraries(ModuleMapGraphCuPyGraphBuilder PUBLIC ${TORCH_LIBRARIES})
  target_link_libraries(ModuleMapGraphCuPyEdgeLayerConnector PUBLIC ${TORCH_LIBRARIES})
endif()

if(MMG_USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (ModuleMapGraphCuPyGraphBuilder PUBLIC MMG_USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (ModuleMapGraphCuPyEdgeLayerConnector PUBLIC MMG_USE_CUDA_LAUNCH_BOUNDS)
endif()

### Install
install(
  TARGETS ModuleMapGraphCuPyGraphBuilder
  EXPORT ModuleMapGraph
  COMPONENT ModuleMapGraphCuPyGraphBuilder
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(
  TARGETS ModuleMapGraphCuPyEdgeLayerConnector
  EXPORT ModuleMapGraph
  COMPONENT ModuleMapGraphCuPyEdgeLayerConnector
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
