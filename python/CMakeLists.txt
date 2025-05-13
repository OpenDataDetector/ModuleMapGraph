message (STATUS "Compiling CUDA libraries")

# TODO workaround since passing this via target_compile_options did not work
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --extended-lambda")

add_library (
  PyGraphBuilder SHARED
  GraphBuilder.double.pywrapper.cu
)

target_link_libraries(PyGraphBuilder GraphBuilder)

target_compile_options (PyGraphBuilder INTERFACE -O3)
target_compile_features (PyGraphBuilder INTERFACE cxx_std_17)
set_target_properties(PyGraphBuilder PROPERTIES VERSION ${ModuleMapGraph_VERSION} SOVERSION ${ModuleMapGraph_VERSION_MAJOR} BUILD_WITH_INSTALL_RPATH ON INSTALL_RPATH_USE_LINK_PATH ON)

#if(WITH_PYTORCH_EXPORT)
#  target_compile_definitions(Graph PUBLIC WITH_PYTORCH_EXPORT)
  target_link_libraries(PyGraphBuilder PUBLIC ${TORCH_LIBRARIES})
#endif()

if(USE_CUDA_LAUNCH_BOUNDS)
  target_compile_definitions (PyGraphBuilder PUBLIC USE_CUDA_LAUNCH_BOUNDS)
endif()

### Install
install(
  TARGETS PyGraphBuilder
  EXPORT ModuleMapGraph
  COMPONENT PyGraphBuilder
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
