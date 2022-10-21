# Find the Tensorflow include directory and library.
#
# This module defines the `Tensorflow` imported target that encodes all
# necessary information in its target properties.

find_library(
 tensorflow_framework_LIBRARY
 NAMES tensorflow_framework
 PATH_SUFFIXES lib lib32 lib64
 DOC "The Tensorflow_framework library c++")
  
if(NOT tensorflow_framework_LIBRARY)
 message(FATAL_ERROR "tensorflow_framework library not found")
endif()

if(tensorflow_framework_LIBRARY)
 message(STATUS "tensorflow_framework library found at ${tensorflow_framework_LIBRARY} ")
endif()

find_path(
 tensorflow_framework_INCLUDE_DIR
 NAMES
 tensorflow/core
 tensorflow/cc
 third_party/
 HINTS
 tensorflow
 DOC "The tensorflow_framework include directory")
  
if(NOT tensorflow_framework_INCLUDE_DIR)
 message(FATAL_ERROR "tensorflow_framework includes not found")
endif()

if(tensorflow_framework_INCLUDE_DIR)
 message(STATUS "tensorflow_framework includes found at ${tensorflow_framework_INCLUDE_DIR} ")
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(
 tensorflow_framework
 REQUIRED_VARS tensorflow_framework_LIBRARY tensorflow_framework_INCLUDE_DIR)

add_library(tensorflow_framework SHARED IMPORTED)
set_property(TARGET tensorflow_framework PROPERTY IMPORTED_LOCATION ${tensorflow_framework_LIBRARY})
set_property(TARGET tensorflow_framework PROPERTY INTERFACE_INCLUDE_DIRECTORIES ${tensorflow_framework_INCLUDE_DIR})

mark_as_advanced(tensorflow_framework_FOUND tensorflow_framework_LIBRARY tensorflow_framework_INCLUDE_DIR)