# Find the Tensorflow include directory and library.
#
# This module defines the `Tensorflow` imported target that encodes all
# necessary information in its target properties.

find_library(
 tensorflow_cc_LIBRARY
 NAMES tensorflow_cc
 PATH_SUFFIXES lib lib32 lib64
 DOC "The Tensorflow_cc library c++")
  
if(NOT tensorflow_cc_LIBRARY)
 message(FATAL_ERROR "tensorflow_cc library not found")
endif()

if(tensorflow_cc_LIBRARY)
 message(STATUS "tensorflow_cc library found at ${tensorflow_cc_LIBRARY} ")
endif()

find_path(
 tensorflow_cc_INCLUDE_DIR
 NAMES
 tensorflow/core
 tensorflow/cc
 third_party/
 HINTS
 tensorflow/
 DOC "The tensorflow_cc include directory")
  
if(NOT tensorflow_cc_INCLUDE_DIR)
 message(FATAL_ERROR "tensorflow_cc includes not found")
endif()

if(tensorflow_cc_INCLUDE_DIR)
 message(STATUS "tensorflow_cc includes found at ${tensorflow_cc_INCLUDE_DIR} ")
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(
 tensorflow_cc
 REQUIRED_VARS tensorflow_cc_LIBRARY tensorflow_cc_INCLUDE_DIR)

add_library(tensorflow_cc SHARED IMPORTED)
set_property(TARGET tensorflow_cc PROPERTY IMPORTED_LOCATION ${tensorflow_cc_LIBRARY})
set_property(TARGET tensorflow_cc PROPERTY INTERFACE_INCLUDE_DIRECTORIES ${tensorflow_cc_INCLUDE_DIR})

mark_as_advanced(tensorflow_cc_FOUND tensorflow_cc_LIBRARY tensorflow_cc_INCLUDE_DIR)