/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA sort vector
#endif

#include <thrust/host_vector.h>
#include <thrust/device_vector.h>
#include <CUDA_quick_sort>

template <class T>
__device__ struct moduleID_map {
  int indice;
  T *moduleID;
};
