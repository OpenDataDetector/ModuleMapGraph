/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type CUDA sort vector
#endif

#include <thrust/host_vector.h>
#include <thrust/device_vector.h>
#include <CUDA_quick_sort>

template <class T>
__device__ struct moduleID_map {
  int indice;
  T* moduleID;
};
