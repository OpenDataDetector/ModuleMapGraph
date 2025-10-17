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

#include "sort_vector.cuh"

//=====GPU functions for CUDA sort vector=====================================

template <class T>
__global__ void print_value (moduleID_map<T>* map, int size) {
  printf ("!!!!!!!print vector from sort_vector.cu!!!!!!! \n");
  for (int i = 0; i < size; i++)
    printf ("\033[32m%d ", map[i].indice);
  for (int i = 0; i < size; i++)
    printf ("\033[33m%lu ", map[i].moduleID[map[i].indice]);
  printf ("\n");
}

//---------------------------------------------------------------------------------
template <class T>
__device__ bool operator< (const moduleID_map<T>& lhs, const moduleID_map<T>& rhs)
//---------------------------------------------------------------------------------
{
  return lhs.moduleID[lhs.indice] < rhs.moduleID[rhs.indice];
}

//---------------------------------------------------------------------
template <class T>
__global__ void init_vector (moduleID_map<T>* map, T* vector, int size)
//---------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size) {
    map[i].indice = i;
    map[i].moduleID = vector;
  }
}

//--------------------------------------------------------------------------------
template <class T>
__global__ void extract_positions (int* positions, moduleID_map<T>* map, int size)
//--------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    positions[i] = map[i].indice;
}
