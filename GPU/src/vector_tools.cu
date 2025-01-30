/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "vector_tools.cuh"

//--------------------------------------------------------
template <class T>
__global__ void init_vector (T* vector, T value, int size)
//--------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    vector[i] = value;
}

//------------------------------------------------------------------------
__global__ void check_vector_increment (bool* mask, int* vector, int size)
//------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i>= size) return;

  if (!i) mask[0] = (vector[i] != 0);
  else mask[i] = (vector[i] < vector[i+1]);
}
