/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "mask.cuh"


//=====GPU functions for mask================================================

//----------------------------------------------
// do not call this function directly for mask objects - use the "reverse" method
template <class T>
__global__ void reverse_mask (T* mask, int size)
//----------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  T value = mask[i];
  mask[i] = !value;
}

//--------------------------------------------------------
template <class T>
__global__ void reverse_mask (T* rmask, T* mask, int size)
//--------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    rmask[i] = !mask[i];
}

//------------------------------------------------------------------------
template <class T>
__global__ void merge_masks (T* merged_mask, T* mask1, T* mask2, int size)
//------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    merged_mask[i] = mask1[i] || mask2[i];
}

//-------------------------------------------------------
template <class T>
__global__ void tag_mask (T* mask, int* vector, int size)
//-------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    mask[vector[i]] = true;  
}


//=====GPU functions for mask================================================

//-----------------------------
CUDA_mask::CUDA_mask (int size)
//-----------------------------
{
  _size = size;
  cudaMalloc (&_cuda_mask, size * sizeof(bool));
  cudaMalloc (&_cuda_mask_sum, (size+1) * sizeof(int));
}

//----------------------
CUDA_mask::~CUDA_mask ()
//----------------------
{
  cudaFree (_cuda_mask_sum);
  cudaFree (_cuda_mask);
}

//------------------------------
int CUDA_mask::scan (int blocks)
//------------------------------
{
  int size;
  ::scan (_cuda_mask_sum, _cuda_mask, blocks, _size);
  _cuda_sum_size = &_cuda_mask_sum[_size];
  cudaMemcpy (&size, _cuda_sum_size, sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();

  return size;
}

//----------------------------------
void CUDA_mask::reverse (int blocks)
//----------------------------------
{
  dim3 grid_dim = (_size + blocks - 1) / blocks;
  reverse_mask<<<grid_dim,blocks>>> (_cuda_mask, _size);
}
