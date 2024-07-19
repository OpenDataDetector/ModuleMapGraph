/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "mask.cuh"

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
  return size;
}

//--------------------------------------------------------
template <class T>
__global__ void reverse_mask (T* umask, T* mask, int size)
//--------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    umask[i] = !mask[i];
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
