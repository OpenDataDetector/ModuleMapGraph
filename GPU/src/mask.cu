/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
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

//-----------------------------------------
CUDA_mask::CUDA_mask (int size, int blocks)
//-----------------------------------------
{
  _size = size;
  _blocks = blocks;
  int nb_blocks = (_size + _blocks - 1) / _blocks;
//  cudaMalloc (&_cuda_mask, _size * sizeof(bool));
//  cudaMalloc (&_cuda_mask_sum, (_size+1) * sizeof(int));
  cudaMalloc (&_cuda_mask, nb_blocks * _blocks * sizeof(bool));
  cudaMalloc (&_cuda_mask_sum, (nb_blocks*_blocks+1) * sizeof(int));
  cudaMemset (_cuda_mask, 0, _size * sizeof(bool));
}

//----------------------
CUDA_mask::~CUDA_mask ()
//----------------------
{
  if (_size) {
    cudaFree (_cuda_mask_sum);
    cudaFree (_cuda_mask);
  }
}

//-----------------------------------------
void CUDA_mask::init (int size, int blocks)
//-----------------------------------------
{
  assert (!_size);
  _size = size;
  _blocks = blocks;
  int nb_blocks = (_size + _blocks - 1) / _blocks;
//  cudaMalloc (&_cuda_mask, _size * sizeof(bool));
//  cudaMalloc (&_cuda_mask_sum, (_size+1) * sizeof(int));
  cudaMalloc (&_cuda_mask, nb_blocks * _blocks * sizeof(bool));
  cudaMalloc (&_cuda_mask_sum, (nb_blocks*_blocks+1) * sizeof(int));
  cudaMemset (_cuda_mask, 0, _size * sizeof(bool));
}

//------------------------------
int CUDA_mask::scan (int blocks)
//------------------------------
{
  assert (_size);
  int sum;
  GPU_ERROR_CHECK (cudaGetLastError());
  ::scan (_cuda_mask_sum, _cuda_mask, blocks, _size);
  GPU_ERROR_CHECK (cudaGetLastError());
  cudaDeviceSynchronize();
  cudaMemcpy (&sum, &_cuda_mask_sum[_size], sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();

  return sum;
}

//----------------------------------
void CUDA_mask::reverse (int blocks)
//----------------------------------
{
  assert (_size);
  dim3 grid_dim = (_size + blocks - 1) / blocks;
  reverse_mask<<<grid_dim,blocks>>> (_cuda_mask, _size);
}
