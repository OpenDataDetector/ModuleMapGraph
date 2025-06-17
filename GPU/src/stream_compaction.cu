/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024,2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

//-------------------------------------------------------------------------------------------
template <class T, class Tintbool>
__global__ void compact_stream (T *output, T *input, Tintbool *mask, int *mask_sum, int size)
//-------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;
  if (!mask[i]) return;

  output[mask_sum[i]] = input[i];
}

//------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void compact_stream (T *output, T *input, int max_hits_per_track, int *initial_positions, int size)
//------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  int old_pos = initial_positions[i]*max_hits_per_track;
  int new_pos = i*max_hits_per_track;
  for (int p=0; p<max_hits_per_track; p++)
    output[new_pos+p] = input[old_pos+p];
}

//-------------------------------------------------------------------------------------
template <class T>
__global__ void compact_stream (T *output, T *input, int *mask_sum, int step, int size)
//-------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  int shift = i * step;

  for (int k=mask_sum[i]; k<mask_sum[i+1]; k++, shift++)
    output[k] = input[shift];
}
