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
