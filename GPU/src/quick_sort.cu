/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

//-----------------------------------------
template <class Tint>
__device__ void swap_int (Tint &a, Tint &b)
//-----------------------------------------
{
  if (a == b) return;
  Tint t = a;
  a = b;
  b = t;
}

//----------------------------------------------------------------------------------
template <class Tint>
__device__ void quick_sort (Tint *vector, Tint *sorted_vector, Tint start, Tint end)
//----------------------------------------------------------------------------------
{
  if (start > end) return;

  // select the lefttmost element as pivot
  Tint pivot = vector[sorted_vector[start]];
  Tint low = start;
  Tint high = start;

  // traverse each element of the array
  // compare them with the pivot
  for (Tint j=start+1; j<end; j++) {
    Tint vector2 = vector[sorted_vector[j]];
    // if element smaller than pivot is found swap it with the greater element pointed by i
    if (vector2 < pivot) {
      swap_int (sorted_vector[j], sorted_vector[++high]);
      swap_int (sorted_vector[high], sorted_vector[low++]);
    }
    else
      if (vector2 == pivot)
        swap_int (sorted_vector[++high], sorted_vector[j]);
  }

  if (low == start && high == end) return;
  quick_sort (vector, sorted_vector, start, low);
  quick_sort (vector, sorted_vector, high+1, end);
}

//-------------------------------------------------------------------------------------------
template <class Tint>
__global__ void partial_quick_sort (Tint *vector, Tint *sorted_vector, Tint *mask, Tint size)
//-------------------------------------------------------------------------------------------
{
  Tint i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size || mask[i] == mask[i+1]) return;

  quick_sort (vector, sorted_vector, mask[i], mask[i+1]);
}
