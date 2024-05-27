/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

//-------------------------------------
template <class Tint>
__device__ void swap_int (Tint &a, Tint &b)
//-------------------------------------
{
  if (a == b) return;
  Tint t = a;
  a = b;
  b = t;
}

//--------------------------------------------------------------------------------
template <class Tint>
__device__ void quick_sort (Tint *M2_SP, Tint *sorted_M2_SP, Tint start, Tint end)
//--------------------------------------------------------------------------------
{
  if (start > end) return;

  // select the lefttmost element as pivot
  Tint pivot = M2_SP[sorted_M2_SP[start]];
  Tint low = start;
  Tint high = start;

  // traverse each element of the array
  // compare them with the pivot
  for (Tint j=start+1; j<end; j++) {
    Tint SP2 = M2_SP[sorted_M2_SP[j]];
    // if element smaller than pivot is found swap it with the greater element pointed by i
    if (SP2 < pivot) {
      swap_int (sorted_M2_SP[j], sorted_M2_SP[++high]);
      swap_int (sorted_M2_SP[high], sorted_M2_SP[low++]);
    }
    else
      if (SP2 == pivot)
        swap_int (sorted_M2_SP[++high], sorted_M2_SP[j]);
  }

  if (low == start && high == end) return;
  quick_sort (M2_SP, sorted_M2_SP, start, low);
  quick_sort (M2_SP, sorted_M2_SP, high+1, end);
}
