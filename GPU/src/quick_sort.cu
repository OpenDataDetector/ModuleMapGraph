/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

//-----------------------------------------------
template <class T>
__global__ void init_vector (T* vector, int size)
//-----------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    vector[i] = i;
}

//--------------------------------------------------------------------
template <class T>
__global__ void sort (T* sorted_vector, T* vector, int* pos, int size)
//--------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    sorted_vector[i] = vector[pos[i]];
}

//-----------------------------------
__device__ void swap (int &a, int &b)
//-----------------------------------
{
  if (a == b) return;
  int t = a;
  a = b;
  b = t;
}

//----------------------------------------------------------------------
template <class T>
__device__ void quick_sort (int *sorted_SP, T *SP, int start, int end)
//----------------------------------------------------------------------
{
  if (start > end) return;

  // select the lefttmost element as pivot
  T pivot = SP[sorted_SP[start]];
  int low = start;
  int high = start;

  // traverse each element of the array
  // compare them with the pivot
  for (int j=start+1; j<end; j++) {
    T SP2 = SP[sorted_SP[j]];
    // if element smaller than pivot is found swap it with the greater element pointed by i
    if (SP2 < pivot) {
      swap (sorted_SP[j], sorted_SP[++high]);
      swap (sorted_SP[high], sorted_SP[low++]);
    }
    else
      if (SP2 == pivot)
        swap (sorted_SP[++high], sorted_SP[j]);
  }

  if (low == start && high == end) return;
  quick_sort (sorted_SP, SP, start, low);
  quick_sort (sorted_SP, SP, high+1, end);
}

//---------------------------------------------------------------------------------------
__global__ void partial_quick_sort (int *sorted_vector, int *vector, int *mask, int size)
//---------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size || mask[i] == mask[i+1]) return;

  quick_sort (sorted_vector, vector, mask[i], mask[i+1]);
}

//--------------------------------------------------------------------
template <class T>
__global__ void quick_sort (int *sorted_vector, T *vector, int size)
//--------------------------------------------------------------------
{
  quick_sort (sorted_vector, vector, 0, size-1);
}


//----------------------------------------------------------------
void order (int* sorted_vector, int *vector, int size, int blocks)
//----------------------------------------------------------------
{
  int *sorted_positions;
  cudaMalloc (&sorted_positions, size * sizeof(int));
  dim3 grid_dim = ((size + blocks - 1) / blocks);
  init_vector<<<grid_dim,blocks>>> (sorted_vector, size);
  quick_sort<<<1,1>>> (sorted_positions, vector, size);
  sort<<<grid_dim,blocks>>> (sorted_vector, vector, sorted_positions, size);
  cudaFree (sorted_positions);
}
