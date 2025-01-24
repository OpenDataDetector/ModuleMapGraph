/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

/*
template <class T>
struct tuple_compare
{
  __device__  bool operator() (const thrust::tuple<int, T>& t1, const thrust::tuple<int, T>& t2)
    {
      return thrust::get<1>(t1) < thrust::get<1>(t2);
    }
};
*/

//---------------------------------------------
__global__ void sort_test (int* sorted_SP, int *SP, int* mask, int size)
//---------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  if (mask[i+1]-mask[i]>1)
    for (int k=mask[i]; k<mask[i+1]-1; k++)
      if (SP[sorted_SP[k]] > SP[sorted_SP[k+1]]) {
        printf ("I = %d \n", i);
        printf ("k = %d \n", k);
        printf ("[%d,%d] \n", mask[i], mask[i+1]);
        printf ("%d %d \n", SP[sorted_SP[k]], SP[sorted_SP[k+1]]);
        printf ("SP %d %d %d %d \n", SP[1183], SP[1184], SP[1185], SP[1186]);
        printf ("sorted SP %d %d %d %d \n", sorted_SP[1183], sorted_SP[1184], sorted_SP[1185]);
        printf ("SP[sorted SP] %d %d %d %d \n", SP[sorted_SP[1183]], SP[sorted_SP[1184]], SP[sorted_SP[1185]]);
       
        printf ("Error in vector sort \n");
        assert (false);
      }
}

//-----------------------------------------------
template <class T>
__global__ void init_vector (T* vector, int size)
//-----------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    vector[i] = i;
}

//-----------------------------------------------
template <class T>
__global__ void sort (T* sorted_vector, T* vector, int* pos, int size)
//-----------------------------------------------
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

//------------------------------------------------------------------------------
template <class T>
__device__ void recursive_quick_sort (int *sorted_SP, T *SP, int start, int end)
//------------------------------------------------------------------------------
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
  recursive_quick_sort (sorted_SP, SP, start, low);
  recursive_quick_sort (sorted_SP, SP, high+1, end);
}

//-----------------------------------------------------------------------------------------------------
__global__ void partial_recursive_quick_sort (int *sorted_vector, int *vector, int *mask_sum, int size)
//-----------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if ((i >= size) || (mask_sum[i+1] - mask_sum[i] < 2)) return;

  recursive_quick_sort (sorted_vector, vector, mask_sum[i], mask_sum[i+1]);
}

//----------------------------------------------------------------------
__device__ void quick_sort (int *sorted_SP, int *SP, int start, int end)
//----------------------------------------------------------------------
{
  if (start > end) return;

  // select the lefttmost element as pivot
  int pivot = SP[sorted_SP[start]];
  int low = start;
  int high = start;
  int stored_high [qs_max_steps];
  int stored_end [qs_max_steps];
  int step = 0;
  stored_high[0] = start;
  stored_end[0] = start;

  // traverse each element of the array and compare them with the pivot
  for (step=1; start < end || step;) {
    for (;start < end;) {
      low = start;
      high = start;
      pivot = SP[sorted_SP[start]];

      for (int j=start+1; j<end; j++) {
        int SP2 = SP[sorted_SP[j]];
        // if element smaller than pivot is found swap it with the greater element pointed by i
        if (SP2 < pivot) {
          swap (sorted_SP[j], sorted_SP[++high]);
          swap (sorted_SP[high], sorted_SP[low++]);
        }
        else
          if (SP2 == pivot)
            swap (sorted_SP[++high], sorted_SP[j]);
      }

      if (low == start && high == end) continue;
      assert (step < qs_max_steps); // if assertion fail change qs_max_steps value in CPU/headers/parameters
      stored_end[++step] = end;
      stored_high[step] = high;
      end = low;
    }
    start = stored_high[step]+1;
    end = stored_end[step--];
  }
}

//-------------------------------------------------------------------------------------------
__global__ void partial_quick_sort (int *sorted_vector, int *vector, int *mask_sum, int size)
//-------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if ((i >= size) || (mask_sum[i+1] - mask_sum[i] < 2)) return;

  quick_sort (sorted_vector, vector, mask_sum[i], mask_sum[i+1]);
}

/*
//-------------------------------------------------------------------------------------------
template <class T>
__global__ void thrust_partial_quick_sort (int *sorted_indices, T *vector, int *mask_sum, int size)
//-------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if ((i >= size) || (mask_sum[i+1] - mask_sum[i] < 2)) return;

//  thrust::zip_iterator<thrust::tuple<thrust::device_ptr<int>,thrust::device_ptr<T>>> iter thrust::tuple<thrust::device_ptr<int>,thrust::device_ptr<T>>;
  thrust::zip_iterator<thrust::tuple<int*,T*>> iter (thrust::make_tuple(sorted_indices, vector));
  thrust::sort (thrust::make_zip_iterator (
                thrust::make_tuple (thrust::device_ptr<int>(sorted_indices + mask_sum[i]),
                                    thrust::device_ptr<T>(vector + mask_sum[i]))),
              thrust::make_zip_iterator (
                thrust::make_tuple (thrust::device_ptr<int>(sorted_indices + mask_sum[i+1]-1),
                                    thrust::device_ptr<T>(vector + mask_sum[i+1]-1))),
                   tuple_compare<int>());
}
*/

//--------------------------------------------------------------------
__global__ void quick_sort (int *sorted_vector, int *vector, int size)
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
