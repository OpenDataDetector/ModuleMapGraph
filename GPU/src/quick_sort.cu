/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

template <class T>
struct tuple_compare
{
  __device__  bool operator() (const thrust::tuple<int, T>& t1, const thrust::tuple<int, T>& t2)
    {
      return thrust::get<1>(t1) < thrust::get<1>(t2);
    }
};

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

//----------------------------------------------------------------------
__device__ void quick_sort (int step, int *sorted_SP, int *SP, int start)
//----------------------------------------------------------------------
{
  printf ("step = %d start = %d \n", step, start);
  quick_sort (++step, sorted_SP, SP, ++start);
}

//----------------------------------------------------------------------
__device__ void quick_sort (int *sorted_SP, int *SP, int start, int end, int& step)
//----------------------------------------------------------------------
{
  if (start >= end) return;

  // select the lefttmost element as pivot
printf ("step = %d start = %d end = %d \n", step, start);
quick_sort (sorted_SP, SP, start, end, ++step);

  int pivot = SP[sorted_SP[start]];
  int low = start;
  int high = start;

  // traverse each element of the array
  // compare them with the pivot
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

  if (low == start && high == end) return;
  quick_sort (sorted_SP, SP, start, low, step);
  quick_sort (sorted_SP, SP, high+1, end, step);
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

  // traverse each element of the array
  // compare them with the pivot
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

  if (low == start && high == end) return;
  quick_sort (sorted_SP, SP, start, low);
//  quick_sort (sorted_SP, SP, high+1, end);
}

//----------------------------------------------------------------------
__device__ void quick_sort_test (int *sorted_SP, int *SP, int start, int end, int step=0)
//----------------------------------------------------------------------
{
  if (start > end) return;

  // select the lefttmost element as pivot
  int pivot = SP[sorted_SP[start]];
  int low = start;
  int high = start;
//    printf ("\033[35m start = %d end = %d \033[0m \n", start, end);

  // traverse each element of the array
  // compare them with the pivot
  for (int j=start+1; j<end; j++) {
    int SP2 = SP[sorted_SP[j]];
//    printf ("j = %d sorted_SP[j] = %d \n", j, sorted_SP[j]);
    // if element smaller than pivot is found swap it with the greater element pointed by i
    if (SP2 < pivot) {
//      printf ("low = %d, high = %d \n", low, high);
      swap (sorted_SP[j], sorted_SP[++high]);
      swap (sorted_SP[high], sorted_SP[low++]);
    }
    else
      if (SP2 == pivot)
        swap (sorted_SP[++high], sorted_SP[j]);
  }

//  printf ("vs ok start = %d, end = %d , low %d, high %d \n", start, end, low, high);
  if (low == start && high == end) return;
  quick_sort_test (sorted_SP, SP, start, low, step);
//  printf ("----------------------------------------------- \n");
  quick_sort_test (sorted_SP, SP, high+1, end, ++step);
}

//-------------------------------------------------------------------------------------------
__global__ void partial_quick_sort (int *sorted_vector, int *vector, int *mask_sum, int size)
//-------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if ((i >= size) || (mask_sum[i+1] - mask_sum[i] < 2)) return;

//  if (i <77363 || i >= 77364) return;
//  if (!i) printf ("partial quick sort: vector size = %d \n", size);
//  printf ("mask sum i = %d, i+1 = %d \n", mask_sum[i], mask_sum[i+1]);

//  if (i==239) quick_sort_test (sorted_vector, vector, mask_sum[i], mask_sum[i+1]-1);
  quick_sort_test (sorted_vector, vector, mask_sum[i], mask_sum[i+1]-1);
}

//-------------------------------------------------------------------------------
__device__ void explicit_quick_sort (int *sorted_SP, int *SP, int start, int end)
//-------------------------------------------------------------------------------
{
  if (start > end) return;
//  printf ("qs max steps = %d \n", qs_max_steps);

  // select the lefttmost element as pivot
  int pivot = SP[sorted_SP[start]];
  int low = start;
  int high = start;
  int stored_high [qs_max_steps];
  int stored_end [qs_max_steps];
  int step = 0;
  stored_high[0] = start;
  stored_end[0] = start;
//  printf ("start = %d, end = %d \n", start, end);
  step++;

  // traverse each element of the array
  // compare them with the pivot
  for (step=1; start < end || step;) {
//  while (start < end || step) {
//    printf ("\033[35m start = %d end = %d \033[0m \n", start, end);
    for (;start < end;) {
      low = start;
      high = start;
      pivot = SP[sorted_SP[start]];
      for (int j=start+1; j<end; j++) {
        int SP2 = SP[sorted_SP[j]];
//        printf ("\033[31m j = %d sorted_SP[j] = %d \033[0m \n", j, sorted_SP[j]);
        // if element smaller than pivot is found swap it with the greater element pointed by i
        if (SP2 < pivot) {
//          printf ("low = %d, high = %d \n", low, high);
          swap (sorted_SP[j], sorted_SP[++high]);
          swap (sorted_SP[high], sorted_SP[low++]);
        }
        else
          if (SP2 == pivot)
            swap (sorted_SP[++high], sorted_SP[j]);
      }
 //     printf ("\033[31m start = %d, end = %d, low %d, high %d \033[0m \n", start, end, low, high);
      if (low == start && high == end) continue;
      assert (step < qs_max_steps); // if assertion fail change qs_max_steps value in CPU/headers/parameters
      stored_end[++step] = end;
      stored_high[step] = high;
      end = low;
 //     printf ("\033[31m new values: start = %d, end = %d, low %d, high %d \033[0m \n", start, end, low, high);
//      if (step >= qs_max_steps) {
//        printf("max elements reached in explicit_quick_step method (quick_sort.cu file) \n");
//        assert(0);
//      }
    }
 // printf ("\033[31m ----------------------------------------------- \033[0m \n");
 // printf ("\033[31m step = %d \033[0m \n", step);
//  if (step > 4) assert (false);
//    if (step == 1) break;
//    start = stored_high[--step];
    start = stored_high[step]+1;
    end = stored_end[step--];
  }

  // take previous step end
//  if (step==1) assert(false);
  //if (step < 3) explicit_quick_sort (sorted_SP, SP, high+1, stored_end[step-1], step);
}

//----------------------------------------------------------------------------------------------------
__global__ void partial_explicit_quick_sort (int *sorted_vector, int *vector, int *mask_sum, int size)
//----------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i==239) printf ("mask sum i = %d, i+1 = %d \n", mask_sum[i], mask_sum[i+1]);
  if ((i >= size) || (mask_sum[i+1] - mask_sum[i] < 2)) return;
//  if (i <77363 || i >= 77364) return;
//  if (!i) printf ("partial quick sort: vector size = %d \n", size);
//  printf ("mask sum i = %d, i+1 = %d \n", mask_sum[i], mask_sum[i+1]);

//  if (i==239) explicit_quick_sort (sorted_vector, vector, mask_sum[i], mask_sum[i+1]-1);
  explicit_quick_sort (sorted_vector, vector, mask_sum[i], mask_sum[i+1]-1);
}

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
