/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 *
 * prescan algorithm based on CUDA Parallel Prefix Sum (SCAN) - see Mark Harris doc
 ***************************************************************/

#include <stdio.h>
#include <thrust/scan.h>
#include <thrust/device_ptr.h>
#include <CUDA_vector_tools>
#include <CUDA_error_check>

#define NUM_BANKS 16
#define LOG_NUM_BANKS 4
int THREADS_PER_BLOCK = 512;
int ELEMENTS_PER_BLOCK = THREADS_PER_BLOCK * 2;

#ifdef ZERO_BANK_CONFLICTS
  #define CONFLICT_FREE_OFFSET(n) ((n) >> NUM_BANKS + (n) >> (2 * LOG_NUM_BANKS))
#else
  #define CONFLICT_FREE_OFFSET(n) ((n) >> LOG_NUM_BANKS)
#endif

template <class T>
__global__ void print_vector_tmp (T* vector, int begin, int end)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;

  for (int i=begin; i<end; i++)
    printf ("%d ", vector[i]);

  printf ("\n");
}

template <class T>
__global__ void compare_vectors_tmp (T* v1, T* v2, int size)
{
  bool result = true;
  for (int i=0; i<size && result; i++) {
    result *= v1[i] == v2[i];
    if (v1[i] != v2[i]) {
//      printf ("error at %d v1 = %d v2 = %d \n", i-1, v1[i-1], v2[i-1]);
      printf ("error at %d v1 = %d v2 = %d \n", i, v1[i], v2[i]);
//      printf ("error at %d v1 = %d v2 = %d \n", i+1, v1[i+1], v2[i+1]);
      assert(0);
    }
  }
  printf ("test result = %d \n", result);
}

__global__ void prescan(int *output, int *input, int blocks)
{
  extern __shared__ int temp[];
  // allocated on invocation int thid = threadIdx.x; int offset = 1;

//	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
//	int blockOffset = blockID * blocks;
//	int partial_sum = 0;
	int ai = threadID;
	int bi = threadID + (blocks / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET (ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET (bi);

	temp[ai + bankOffsetA] = input[ai];
	temp[bi + bankOffsetB] = input[bi];

	int offset = 1;
	for (int d = blocks >> 1; d > 0; d >>= 1) { // build sum in place up the tree
	  __syncthreads();
	  if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET (ai);
			bi += CONFLICT_FREE_OFFSET (bi);
			temp[bi] += temp[ai];
	  }
    offset *= 2;
	}

	if (threadID == 0) {
//		partial_sum = temp[blocks - 1 + CONFLICT_FREE_OFFSET(blocks - 1)];
		temp[blocks - 1 + CONFLICT_FREE_OFFSET(blocks - 1)] = 0;
	}

	for (int d = 1; d < blocks; d *= 2) { // traverse down tree & build scan
		offset >>= 1;
		__syncthreads();
		if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET (ai);
			bi += CONFLICT_FREE_OFFSET (bi);

			int t = temp[ai];
			temp[ai] = temp[bi];
			temp[bi] += t;
		}
	}
	__syncthreads();
//	if (blockOffset + ai > size) return;
	output[ai] = temp[ai + bankOffsetA];
	output[bi] = temp[bi + bankOffsetB];
}

//------------------------------------------------------------------------------------
template <class I>
__global__ void prescan_large (int *output, I *input, int size, int *sums, int blocks)
//------------------------------------------------------------------------------------
{
	extern __shared__ int temp[];

	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * blocks;
	int partial_sum = 0;
	if (blockOffset + threadID > size) return;

	int ai = threadID;
	int bi = threadID + (blocks / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET (ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET (bi);


//	if (ai + bankOffsetA >= size){
//		printf ("\033[31m value %d out of bound \033[0m \d");
//		printf ("ai + bankOffsetA = %d, size = %d \n", ai + bankOffsetA, size);
//	}
	
	temp[ai + bankOffsetA] = input[blockOffset + ai];
	if (blockOffset + bi < size)
		temp[bi + bankOffsetB] = input[blockOffset + bi];
	else
		temp[bi + bankOffsetB] = 0;

	int offset = 1;
	for (int d = blocks >> 1; d > 0; d >>= 1) { // build sum in place up the tree
	  __syncthreads();
	  if (threadID < d) {
		int ai = offset * (2 * threadID + 1) - 1;
		int bi = offset * (2 * threadID + 2) - 1;
		ai += CONFLICT_FREE_OFFSET (ai);
		bi += CONFLICT_FREE_OFFSET (bi);
		temp[bi] += temp[ai];
	  }
    offset *= 2;
	}

	if (threadID == 0) {
		partial_sum = temp[blocks - 1 + CONFLICT_FREE_OFFSET(blocks - 1)];
		temp[blocks - 1 + CONFLICT_FREE_OFFSET(blocks - 1)] = 0;
	}

	for (int d = 1; d < blocks; d *= 2) { // traverse down tree & build scan
		offset >>= 1;
		__syncthreads();
		if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET (ai);
			bi += CONFLICT_FREE_OFFSET (bi);
			int t = temp[ai];
			temp[ai] = temp[bi];
			temp[bi] += t;
		}
	}
	__syncthreads();

// write results to device memory
	if (blockOffset + ai > size) return;

	output[blockOffset + ai] = temp[ai + bankOffsetA];
//	output[blockOffset + bi] = temp[bi + bankOffsetB];

	if (!threadID) {
//		__threadfence();
		sums[blockID] = partial_sum;
	}
}

//--------------------------------------------------------
template <class I>
__global__ void scan_sum (int *output, I *input, int size)
//--------------------------------------------------------
{
	int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;
	int value = 0;

	output[0] = 0;
	for (int k=1; k<=size; k++) {
		value += input[k-1];
		output[k] = value;
	}
}

//--------------------------------------------
template <class I>
__global__ void scan_sum (I *vector, int size)
//--------------------------------------------
{
	int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;

	for (int k=0; k<size-1; k++) {
		vector[k+1] += vector[k];
	}
}

//-------------------------------------------------------------
__global__ void add (int *output, int length, int *n, int size)
//-------------------------------------------------------------
{
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * length;

	if (blockOffset + threadID > size) return;
	output[blockOffset + threadID] += n[blockID];
}

//----------------------------------------------------------------------------------
template <class I>
void recursive_scan (int *output, I *input, int blocks, int n, bool last_call=false)
//----------------------------------------------------------------------------------
{
  int *sums;
  int nb_blocks_input = (n + blocks - 1) / blocks; // = nb of elements for 'sums' (nb of elements to store 'input' elements)
  int nb_blocks_output = (n + blocks) / blocks; // = nb of blocks to store 'output' elements
	int nb_blocks_subsums = (nb_blocks_input + blocks - 1) / blocks; // nb of blocks to store 'sums'
	if (nb_blocks_subsums == 1 && !last_call) {
		last_call = true;
		nb_blocks_subsums++;
//		std::cout << "last call" << std::endl;
	}
//	std::cout << green << "nb blocks input = " << nb_blocks_input << reset;
//	std::cout << green << "nb blocks sub sums = " << nb_blocks_subsums << reset;
//	std::cout << green << "nb elements = " << n << reset;

  cudaMalloc (&sums, nb_blocks_subsums * blocks * sizeof(int));
	cudaMemset (sums, 0, nb_blocks_subsums * blocks * sizeof(int));

  GPU_ERROR_CHECK (cudaGetLastError());
  prescan_large<<<nb_blocks_output, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, n, sums, THREADS_PER_BLOCK);
  GPU_ERROR_CHECK (cudaGetLastError());

	if (nb_blocks_output > 1) {
		int *cumulative_sums;
		int nb_blocks_cumulative_sum = (nb_blocks_input + blocks - 1) / blocks;
//		cudaMalloc (&cumulative_sums, (nb_blocks_subsums * blocks + 1) * sizeof(int));
		cudaMalloc (&cumulative_sums, ((nb_blocks_subsums+1) * blocks) * sizeof(int));
		GPU_ERROR_CHECK (cudaGetLastError());
//		cudaMemset (cumulative_sums, 0, (nb_blocks_subsums * blocks + 1) * sizeof(int));
		cudaMemset (cumulative_sums, 0, ((nb_blocks_subsums+1) * blocks) * sizeof(int));
		GPU_ERROR_CHECK (cudaGetLastError());
		if (nb_blocks_subsums > 1)
			recursive_scan (cumulative_sums, sums, blocks, nb_blocks_input, last_call);
		add<<<nb_blocks_output+1,blocks>>> (output, blocks, cumulative_sums, n);
		cudaFree (cumulative_sums);
	}
	cudaFree (sums);
}

//-------------------------------------------------
template <class I>
int scan (int *output, I *input, int blocks, int n)
//-------------------------------------------------
{
	int sum;
	std::cout << "---------------------------------------------------------" << std::endl;
	GPU_ERROR_CHECK (cudaGetLastError());
//	thrust::device_ptr<I> g_ptr = thrust::device_pointer_cast(input);
//	GPU_ERROR_CHECK (cudaGetLastError());
//	thrust::device_ptr<int> o_ptr = thrust::device_pointer_cast(output);
//	int* ptr;
//	cudaMalloc (&ptr, (n+1)*sizeof(int));
//	cudaMemset (ptr, 0, (n+1)*sizeof(int));
//	thrust::device_ptr<int> o_ptr = thrust::device_pointer_cast(ptr);
//	GPU_ERROR_CHECK (cudaGetLastError());
//	thrust::inclusive_scan(thrust::device, g_ptr, g_ptr + n, o_ptr+1); // in-place scan
//	print_vector_tmp<<<1,1>>> (ptr, 0, 10);
//	exit(0);
//	GPU_ERROR_CHECK (cudaGetLastError());
//	output = thrust::raw_pointer_cast(&o_ptr[0]);
int *out;
cudaMalloc (&out, (n+1) * sizeof(int));
scan_sum<<<1,1>>> (out, input, n);
	recursive_scan (output, input, blocks, n);
	cudaMemcpy (&sum, &output[n], sizeof (int), cudaMemcpyDeviceToHost);
	cudaDeviceSynchronize();
//	compare_vectors_tmp<<<1,1>>> (out, ptr, n+1);
	compare_vectors_tmp<<<1,1>>> (out, output, n+1);

	return sum;
}
