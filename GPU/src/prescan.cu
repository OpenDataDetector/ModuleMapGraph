/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 *
 * prescan algorithm base on CUDA Parallel Prefix Sum (SCAN) - see Mark Harris doc
 ***************************************************************/

#include <stdio.h>
#define NUM_BANKS 16
#define LOG_NUM_BANKS 4
int THREADS_PER_BLOCK = 512;
int ELEMENTS_PER_BLOCK = THREADS_PER_BLOCK * 2;

#ifdef ZERO_BANK_CONFLICTS
  #define CONFLICT_FREE_OFFSET(n) ((n) >> NUM_BANKS + (n) >> (2 * LOG_NUM_BANKS))
#else
  #define CONFLICT_FREE_OFFSET(n) ((n) >> LOG_NUM_BANKS)
#endif 

//---------------------------------------------------------------------------------
__global__ void prescan_large (int *output, int *input, int n, int size, int *sums)
//---------------------------------------------------------------------------------
{
	extern __shared__ int temp[];

	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * n;
	int partial_sum;
//	if (threadID > size) return;

	int ai = threadID;
	int bi = threadID + (n / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET (ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET (bi);

	temp[ai + bankOffsetA] = input[blockOffset + ai];
	temp[bi + bankOffsetB] = input[blockOffset + bi];

	int offset = 1;
	for (int d = n >> 1; d > 0; d >>= 1) { // build sum in place up the tree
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
		partial_sum = temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)];
		temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)] = 0;
	}

	for (int d = 1; d < n; d *= 2) { // traverse down tree & build scan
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
		__threadfence();
		sums[blockID] = partial_sum;
	}
}

//---------------------------------------------------
__global__ void add (int *output, int length, int *n, int size)
//---------------------------------------------------
{
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * length;

	if (blockOffset + threadID > size) return;
	output[blockOffset + threadID] += n[blockID];
}

//-----------------------------------------------------------------------
__global__ void add_no_offset (int *output, int length, int *n, int size)
//-----------------------------------------------------------------------
{
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = (blockID+1) * length;
//	if (!blockID) return;

//	printf ("pos = %d size = %d \n", blockOffset + threadID, 
	if (blockOffset + threadID > size) return;
	output[blockOffset + threadID] += n[blockID];
}

//----------------------------------------------------
void scan (int *output, int *input, int blocks, int n)
//----------------------------------------------------
{
  int *sums;
  int nb_sums = (n + blocks - 1) / blocks;
	std::cout << "nb sums = " << nb_sums << std::endl;
  cudaMalloc (&sums, nb_sums * sizeof(int));

  prescan_large<<<nb_sums, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, THREADS_PER_BLOCK, n, sums);

  int *cumulative_sums;
  int n_sums = n / blocks;
  int nb_cumulative_sums = (n_sums + blocks - 1) / blocks; // (nb_sums + 2 + block_dim.x - 1)
	std::cout << "nb cum sums = " << nb_cumulative_sums << std::endl;
	std::cout << "Nsums = " << n_sums << std::endl;

	// debug
	std::vector<int> sums_cpu(nb_sums);
	cudaMemcpy (sums_cpu.data(), sums, nb_sums * sizeof(int), cudaMemcpyDeviceToHost);
	for (int i=0; i<nb_sums; i++)
		std::cout << "sum ["  << i << "] = " << sums_cpu[i] << std::endl;
	// end debug

	if (!n_sums) return;
  cudaMalloc (&cumulative_sums, (n_sums+1) * sizeof(int));

	if (n_sums > 0) {
		std::cout << red << "call scan" << reset;
		scan (cumulative_sums, sums, blocks, n_sums);
		std::vector<int> res (n_sums+1);
		cudaMemcpy (res.data(), cumulative_sums, (n_sums+1) * sizeof(int), cudaMemcpyDeviceToHost);
		for (int i=0; i<=n_sums; i++)
			std::cout << "CUM sums = " << res[i] << std::endl;
//		add_no_offset<<<n_sums,blocks>>> (output, blocks, cumulative_sums, n_sums);

		std::vector<int> newsum (n_sums+1);
		cudaMemcpy (newsum.data(), cumulative_sums, (n_sums+1) * sizeof(int), cudaMemcpyDeviceToHost);
		for (int i=0; i<n_sums+1; i++)
			std::cout << green << "i = " << i << ": " << newsum[i] << reset;
	}

	add<<<n_sums+1,blocks>>> (output, blocks, cumulative_sums, n);

//	int* sum_of_sums;
//  cudaMalloc (&sum_of_sums, nb_cumulative_sums * sizeof(int));
//  prescan_large<<<nb_cumulative_sums, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (cumulative_sums, sums, THREADS_PER_BLOCK, nb_sums, sum_of_sums);

// debug
//	std::cout << "nb sums = "<< nb_sums << std::endl;
//	std::cout << "nb cum sums = "<< nb_cumulative_sums << std::endl;
//	std::vector<int> sumssums (nb_cumulative_sums);
//	cudaMemcpy (sumssums.data(), sum_of_sums, nb_cumulative_sums * sizeof(int), cudaMemcpyDeviceToHost);
//	for (int i=0; i<nb_cumulative_sums; i++)
//		std::cout << "sums i = " << i << " : " << sumssums[i] << std::endl;
// end debug

//  add_no_offset<<<nb_cumulative_sums,blocks>>> (cumulative_sums, blocks, sum_of_sums, nb_sums);
//  add<<<nb_sums,blocks>>> (output, blocks, cumulative_sums);

  cudaDeviceSynchronize();
//	cudaFree (sum_of_sums);
	cudaFree (cumulative_sums);
	cudaFree (sums);
}
