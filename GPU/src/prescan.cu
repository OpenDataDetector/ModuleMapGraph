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

__global__ void print_vector_int (int* vector, int start, int end)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;

  for (int i=start; i<end; i++)
    printf ("\033[1;46m %d \033[0m", vector[i]);

  printf ("\n");
}

__global__ void print_vector_int (int* vector, int size)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;

  for (int i=0; i<size; i++)
    printf ("\033[1;46m %d \033[0m", vector[i]);

  printf ("\n");
}

__global__ void convert_vector (int* vector, bool* vector2, int size)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
	if (i >= size) return;

  vector[i] = (int) vector2[i];
}

__global__ void convert_vector (int* vector, int* vector2, int size)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
	if (i >= size) return;

  vector[i] = vector2[i];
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

	temp[ai + bankOffsetA] = input[blockOffset + ai];
	temp[bi + bankOffsetB] = input[blockOffset + bi];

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
		__threadfence();
		sums[blockID] = partial_sum;
	}
}

/*
//------------------------------------------------------------------------------------
template <class I>
__global__ void prescan_large (int *output, I *input, int size, int *sums, int blocks)
//------------------------------------------------------------------------------------
{
	extern __shared__ int temp[];

	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * blocks;
	int partial_sum;
	if (blockOffset + threadID > size) return;

	int ai = threadID;
	int bi = threadID + (blocks / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET (ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET (bi);

	temp[ai + bankOffsetA] = input[blockOffset + ai];
	temp[bi + bankOffsetB] = input[blockOffset + bi];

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
		__threadfence();
		sums[blockID] = partial_sum;
	}
}
*/

//--------------------------------------------------------
template <class I>
__global__ void scan_sum (int *output, I *input, int size)
//--------------------------------------------------------
{
	int i = blockIdx.x * blockDim.x + threadIdx.x;
	printf ("thread = %d \n", i);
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

//------------------------------------------------------------
template <class I>
void recursive_scan (int *output, I *input, int blocks, int n)
//------------------------------------------------------------
{
  int *sums;
  int nb_blocks_input = (n + blocks - 1) / blocks; // = nb of elements for 'sums'
	int nb_blocks_subsums = (nb_blocks_input + blocks - 1) / blocks; // nb of blocks to store 'sums'
	std::cout << green << "nb blocks input = " << nb_blocks_input << reset;
	std::cout << green << "nb blocks sub sums = " << nb_blocks_subsums << reset;
  cudaMalloc (&sums, nb_blocks_subsums * blocks * sizeof(int));
	cudaMemset (sums, 0, nb_blocks_subsums * blocks * sizeof(int));

GPU_ERROR_CHECK (cudaGetLastError());
  prescan_large<<<nb_blocks_input, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, n, sums, THREADS_PER_BLOCK);
GPU_ERROR_CHECK (cudaGetLastError());

  int n_sums = n / blocks;
GPU_ERROR_CHECK (cudaGetLastError());

	if (nb_blocks_input > 1) {
//	if (n_sums) {
		int nbsub_sums = (nb_blocks_input + blocks) / blocks; // output size for 'cumulative_sums' = input size for 'sums' + 1
		int *cumulative_sums;
//		cudaMalloc (&cumulative_sums, nbsub_sums * blocks * sizeof(int));
//    cudaMemset (cumulative_sums, 0, nbsub_sums * blocks * sizeof(int));
		cudaMalloc (&cumulative_sums, (nb_blocks_subsums * blocks + 1) * sizeof(int));
		cudaMemset (cumulative_sums, 0, (nb_blocks_subsums * blocks + 1) * sizeof(int));
		GPU_ERROR_CHECK (cudaGetLastError());
	if (nb_blocks_subsums > 1)
//		recursive_scan (cumulative_sums, sums, blocks, n_sums);
//		recursive_scan (cumulative_sums, sums, blocks, n_sums);
		recursive_scan (cumulative_sums, sums, blocks, nb_blocks_input);
	else
		scan_sum<<<1,1>>> (cumulative_sums, sums, nb_blocks_input);
GPU_ERROR_CHECK (cudaGetLastError());
		add<<<n_sums+1,blocks>>> (output, blocks, cumulative_sums, n);
GPU_ERROR_CHECK (cudaGetLastError());
		cudaFree (cumulative_sums);
	}

	cudaFree (sums);
}

//------------------------------------------------------------
template <class I>
void single_scan (int *output, I *input, int blocks, int n)
//------------------------------------------------------------
{
  int *sums;
  int nb_sums = (n + blocks - 1) / blocks;
//  cudaMalloc (&sums, nb_sums * sizeof(int));
  int nb_blocks_input = (n + blocks - 1) / blocks; // = # of elements for 'sums'
	int nb_blocks_subsums = (nb_blocks_input + blocks - 1) / blocks;
	std::cout << green << "nb blocks input = " << nb_blocks_input << reset;
	std::cout << green << "nb blocks sub sums = " << nb_blocks_subsums << reset;
  cudaMalloc (&sums, nb_blocks_subsums * blocks * sizeof(int));
	cudaMemset (sums, 0, nb_blocks_subsums * blocks * sizeof(int));

GPU_ERROR_CHECK (cudaGetLastError());
  prescan_large<<<nb_sums, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, n, sums, THREADS_PER_BLOCK);
GPU_ERROR_CHECK (cudaGetLastError());
	add<<<nb_sums+1,blocks>>> (output, blocks, sums, n); // decaler de 1 dans add sums size = input size
}

/*
//------------------------------------------------------------
template <class I>
void recursive_scan (int *output, I *input, int blocks, int n)
//------------------------------------------------------------
{
  int *sums;
  int nb_blocks_input = (n + blocks - 1) / blocks;
	int nb_blocks_subsums = (nb_blocks_input + blocks - 1) / blocks;
  cudaMalloc (&sums, nb_blocks_subsums * blocks * sizeof(int));
	cudaMemset (sums, 0, nb_blocks_subsums * blocks * sizeof(int));

	std::cout << "n = " << n << std::endl;
	std::cout << "nb blocks = " << nb_blocks_input << std::endl;
	std::cout << "nb blocks sums = " << nb_blocks_subsums << std::endl;
	std::cout << "---------" << std::endl;

	prescan_large	<<<nb_blocks_input, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, n, sums, blocks);

	if (nb_blocks_input > 1) {
//		int nsub_sums = (nb_blocks_subsums + blocks - 1) / blocks;
		int nsub_sums = (nb_blocks_input + blocks) / blocks; // output size = input size + 1
		int nb_blocks_cumulative_sums = (nsub_sums + blocks - 1) / blocks;
		std::cout << "nsub sums = " << nsub_sums << std::endl;
		std::cout << "nb cumulative sums blocks = " << nb_blocks_cumulative_sums << std::endl;
		std::cout << "*********" << std::endl;
		int *cumulative_sums;
//	  cudaMalloc (&cumulative_sums, nb_blocks_cumulative_sums * blocks * sizeof(int));
	  cudaMalloc (&cumulative_sums, nsub_sums * blocks * sizeof(int));
		if (nb_blocks_subsums > 1) {
			print_vector_int<<<1,1>>> (sums, nb_blocks_input-1);
			print_vector_int<<<1,1>>> (sums, 1023);
			recursive_scan (cumulative_sums, sums, blocks, nb_blocks_input);
			print_vector_int<<<1,1>>> (cumulative_sums, 0, nb_blocks_input);	
		}
		else
			scan_sum<<<1,1>>> (cumulative_sums, sums, nb_blocks_input);
//		add<<<nb_blocks_input,blocks>>> (output, blocks, cumulative_sums, n);
		cudaFree (cumulative_sums);
	}

	cudaFree (sums);
	std::cout << "---------------end recursive can---------------" << std::endl;
}
*/

//-------------------------------------------------
template <class I>
int scan (int *output, I *input, int blocks, int n)
//-------------------------------------------------
{
	int sum;
//	if (n < blocks*blocks) single_scan (output, input, blocks, n);
	recursive_scan (output, input, blocks, n);
	cudaMemcpy (&sum, &output[n], sizeof (int), cudaMemcpyDeviceToHost);
	cudaDeviceSynchronize();
	std::cout << green << "max elements = " << sum << reset;

	return sum;
}

//-------------------------------------------------------------------------------
template <class I>
__global__ void prescan_large_debug (int *output, I *input, int size, int *sums, int blocks)
//-------------------------------------------------------------------------------
{
	extern __shared__ int temp[];

	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * blocks;
	int partial_sum;
	if (blockOffset + threadID > size) return;

	int ai = threadID;
	int bi = threadID + (blocks / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET (ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET (bi);

	temp[ai + bankOffsetA] = input[ai];
	temp[bi + bankOffsetB] = input[bi];

/*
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
//		__threadfence();
		sums[blockID] = partial_sum;
	}
		*/
}

//------------------------------------------------------------
template <class I>
void recursive_scan_debug (int *output, I *input, int blocks, int n)
//------------------------------------------------------------
{
  int nb_sums = (n + blocks - 1) / blocks;
  int nb_sums2 = (nb_sums + blocks - 1) / blocks;

	int *sums;
//	cudaMalloc (&sums, nb_sums * sizeof(int));
	cudaMalloc (&sums, nb_sums2 * blocks * sizeof(int));
	// cudamemset sums -> 0

	int *int_input;
	std::cout << "n = " << n << std::endl;
	std::cout << "nb sums = " << nb_sums << std::endl;
GPU_ERROR_CHECK (cudaGetLastError());
//cudaMalloc (&int_input, n * sizeof(int));
//	convert_vector<<<nb_sums,blocks>>> (int_input, input, n);

GPU_ERROR_CHECK (cudaGetLastError());
	prescan_large<<<nb_sums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, n, sums, blocks);
GPU_ERROR_CHECK (cudaGetLastError());
//cudaFree (int_input);

	int *sums2;
  cudaMalloc (&sums2, nb_sums2 * sizeof(int));
	int *cumulative_sums;
	cudaMalloc (&cumulative_sums, (nb_sums+1) * sizeof(int));
	GPU_ERROR_CHECK (cudaGetLastError());
	prescan_large<<<nb_sums2, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (cumulative_sums, sums, nb_sums, sums2, blocks);
	GPU_ERROR_CHECK (cudaGetLastError());

	int *cumulative_sums2;
	cudaMalloc (&cumulative_sums2, (nb_sums2+1) * sizeof(int));

	//	scan_sum<<<1,1>>> (cumulative_sums, sums, nb_sums);
	print_vector_int<<<1,1>>> (sums2, nb_sums2);
	scan_sum<<<1,1>>> (cumulative_sums2, sums2, nb_sums2);
	print_vector_int<<<1,1>>> (cumulative_sums2, nb_sums2+1);
	add<<<nb_sums2,blocks>>> (cumulative_sums, blocks, cumulative_sums2, nb_sums);
	cudaFree (cumulative_sums2);
	cudaFree (sums2);

	add<<<nb_sums,blocks>>> (output, blocks, cumulative_sums, n);
	cudaFree (cumulative_sums);
	cudaFree (sums);

/*	int *sums;
  int n_sums = (n + blocks - 1) / blocks;
	cudaMalloc (&sums, n_sums * sizeof(int));

	int nb_loops = 0;
	for (int nb = blocks; nb <= n; nb*=blocks, nb_loops++);
	std::cout << "nb loops = " << nb_loops << std::endl;

	int nb_sums [nb_loops+1];
	nb_sums[0] = n;
	for (int i=1; i<=nb_loops; i++)
		nb_sums[i] = (nb_sums[i-1] + blocks - 1) / blocks;

	for (int i=0; i<=nb_loops; i++)
		std::cout << "sum = " << nb_sums[i] << std::endl;

	int **input_sums;
	input_sums = new int* [nb_loops];
	for (int nb=0; nb<=nb_loops; nb++)
		cudaMalloc (&input_sums[nb], nb_sums[nb+1] * sizeof(int));

		GPU_ERROR_CHECK (cudaGetLastError());
		prescan_large<<<nb_sums[1], blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, blocks, n, sums); // blocks < nb_sums[1] < k * blocks << blocks*blocks
		GPU_ERROR_CHECK (cudaGetLastError());

	int **output_sums;
	output_sums = new int* [nb_loops];
	for (int nb=0; nb<nb_loops; nb++)
		cudaMalloc (&output_sums[nb], nb_sums[nb+1] * sizeof(int));

//	n_sums = (nb_sums[1] + blocks - 1) / blocks;
//	std::cout << "value for n_sums = " << n_sums << " vs " << nb_sums[2] << std::endl;

	int nsums = (n_sums + blocks - 1) / blocks;
	std::cout << "value for n_sums = " << n_sums << " vs " << nb_sums[1] << std::endl;
int *cumulative_sums, *new_sums;
	cudaMalloc (&cumulative_sums, (n_sums+1) * sizeof(int));
	cudaMalloc (&new_sums, nsums * sizeof(int));
	GPU_ERROR_CHECK (cudaGetLastError());
//	prescan_large<<<nsums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (cumulative_sums, sums, blocks, n_sums, new_sums);
	GPU_ERROR_CHECK (cudaGetLastError());
//	prescan_large<<<n_sums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output_sums[0], input_sums[0], blocks, n, input_sums[1]);
//	for (int nb=0; nb<nb_loops-1; nb++) {
//		int n_sums = nb_sums[nb+2]; // n_sums < blocks
//		prescan_large<<<n_sums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output_sums[nb], input_sums[nb], blocks, n, input_sums[nb+1]);
//	}

	//		cudaMalloc (&sums, nb_sums * sizeof(int));
// value of nb_sums[nb+3] ?????? does not exit => no prescan
		/*
	if (nb_loops > 1)

	cudaMalloc (&sums, nb_sums * sizeof(int));
	prescan_large<<<nb_sums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, blocks, n, sums);


	for (int nb=1; nb<nb_loops; nb++)
		cudaMalloc (&output_sums[nb], nb_sums[nb] * sizeof(int));


GPU_ERROR_CHECK (cudaGetLastError());
//	prescan_large<<<nb_sums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (output, input, blocks, n, sums);
//	print_vector<<<1,1>>> (sums, nb_sums);
GPU_ERROR_CHECK (cudaGetLastError());

//	int n_sums = (n-1) / blocks + 1;
	int n_sums = (n + blocks - 1) / blocks;
GPU_ERROR_CHECK (cudaGetLastError());
std::cout << "nb remaining sums = " << n_sums << std::endl;
std::cout << "blocks = " << blocks << std::endl;

//	if (nb_sums > blocks) {
//		int *cumulative_sums;
//	  cudaMalloc (&cumulative_sums, (nb_sums+1) * sizeof(int));
//GPU_ERROR_CHECK (cudaGetLastError());
//		if (nb_sums >= blocks) {
//			std::cout << "call recursive scan" << std::endl;
//			recursive_scan_debug (cumulative_sums, sums, blocks, nb_sums);
//		int *new_sums;
//		cudaMalloc (&new_sums, n_sums * sizeof(int));
//		prescan_large<<<nb_sums, blocks, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (cumulative_sums, sums, blocks, nb_sums, new_sums);
//		}
//		else {
//			std::cout << "call scan sum" << std::endl;
//			scan_sum<<<1,1>>> (cumulative_sums, sums, nb_sums);
//		}
GPU_ERROR_CHECK (cudaGetLastError());
//		add<<<nb_sums,blocks>>> (output, blocks, cumulative_sums, n);
//		cudaFree (cumulative_sums);
//	}
*/
/*
GPU_ERROR_CHECK (cudaGetLastError());
	for (int nb=1; nb<nb_loops; nb++)
		cudaFree (output_sums[nb]);
	delete output_sums;
	for (int nb=0; nb<=nb_loops; nb++)
		cudaFree (input_sums[nb]);
	delete input_sums;

	cudaFree (sums);
	*/
	std::cout << "end scan" << std::endl;
}

//-------------------------------------------------
template <class I>
int scan_debug (int *output, I *input, int blocks, int n)
//-------------------------------------------------
{
	int sum = 0;
	recursive_scan_debug (output, input, blocks, n);
	cudaMemcpy (&sum, &output[n], sizeof (int), cudaMemcpyDeviceToHost);
	cudaDeviceSynchronize();

	return sum;
}
