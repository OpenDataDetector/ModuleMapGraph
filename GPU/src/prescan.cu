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

//-----------------------------------------------------
template <typename T>
__global__ void prescan (T *g_odata, T *g_idata, int n)
//-----------------------------------------------------
{
  extern __shared__ T temp[];  // allocated on invocation
  int thid = threadIdx.x;
  int offset = 1;

  temp[2*thid] = g_idata[2*thid]; // load input into shared memory
  temp[2*thid+1] = g_idata[2*thid+1];

  for (int d = n>>1; d > 0; d >>= 1) { // build sum in place up the tree
    __syncthreads();
    if (thid < d) {
      int ai = offset * (2*thid + 1) -1;
      int bi = offset * (2*thid + 2) -1;
      temp[bi] += temp[ai];
    }
    offset *= 2;
  }

  if (thid == 0) { temp[n - 1] = 0; } // clear the last element
  for (int d = 1; d < n; d *= 2) { // traverse down tree & build scan
      offset >>= 1;
      __syncthreads();
      if (thid < d) {
         int ai = offset * (2*thid+1)-1;
         int bi = offset * (2*thid+2)-1;
         T t = temp[ai];
         temp[ai] = temp[bi];
         temp[bi] += t;
      }
    }
  __syncthreads();
  g_odata[2*thid] = temp[2*thid]; // write results to device memory
  g_odata[2*thid+1] = temp[2*thid+1];
}


//-------------------------------------------------------------------------------
__global__ void prescan (int *output, int *input, int n, int powerOfTwo)
//-------------------------------------------------------------------------------
{
	extern __shared__ int temp[]; // allocated on invocation
	int threadID = threadIdx.x;

	int ai = threadID;
	int bi = threadID + (n / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET(ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET(bi);

	if (threadID < n) {
		temp[ai + bankOffsetA] = input[ai];
		temp[bi + bankOffsetB] = input[bi];
	}
	else {
		temp[ai + bankOffsetA] = 0;
		temp[bi + bankOffsetB] = 0;
	}

	int offset = 1;
	for (int d = powerOfTwo >> 1; d > 0; d >>= 1) { // build sum in place up the tree
		__syncthreads();
		if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET(ai);
			bi += CONFLICT_FREE_OFFSET(bi);

			temp[bi] += temp[ai];
		}
		offset *= 2;
	}

	if (threadID == 0)
		temp[powerOfTwo - 1 + CONFLICT_FREE_OFFSET(powerOfTwo - 1)] = 0; // clear the last element

	for (int d = 1; d < powerOfTwo; d *= 2) { // traverse down tree & build scan
		offset >>= 1;
		__syncthreads();
		if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET(ai);
			bi += CONFLICT_FREE_OFFSET(bi);

			int t = temp[ai];
			temp[ai] = temp[bi];
			temp[bi] += t;
		}
	}
	__syncthreads();

	if (threadID < n) {
		output[ai] = temp[ai + bankOffsetA];
		output[bi] = temp[bi + bankOffsetB];
	}
}

//-----------------------------------------------------------------------
__global__ void prescan_large (int *output, int *input, int n, int *sums, int printdata=0)
//-----------------------------------------------------------------------
{
	extern __shared__ int temp[];

	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * n;
	int partial_sum;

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
	__syncthreads();

	if (threadID == 0) {
		if (printdata==1) printf ("n-1 = %d, conflict = %d \n", n-1, CONFLICT_FREE_OFFSET(n - 1));
		sums[blockID] = temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)];
		partial_sum = temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)];
		if (printdata == 1) printf ("blockID = %d sumI = %d %d %d \n", blockID, sums[0], sums[1], sums[2]);
		temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)] = 0;
		if (printdata == 1) printf ("blockID = %d sumF = %d %d %d \n", blockID, sums[0], sums[1], sums[2]);
	}

	for (int d = 1; d < n; d *= 2) { // traverse down tree & build scan
		offset >>= 1;
		__syncthreads();
		if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET (ai);
			bi += CONFLICT_FREE_OFFSET (bi);

	if (threadID == 0)
		if (printdata == 1) printf ("blockID = %d sum I = %d %d %d \n", blockID, sums[0], sums[1], sums[2]);

			int t = temp[ai];
			temp[ai] = temp[bi];
			temp[bi] += t;
		}
	}
	__syncthreads();

	if (threadID == 0)
		if (printdata == 1) printf ("blockID = %d sum II = %d %d %d \n", blockID, sums[0], sums[1], sums[2]);

// write results to device memory
	output[blockOffset + ai] = temp[ai + bankOffsetA];
	output[blockOffset + bi] = temp[bi + bankOffsetB];

	if (threadID == 0) {
		if (printdata == 1) printf ("blockID = %d sum III = %d %d %d %d \n", blockID, sums[0], sums[1], sums[2], partial_sum);
		sums[blockID] = partial_sum;
	}
}



//-----------------------------------------------------------------------
__global__ void blocks_partial_sums (int *sums, int length, int* edge_indices)
//-----------------------------------------------------------------------
{
	int i = blockIdx.x * blockDim.x + threadIdx.x;
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * length;

//	printf ("blockID %d blockOffset %d threadID %d \n", blockID, blockOffset, threadID);
	sums[blockID+1] = edge_indices[length*i-1];
}


/*
//-----------------------------------------------------------------------
__global__ void prescan_large (int *output, int *input, int n, int *sums)
//-----------------------------------------------------------------------
{
	extern __shared__ int temp[];

	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * n;

	int ai = threadID;
	int bi = threadID + (n / 2);
	int bankOffsetA = CONFLICT_FREE_OFFSET(ai);
	int bankOffsetB = CONFLICT_FREE_OFFSET(bi);
	if (blockOffset + ai > 600*n) return;
	if (blockOffset + bi > 600*n) return;

	temp[ai + bankOffsetA] = input[blockOffset + ai];
	temp[bi + bankOffsetB] = input[blockOffset + bi];

	int offset = 1;
	for (int d = n >> 1; d > 0; d >>= 1) { // build sum in place up the tree
	  __syncthreads();
	  if (threadID < d) {
		int ai = offset * (2 * threadID + 1) - 1;
		int bi = offset * (2 * threadID + 2) - 1;
		ai += CONFLICT_FREE_OFFSET(ai);
		bi += CONFLICT_FREE_OFFSET(bi);

		temp[bi] += temp[ai];
	  }
    offset *= 2;
	}
	__syncthreads();

	if (threadID == 0) {
		sums[blockID] = temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)];
		temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)] = 0;
	}

	for (int d = 1; d < n; d *= 2) { // traverse down tree & build scan
		offset >>= 1;
		__syncthreads();
		if (threadID < d) {
			int ai = offset * (2 * threadID + 1) - 1;
			int bi = offset * (2 * threadID + 2) - 1;
			ai += CONFLICT_FREE_OFFSET(ai);
			bi += CONFLICT_FREE_OFFSET(bi);

			int t = temp[ai];
			temp[ai] = temp[bi];
			temp[bi] += t;
		}
	}
	__syncthreads();

	output[blockOffset + ai] = temp[ai + bankOffsetA];
	output[blockOffset + bi] = temp[bi + bankOffsetB];
}
*/

//-----------------------------------------------------
__global__ void add (int *output, int length, int *n) {
//-----------------------------------------------------
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * length;

	output[blockOffset + threadID] += n[blockID];
}

//-----------------------------------------------------
__global__ void add_no_offset (int *output, int length, int *n) {
//-----------------------------------------------------
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * length;
	if (!blockID) return;

	output[blockOffset + threadID] += n[blockID-1];
}
