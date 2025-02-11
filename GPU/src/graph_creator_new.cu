/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph_creator_new.cuh"

#include <cuda_runtime_api.h>
#include <cuda.h>

#include <algorithm>
#include <sstream>
//=====GPU functions for graph creator=======================================

__global__ void print_value (int* vector, int pos)
{
  printf ("vector value at %d = %d \n", pos, vector[pos]);
}


__global__ void print (bool* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}
__global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}
__global__ void print (float *vector, int size) {
  for (int i=0; i<size; ++i) 
		printf("%f ", vector[i]);
}
__global__ void print (uint64_t *vector, int size) {
  for (int i=0; i<size; ++i) 
		printf("%lu ", vector[i]);
}

//-------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void edge_features (T *dR, T *dz, T *r_phi_slope, int *M1_SP, int *M2_SP, int* vertices_sum, T *R, T *z, T *phi_slope, data_type2 pi, T max, int nb_edges)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges) return;

  int SP1 = M1_SP[i];
  int SP2 = M2_SP[i];
  T r_sum = 0.5 * (R[SP1] + R[SP2]);
  dR[i] = R[SP2] - R[SP1];
  dz[i] = z[SP2] - z[SP1];
  M1_SP[i] = vertices_sum[SP1];
  M2_SP[i] = vertices_sum[SP2];

  if (dR)
    r_phi_slope[i] = r_sum * phi_slope[i];
  else
    r_phi_slope[i] = phi_slope[i];
}

//=====Private methods for graph creator=====================================

//=====Public methods for graph creator======================================


template <class T>
CUDA_graph_creator<T>::CUDA_graph_creator (int blocks, int device, const std::string &module_map_dir, std::size_t min_N_hits,
                                           std::pair<T,T> pt_cut, std::optional<std::pair<T,T>> phi_slice,
                                           std::optional<std::pair<T,T>>eta_cut, bool extra_features, bool strip_hit_pair,  std::string input_strip_modules) :
  _module_map_dir(module_map_dir), _min_N_hits(min_N_hits), _strip_hit_pair(strip_hit_pair), _extra_features(extra_features)
{
  _true_graph = false;
  _min_pt = pt_cut.first;
  _max_pt = pt_cut.second;

  _phi_slice = phi_slice.has_value();
  if(phi_slice) {
    _phi_slice_cut1 = phi_slice->first;
    _phi_slice_cut2 = phi_slice->second;
  }

  _eta_region = eta_cut.has_value();
  if(eta_cut) {
    _eta_cut1 = eta_cut->first;
    _eta_cut2 = eta_cut->second;
  }

  if (_strip_hit_pair) {
    _strip_module_DB = strip_module_DB<data_type2>(input_strip_modules);
    _extra_features = true;
  }

  if( blocks <= 0 ) {
    throw std::invalid_argument("number of CUDA blocks must be positive");
  }
  _blocks = blocks;

  size_t f, t;
  cudaDeviceReset();
  cudaSetDevice(device);
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: free memory " << f/pow(1024,3) << " Go / " << t/pow(1024,3) << "Go" << std::endl;

  if (_module_map_dir.empty()) throw std::invalid_argument ("Missing Module Map");

  module_map_triplet<T> module_map_triplet;
  module_map_triplet.read_TTree(_module_map_dir.c_str());
  if (!module_map_triplet)
    throw std::runtime_error("Cannot retrieve ModuleMap from " + _module_map_dir);

  _cuda_module_map_doublet = CUDA_module_map_doublet<T> (module_map_triplet);
  _cuda_module_map_doublet.HostToDevice();
  _cuda_module_map_triplet = CUDA_module_map_triplet<T> (module_map_triplet);
  _cuda_module_map_triplet.HostToDevice();

  std::cout << "# of modules = " << module_map_triplet.module_map().size() << std::endl;

  	std::size_t stack_size;
	cudaDeviceGetLimit(&stack_size, cudaLimitStackSize);
	//std::cout << "stack_size: " << stack_size << std::endl;

	if ( auto env = std::getenv("MMG_STACK_FACTOR"); env != nullptr ) {
	  auto f = std::atoi(env);
		cudaDeviceSetLimit(cudaLimitStackSize, f*stack_size);

	std::size_t nstack_size;
	cudaDeviceGetLimit(&nstack_size, cudaLimitStackSize);
	//std::cout << "new = stack_size: " << nstack_size << std::endl;
	}
}


#if 1
#define CUDA_PRINTV(ptr, size) \
	std::cout << #ptr << ": "; \
  cudaDeviceSynchronize(); \
	print<<<1,1>>>(ptr, size); \
  cudaDeviceSynchronize(); \
	std::cout << std::endl; 
#else
#define CUDA_PRINTV(ptr, size) /*nothing*/
#endif

#if 0
inline void gpuAssert(cudaError_t code, const char *file, int line)
{
   if (code != cudaSuccess) 
   {
	 		std::stringstream ss;
			ss << "CUDA error: " << cudaGetErrorString(code) << ", " << file << ":" << line;
   		//throw std::runtime_error(ss.str());
	 		std::cout << ss.str() << std::endl;
	 }
   cudaDeviceSynchronize();
}
#endif

#if 1
#define GPU_ERROR_CHECK(ans) { gpuAssert((ans), __FILE__, __LINE__); }
#else 
#define GPU_ERROR_CHECK(ans) /*nothing*/
#endif

template<typename T>
CUDA_edge_data<T> CUDA_graph_creator<T>::build(CUDA_hit_data<T> cuda_TThits, int *cuda_hit_indice)
{
  auto lastError = cudaGetLastError();
  dim3 block_dim = _blocks;

  // ----------------------------------
  // memory allocation for hits + edges
  // ----------------------------------
  int nb_doublets = _cuda_module_map_doublet.size();
  int *cuda_M1_hits, *cuda_M2_hits;
  GPU_ERROR_CHECK(cudaMalloc(&cuda_M1_hits, nb_doublets * _max_edges * sizeof(int)));
  GPU_ERROR_CHECK(cudaMalloc(&cuda_M2_hits, nb_doublets * _max_edges * sizeof(int)));

  int *cuda_nb_edges;
  GPU_ERROR_CHECK(cudaMalloc(&cuda_nb_edges, nb_doublets * sizeof(int)));

  // ---------------------------------------------
  // loop over module doublets to kill connections
  // ---------------------------------------------
  CUDA_PRINTV(cuda_TThits.cuda_R, 10);
  CUDA_PRINTV(cuda_TThits.cuda_phi, 10);
  CUDA_PRINTV(cuda_TThits.cuda_eta, 10);
  CUDA_PRINTV(cuda_TThits.cuda_z, 10);
  CUDA_PRINTV(cuda_hit_indice, 10);


  dim3 grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
  doublet_cuts<T><<<grid_dim,block_dim>>> (nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), cuda_TThits.cuda_R, cuda_TThits.cuda_z, cuda_TThits.cuda_eta, cuda_TThits.cuda_phi,
                                          _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                          _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                          cuda_hit_indice, TMath::Pi(), std::numeric_limits<T>::max(), cuda_M1_hits, cuda_M2_hits, cuda_nb_edges, _max_edges);
  GPU_ERROR_CHECK( cudaGetLastError() );
  cudaDeviceSynchronize ();

  CUDA_PRINTV(cuda_nb_edges, 10)
  CUDA_PRINTV(cuda_M1_hits, 10)
  //----------------
  // sum nb of edges
  //----------------


  int *cuda_edge_sum;
  GPU_ERROR_CHECK(cudaMalloc (&cuda_edge_sum, (nb_doublets+1) * sizeof(int)));
  scan (cuda_edge_sum, cuda_nb_edges, _blocks, nb_doublets);

  //---------------------------------------------
  // reduce nb of hits and sort by hid id M2 hits
  //---------------------------------------------

  int nb_doublet_edges{};
  GPU_ERROR_CHECK(cudaMemcpy(&nb_doublet_edges, &(cuda_edge_sum[nb_doublets]), sizeof(int), cudaMemcpyDeviceToHost));
  std::cout << "nb_doublet_edges: " << nb_doublet_edges << std::endl;

  int *cuda_reduced_M1_hits, *cuda_reduced_M2_hits;
  GPU_ERROR_CHECK(cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int)));
  GPU_ERROR_CHECK(cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int)));
  compact_stream<<<grid_dim,block_dim>>> (cuda_reduced_M1_hits, cuda_M1_hits, cuda_edge_sum, _max_edges, nb_doublets);
  GPU_ERROR_CHECK( cudaGetLastError() );
  compact_stream<<<grid_dim,block_dim>>> (cuda_reduced_M2_hits, cuda_M2_hits, cuda_edge_sum, _max_edges, nb_doublets);
  GPU_ERROR_CHECK( cudaGetLastError() );

  int *cuda_sorted_M2_hits;
  GPU_ERROR_CHECK(cudaMalloc(&cuda_sorted_M2_hits, nb_doublet_edges * sizeof(int)));

  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  init_vector<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, nb_doublet_edges);
  GPU_ERROR_CHECK( cudaGetLastError() );

  grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
  partial_quick_sort<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, cuda_reduced_M2_hits, cuda_edge_sum, nb_doublets);
  GPU_ERROR_CHECK( cudaGetLastError() );


  // -----------------------------
  // build doublets geometric cuts
  // -----------------------------


  T *cuda_z0, *cuda_phi_slope, *cuda_deta, *cuda_dphi;
  GPU_ERROR_CHECK(cudaMalloc (&cuda_z0, nb_doublet_edges * sizeof(T)));
  GPU_ERROR_CHECK(cudaMalloc (&cuda_phi_slope, nb_doublet_edges * sizeof(T)));
  GPU_ERROR_CHECK(cudaMalloc (&cuda_deta, nb_doublet_edges * sizeof(T)));
  GPU_ERROR_CHECK(cudaMalloc (&cuda_dphi, nb_doublet_edges * sizeof(T)));
  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  hits_geometric_cuts<<<grid_dim,block_dim>>> (cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_TThits.cuda_R, cuda_TThits.cuda_z, cuda_TThits.cuda_eta, cuda_TThits.cuda_phi, TMath::Pi(), std::numeric_limits<T>::max(), nb_doublet_edges);
  GPU_ERROR_CHECK( cudaGetLastError() );
// free mem at the end

  CUDA_mask cuda_edge_tag (nb_doublet_edges);
  GPU_ERROR_CHECK(cudaMemset (cuda_edge_tag.cuda_mask(), 0, nb_doublet_edges * sizeof(bool)));

  cudaDeviceSynchronize();

  cudaDeviceSynchronize();

  // -------------------------
  // loop over module triplets
  // -------------------------
  CUDA_PRINTV(cuda_sorted_M2_hits, 10)
  int nb_triplets = _cuda_module_map_triplet.size();
  grid_dim = ((nb_triplets + block_dim.x - 1) / block_dim.x);
  
  // This was outside before
  int *cuda_vertices;
  GPU_ERROR_CHECK(cudaMalloc(&cuda_vertices, cuda_TThits.size * sizeof(int)));
  GPU_ERROR_CHECK(cudaMemset (cuda_vertices, 0, cuda_TThits.size * sizeof(int)));

  triplet_cuts<T><<<grid_dim,block_dim>>> (nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_TThits.cuda_x, cuda_TThits.cuda_y, cuda_TThits.cuda_z, cuda_TThits.cuda_R,
                                          cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
                                          _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                          _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                          _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                          _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                          _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                          TMath::Pi(), std::numeric_limits<T>::max(), cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, cuda_edge_sum, cuda_vertices, cuda_edge_tag.cuda_mask());
  GPU_ERROR_CHECK( cudaGetLastError() );
  CUDA_PRINTV(cuda_edge_tag.cuda_mask(), 20)
  cudaDeviceSynchronize();

  //----------------
  // edges reduction
  //----------------

  
  int nb_graph_edges = cuda_edge_tag.scan (_blocks);
  std::cout << "nb_graph_edges: " << nb_graph_edges << std::endl;

  int *cuda_graph_M1_hits, *cuda_graph_M2_hits;
  GPU_ERROR_CHECK(cudaMalloc (&cuda_graph_M1_hits, nb_graph_edges * sizeof(int)));
  GPU_ERROR_CHECK(cudaMalloc (&cuda_graph_M2_hits, nb_graph_edges * sizeof(int)));

  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  compact_stream<<<grid_dim,block_dim>>> (cuda_graph_M1_hits, cuda_reduced_M1_hits, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  GPU_ERROR_CHECK( cudaGetLastError() );
  compact_stream<<<grid_dim,block_dim>>> (cuda_graph_M2_hits, cuda_reduced_M2_hits, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  GPU_ERROR_CHECK( cudaGetLastError() );

  CUDA_PRINTV(cuda_graph_M1_hits, 10);
  CUDA_PRINTV(cuda_graph_M2_hits, 10);
  CUDA_PRINTV(cuda_graph_M1_hits+nb_graph_edges-10, 10);
  CUDA_PRINTV(cuda_graph_M2_hits+nb_graph_edges-10, 10);

  //----------------
  // nodes reduction
  //----------------

  int nb_hits = cuda_TThits.size;
  int *cuda_graph_vertices_sum;
  GPU_ERROR_CHECK(cudaMalloc (&cuda_graph_vertices_sum, (nb_hits+1) * sizeof(int)));
  scan (cuda_graph_vertices_sum, cuda_vertices, _blocks, nb_hits);
  GPU_ERROR_CHECK( cudaGetLastError() );
  int nb_graph_hits;
  GPU_ERROR_CHECK(cudaMemcpy (&nb_graph_hits, &(cuda_graph_vertices_sum[nb_hits]), sizeof(int), cudaMemcpyDeviceToHost));
  std::cout << "nb_graph_hits:" << nb_graph_hits << std::endl;

  uint64_t *cuda_graph_hitsID;
  GPU_ERROR_CHECK(cudaMalloc (&cuda_graph_hitsID, nb_graph_hits * sizeof(uint64_t)));

  grid_dim = ((nb_hits + block_dim.x - 1) / block_dim.x);
  compact_stream<<<grid_dim,block_dim>>> (cuda_graph_hitsID, cuda_TThits.cuda_hit_id, cuda_vertices, cuda_graph_vertices_sum, nb_hits);
  GPU_ERROR_CHECK( cudaGetLastError() );

  CUDA_PRINTV(cuda_graph_hitsID, 20);

  GPU_ERROR_CHECK(cudaDeviceSynchronize());

  //-------------------
  // free memory on GPU
  //-------------------

  /*cudaFree (cuda_graph_r_phi_slope);
  cudaFree (cuda_graph_dz);
  cudaFree (cuda_graph_dR);
  cudaFree (cuda_graph_phi_slope);
  cudaFree (cuda_graph_dphi);
  cudaFree (cuda_graph_deta);
  cudaFree (cuda_graph_M2_hits);
  cudaFree (cuda_graph_M1_hits);
  cudaFree (cuda_graph_phi);
  cudaFree (cuda_graph_eta);
  cudaFree (cuda_graph_z);
  cudaFree (cuda_graph_R);
  //cudaFree (cuda_graph_hitsID);*/
  GPU_ERROR_CHECK(cudaFree (cuda_graph_vertices_sum));
  /*cudaFree (cuda_dphi);
  cudaFree (cuda_deta);
  cudaFree (cuda_phi_slope);
  cudaFree (cuda_z0);*/
  GPU_ERROR_CHECK(cudaFree (cuda_sorted_M2_hits));
  GPU_ERROR_CHECK(cudaFree (cuda_reduced_M2_hits));
  GPU_ERROR_CHECK(cudaFree (cuda_reduced_M1_hits));
  GPU_ERROR_CHECK(cudaFree (cuda_edge_sum));
  GPU_ERROR_CHECK(cudaFree (cuda_nb_edges));
  GPU_ERROR_CHECK(cudaFree (cuda_M2_hits));
  GPU_ERROR_CHECK(cudaFree (cuda_M1_hits));
  GPU_ERROR_CHECK(cudaFree (cuda_vertices));

  GPU_ERROR_CHECK(cudaDeviceSynchronize());

  CUDA_edge_data<T> edge_data;
  edge_data.size = nb_graph_edges;
  edge_data.cuda_graph_M1_hits = cuda_graph_M1_hits;
  edge_data.cuda_graph_M2_hits = cuda_graph_M2_hits;

  edge_data.nb_graph_hits = nb_graph_hits;
  edge_data.cuda_graph_hit_id = cuda_graph_hitsID;
  
  return edge_data;
}
