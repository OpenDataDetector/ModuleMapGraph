/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph_creator_new.cuh"

#include <sstream>
#include <iostream>

//=====GPU functions for graph creator=======================================

__global__ void print_value (int* vector, int pos)
{
  printf ("vector value at %d = %d \n", pos, vector[pos]);
}

__global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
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

namespace detail {

inline void cudaAssert(cudaError_t code, const char *file, int line) {
  if (code != cudaSuccess) {
    std::stringstream ss;
    ss << "CUDA error: " << cudaGetErrorString(code) << ", " << file << ":"
       << line;
    // throw std::runtime_error(ss.str());
    std::cout << ss.str() << std::endl;
  }
  cudaDeviceSynchronize();
}

}

#define CUDA_CHECK(ans) \
  { detail::cudaAssert((ans), __FILE__, __LINE__); }


//=====Private methods for graph creator=====================================




//-------------------------------------------------
template <class T>
void CUDA_graph_creator<T>::initialize (int device)
//-------------------------------------------------
{
  if (_module_map_dir.empty())
    throw std::invalid_argument ("Missing Module Map");

  size_t f, t;
  cudaDeviceReset();
  cudaSetDevice(device);
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: free memory " << f/pow(1024,3) << " Go / " << t/pow(1024,3) << "Go" << std::endl;

  module_map_triplet<T> module_map_triplet;
  module_map_triplet.read_TTree(_module_map_dir.c_str());
  if (!module_map_triplet)
    throw std::runtime_error("Cannot retrieve ModuleMap from " + _module_map_dir);

  _cuda_module_map_doublet.init (module_map_triplet);
  _cuda_module_map_doublet.HostToDevice();
  _cuda_module_map_triplet.init (module_map_triplet);
  _cuda_module_map_triplet.HostToDevice();

  std::cout << "# of modules = " << module_map_triplet.module_map().size() << std::endl;

  clock_t start_alloc, end_alloc;
  start_alloc = clock ();
  _nb_doublets = _cuda_module_map_doublet.size();
  int event_max_edges = 3000;
  CUDA_CHECK(cudaMalloc (&_cuda_nb_edges, _nb_doublets * sizeof(int)));
  CUDA_CHECK(cudaMalloc (&_cuda_edge_sum, (_nb_doublets+1) * sizeof(int)));
  CUDA_CHECK(cudaMalloc (&_cuda_module1_hits, _nb_doublets * event_max_edges * sizeof(int)));
  CUDA_CHECK(cudaMalloc (&_cuda_module2_hits, _nb_doublets * event_max_edges * sizeof(int)));
  end_alloc = clock ();
  std::cout << cyan << "cpu time for memory allocation: " << (long double)(end_alloc - start_alloc) / CLOCKS_PER_SEC << reset;
}



//---------------------------------------------------------------------------------------------------
template <class T>
CUDA_graph_creator<T>::CUDA_graph_creator (int blocks, int device, const std::string &module_map_dir)
//---------------------------------------------------------------------------------------------------
{
  _blocks = blocks;
  _module_map_dir = module_map_dir;

  _true_graph = false;
  _save_graph_graphml = false;
  _save_graph_npz = false;
  _save_graph_pyg = false;
  _save_graph_csv = false;
  _strip_hit_pair = false;
  _extra_features = false;

  // So this is savely deleted in case it is not initialized
  _cuda_TThits = nullptr;

  initialize (device);
}

//-------------------------------------------
template <class T>
CUDA_graph_creator<T>::~CUDA_graph_creator ()
//-------------------------------------------
{
  delete [] _cuda_TThits;
  CUDA_CHECK(cudaFree (_cuda_module2_hits));
  CUDA_CHECK(cudaFree (_cuda_module1_hits));
  CUDA_CHECK(cudaFree (_cuda_nb_edges));
  CUDA_CHECK(cudaFree (_cuda_edge_sum));
}

template <class T>
CUDA_edge_data<T> CUDA_graph_creator<T>::build(CUDA_hit_data<T> input_hits, int *cuda_hit_indice)
{
  dim3 block_dim = _blocks;
  int max_edges = 3000;

  // ------------------------------
  // compute hits decoration values
  // ------------------------------

  dim3 grid_dim = ((input_hits.size + block_dim.x - 1) / block_dim.x);
  //TTree_hits_constants<<<grid_dim,block_dim>>> (input_hits.size, input_hits.cuda_x, input_hits.cuda_y, input_hits.cuda_z, input_hits.cuda_R, input_hits.cuda_eta, input_hits.cuda_phi);
  //CUDA_CHECK(cudaGetLastError());
  //cudaDeviceSynchronize ();

  // ----------------------------------
  // memory allocation for hits + edges
  // ----------------------------------

  // ---------------------------------------------
  // loop over module doublets to kill connections
  // -------------------------
  grid_dim = ((_nb_doublets + block_dim.x - 1) / block_dim.x);
  doublet_cuts<T><<<grid_dim,block_dim>>> (_nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), input_hits.cuda_R, input_hits.cuda_z, input_hits.cuda_eta, input_hits.cuda_phi,
                                          _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                          _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                         cuda_hit_indice, TMath::Pi(), std::numeric_limits<T>::max(), _cuda_module1_hits, _cuda_module2_hits, _cuda_nb_edges, max_edges);
  CUDA_CHECK(cudaGetLastError());
  cudaDeviceSynchronize ();

  //----------------
  // sum nb of edges
  //----------------

  scan (_cuda_edge_sum, _cuda_nb_edges, _blocks, _nb_doublets);
  CUDA_CHECK(cudaGetLastError());
  
  //---------------------------------------------
  // reduce nb of hits and sort by hid id M2 hits
  //---------------------------------------------
  std::cout << "_nb_doublets: " << _nb_doublets << std::endl;

  int nb_doublet_edges;
  cudaMemcpy (&nb_doublet_edges, &(_cuda_edge_sum[_nb_doublets]), sizeof(int), cudaMemcpyDeviceToHost);

  int *cuda_reduced_M1_hits, *cuda_reduced_M2_hits;
  CUDA_CHECK(cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int)));
  CUDA_CHECK(cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int)));
  compact_stream<<<grid_dim,block_dim>>> (cuda_reduced_M1_hits, _cuda_module1_hits, _cuda_edge_sum, max_edges, _nb_doublets);
  CUDA_CHECK(cudaGetLastError());
  compact_stream<<<grid_dim,block_dim>>> (cuda_reduced_M2_hits, _cuda_module2_hits, _cuda_edge_sum, max_edges, _nb_doublets);
  CUDA_CHECK(cudaGetLastError());
  
  int *cuda_sorted_M2_hits;
  CUDA_CHECK(cudaMalloc (&cuda_sorted_M2_hits, nb_doublet_edges * sizeof(int)));
  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  std::cout << "grid_dim.x: " << grid_dim.x << "\n";
  std::cout << "block_dim.x: " << block_dim.x << "\n";
  std::cout << "nb_doublet_edges: " << nb_doublet_edges << std::endl;
  init_vector<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());
  grid_dim = ((_nb_doublets + block_dim.x - 1) / block_dim.x);
  std::cout << "grid_dim.x: " << grid_dim.x << "\n";
  std::cout << "block_dim.x: " << block_dim.x << "\n";
  std::cout << "_nb_doublets: " << _nb_doublets << std::endl;
  partial_quick_sort<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, cuda_reduced_M2_hits, _cuda_edge_sum, _nb_doublets);
  CUDA_CHECK(cudaGetLastError());

  // -----------------------------
  // build doublets geometric cuts
  // -----------------------------

  T *cuda_z0, *cuda_phi_slope, *cuda_deta, *cuda_dphi;
  CUDA_CHECK(cudaMalloc (&cuda_z0, nb_doublet_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&cuda_phi_slope, nb_doublet_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&cuda_deta, nb_doublet_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&cuda_dphi, nb_doublet_edges * sizeof(T)));
  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  hits_geometric_cuts<<<grid_dim,block_dim>>> (cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi, cuda_reduced_M1_hits, cuda_reduced_M2_hits, input_hits.cuda_R, input_hits.cuda_z, input_hits.cuda_eta, input_hits.cuda_phi, TMath::Pi(), std::numeric_limits<T>::max(), nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());

  CUDA_mask cuda_edge_tag (nb_doublet_edges);
  CUDA_CHECK(cudaMemset (cuda_edge_tag.cuda_mask(), 0, nb_doublet_edges * sizeof(bool)));

  cudaDeviceSynchronize();

  // -------------------------
  // loop over module triplets
  // -------------------------

  int nb_triplets = _cuda_module_map_triplet.size();
  grid_dim = ((nb_triplets + block_dim.x - 1) / block_dim.x);

  // NOTE this was previously passed from the outside
  int *cuda_vertices;
  CUDA_CHECK(cudaMalloc(&cuda_vertices, input_hits.size * sizeof(int)));
  CUDA_CHECK(cudaMemset (cuda_vertices, 0, input_hits.size * sizeof(int)));

  triplet_cuts<T><<<grid_dim,block_dim>>> (nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), input_hits.cuda_x, input_hits.cuda_y, input_hits.cuda_z, input_hits.cuda_R,
                                          cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
                                          _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                          _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                          _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                          _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                          _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                          TMath::Pi(), std::numeric_limits<T>::max(), cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, cuda_vertices, cuda_edge_tag.cuda_mask());
  CUDA_CHECK(cudaGetLastError());
  cudaDeviceSynchronize();

  //----------------
  // edges reduction
  //----------------

  int nb_graph_edges = cuda_edge_tag.scan (_blocks);

  CUDA_edge_data<T> edge_data;
  edge_data.size = nb_graph_edges;
  
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_M1_hits, nb_graph_edges * sizeof(int)));
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_M2_hits, nb_graph_edges * sizeof(int)));
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_deta, nb_graph_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_dphi, nb_graph_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_phi_slope, nb_graph_edges * sizeof(T)));

  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  compact_stream<<<grid_dim,block_dim>>> (edge_data.cuda_graph_M1_hits, cuda_reduced_M1_hits, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());
  compact_stream<<<grid_dim,block_dim>>> (edge_data.cuda_graph_M2_hits, cuda_reduced_M2_hits, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());
  compact_stream<<<grid_dim,block_dim>>> (edge_data.cuda_graph_deta, cuda_deta, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());
  compact_stream<<<grid_dim,block_dim>>> (edge_data.cuda_graph_dphi, cuda_dphi, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());
  compact_stream<<<grid_dim,block_dim>>> (edge_data.cuda_graph_phi_slope, cuda_phi_slope, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
  CUDA_CHECK(cudaGetLastError());

  //----------------
  // nodes reduction
  //----------------

  int nb_hits = input_hits.size;
  int *cuda_graph_vertices_sum;
  CUDA_CHECK(cudaMalloc (&cuda_graph_vertices_sum, (nb_hits+1) * sizeof(int)));
  scan (cuda_graph_vertices_sum, cuda_vertices, _blocks, nb_hits);
  CUDA_CHECK(cudaGetLastError());
  int nb_graph_hits;
  CUDA_CHECK(cudaMemcpy (&nb_graph_hits, &(cuda_graph_vertices_sum[nb_hits]), sizeof(int), cudaMemcpyDeviceToHost));

  // NOTE DON'T do it!
  // nodes.reduce (_cuda_TThits[event], cuda_graph_vertices_sum, nb_graph_hits, _blocks);

  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_dR, nb_graph_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_dz, nb_graph_edges * sizeof(T)));
  CUDA_CHECK(cudaMalloc (&edge_data.cuda_graph_r_phi_slope, nb_graph_edges * sizeof(T)));
  grid_dim = ((nb_graph_edges + block_dim.x - 1) / block_dim.x);
  edge_features<<<grid_dim,_blocks>>> (edge_data.cuda_graph_dR, edge_data.cuda_graph_dz, edge_data.cuda_graph_r_phi_slope, edge_data.cuda_graph_M1_hits, edge_data.cuda_graph_M2_hits, cuda_graph_vertices_sum, input_hits.cuda_R, input_hits.cuda_z, edge_data.cuda_graph_phi_slope, TMath::Pi(), std::numeric_limits<T>::max(), nb_graph_edges);
  CUDA_CHECK(cudaGetLastError());

  CUDA_CHECK(cudaFree (cuda_graph_vertices_sum));
  CUDA_CHECK(cudaFree (cuda_dphi));
  CUDA_CHECK(cudaFree (cuda_deta));
  CUDA_CHECK(cudaFree (cuda_phi_slope));
  CUDA_CHECK(cudaFree (cuda_z0));
  CUDA_CHECK(cudaFree (cuda_sorted_M2_hits));
  CUDA_CHECK(cudaFree (cuda_reduced_M2_hits));
  CUDA_CHECK(cudaFree (cuda_reduced_M1_hits));

  return edge_data;
}

#undef CUDA_CHECK

