/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024,2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include "graph_creator.cuh"

//=====GPU functions for graph creator=======================================

/*
__global__ void print_value (int* vector, int pos)
{
  printf ("vector value at %d = %d \n", pos, vector[pos]);
}

__global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}
*/

__global__ void check_vertex (int *input_vertices, int *output_vertices, int ivertex, int overtex, int nb_edges)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges) return;

  if ((input_vertices[i] == ivertex) && (output_vertices[i] == overtex))
    printf ("vertex found \n");
}

//------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void edge_features (T *dR, T *dz, T *r_phi_slope, int *M1_SP, int *M2_SP, int* vertices_sum, T *R, T *z, T *phi_slope, data_type2 pi, int nb_edges)
//------------------------------------------------------------------------------------------------------------------------------------------------------------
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

//------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::get_program_options (boost::program_options::variables_map& po_vm)
//------------------------------------------------------------------------------------------------------------
{
  _blocks = po_vm["gpu-nb-blocks"].as<int>();
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _output_dir = po_vm["output-dir"].as<std::string>();
  _true_graph = po_vm["give-true-graph"].as<bool>();
  _module_map_dir = po_vm["input-module-map"].template as<std::string>();
  _save_graph_graphml = po_vm["save-graph-on-disk-graphml"].as<bool>();
  _save_graph_npz = po_vm["save-graph-on-disk-npz"].as<bool>();
  _save_graph_pyg = po_vm["save-graph-on-disk-pyg"].as<bool>();
  _save_graph_csv = po_vm["save-graph-on-disk-csv"].as<bool>();
  _strip_hit_pair = po_vm["strip-hit-pair"].as<bool>();
  _extra_features = po_vm["extra-features"].as<bool>();
  _start_from = po_vm["restart-from"].as<int>();
  _end_at = po_vm["end-at"].as<int>();
  _loop_unrolling = po_vm["gpu-loop-unrolling"].as<bool>();
  assert (_end_at >= _start_from);

  if (_strip_hit_pair) {
    _strip_module_DB = strip_module_DB<data_type2>(po_vm["input-strip-modules"].as<std::string>());
    _extra_features = true;
  }
}

//-------------------------------------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::read_events (std::ifstream& hits_file, std::ifstream& particles_file, const std::string& pattern)
//-------------------------------------------------------------------------------------------------------------------------------------------
{
  std::string hits_filename, particles_filename;
  int count = 0;

  for (int i=0; !hits_file.eof() && !particles_file.eof() && i<_nb_events; i++) {
    hits_file >> hits_filename;
    particles_file >> particles_filename;
    if (hits_file.eof() || particles_file.eof() || (_end_at && (i<_start_from || i>_end_at))) continue;

//    std::string event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
    std::string event_id = extract_event_id (hits_filename, pattern);
    std::cout << green << "event location " << _events_dir + hits_filename << reset;
    std::cout << "Event ID = " << event_id << std::endl;

  // load event hits
    hits<T> hit_pts(_true_graph, _extra_features);
    TTree_hits<T> TThits (_true_graph, _extra_features);
    std::string file_extension = hits_filename.substr (hits_filename.length() - 4, hits_filename.length());
    if (file_extension == ".csv" ) {
      hit_pts.read_csv (_events_dir, hits_filename);
      TThits = hit_pts;
    }
    else if (file_extension == ".root")
      TThits.read (_events_dir + hits_filename);
    else
      throw std::invalid_argument("unknow extension for hit file: " + hits_filename);

    _cuda_hits[count].add_event (event_id, TThits, _cuda_module_map_doublet.module_map(), _blocks);
    _cuda_TThits[count++].add_event (event_id, TThits, _cuda_module_map_doublet.module_map());
    _event_id.push_back (event_id);
  }
  _nb_events = count;
}

//-----------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::initialize (int device)
//-----------------------------------------------------------------
{
  if (_module_map_dir.empty())
    throw std::invalid_argument ("Missing Module Map");

  size_t f, t;
  cudaDeviceReset();
  cudaSetDevice(device);
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: free memory " << f/pow(1024,3) << " Go / " << t/pow(1024,3) << "Go" << std::endl;

  module_map_triplet<module_map_type> module_map_triplet;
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
  cudaMalloc (&_cuda_nb_edges, _nb_doublets * sizeof(int));
  cudaMalloc (&_cuda_edge_sum, (_nb_doublets + 1) * sizeof(int));
  _sort_by_size.reserve (_nb_doublets);
  end_alloc = clock ();
  std::cout << cyan << "cpu time for memory allocation: " << (long double)(end_alloc - start_alloc) / CLOCKS_PER_SEC << reset;
}


//=====Public methods for graph creator======================================


//------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
CUDA_graph_creator<T,module_map_type>::CUDA_graph_creator (boost::program_options::variables_map &po_vm)
//------------------------------------------------------------------------------------------------------
{
  get_program_options (po_vm);
  initialize (po_vm["gpu-core"].as<int>());

  std::string event_filename_pattern = po_vm["input-filename-pattern"].as<std::string>();
  // log all hits events filenames
  std::string log_hits_filenames = "events-hits.txt";
  std::string cmd_hits = "ls " + _events_dir + "|grep " + event_filename_pattern + " |grep hits.* > " + log_hits_filenames;
  system(cmd_hits.c_str());
  cmd_hits = "ls " + _events_dir + "|grep " +  event_filename_pattern + " |grep truth.* >> " + log_hits_filenames;
  system(cmd_hits.c_str());

  // log all particles events filenames
  std::string log_particles_filenames = "events-particles.txt";
  std::string cmd_particles = "ls " + _events_dir + "|grep event |grep particles.* > " + log_particles_filenames;
  system (cmd_particles.c_str());

  // open files containing events filenames
  std::ifstream h_file(log_hits_filenames);
  if (h_file.fail())
    throw std::invalid_argument("Cannot open file " + log_hits_filenames);
  std::ifstream p_file(log_particles_filenames);
  if (p_file.fail())
    throw std::invalid_argument("Cannot open file " + log_particles_filenames);

  std::string hits_filename, particles_filename;

  std::string log_nb_events = "events_nb.txt";
  std::string cmd_nb_events = "wc -l " + log_hits_filenames + " > " + log_nb_events;
  system (cmd_nb_events.c_str());
  std::ifstream e_file (log_nb_events);
  e_file >> _nb_events;
  std::cout << red << "nb events = " << _nb_events << reset;
  e_file.close();

  clock_t start_loop, end_loop;
  start_loop = clock();
  _cuda_TThits = new CUDA_TTree_hits<T> [_nb_events];
  _cuda_hits = new CUDA_hits<T> [_nb_events];
  read_events (h_file, p_file, event_filename_pattern);
  end_loop = clock();
  std::cout << cyan << "cpu time for " << _nb_events << " events: " << (long double)(end_loop - start_loop) / CLOCKS_PER_SEC << reset;

  h_file.close();
  p_file.close();
}

//--------------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
CUDA_graph_creator<T,module_map_type>::CUDA_graph_creator (boost::program_options::variables_map &po_vm, bool nofiles)
//--------------------------------------------------------------------------------------------------------------------
{
  get_program_options (po_vm);
  initialize (po_vm["gpu-core"].as<int>());
}

//-------------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
CUDA_graph_creator<T,module_map_type>::CUDA_graph_creator (int blocks, int device, const std::string &module_map_dir)
//-------------------------------------------------------------------------------------------------------------------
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

  initialize (device);
}

//-----------------------------------------------------------
template <class T, class module_map_type>
CUDA_graph_creator<T,module_map_type>::~CUDA_graph_creator ()
//-----------------------------------------------------------
{
  delete [] _cuda_TThits;
  cudaFree (_cuda_edge_sum);
  cudaFree (_cuda_nb_edges);
}

//---------------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::build (CUDA_nodes<T>& nodes, CUDA_edges<T>& edges, CUDA_hits<T>& cuda_hits)
//---------------------------------------------------------------------------------------------------------------------
{
  clock_t start_timer, end_timer;
  clock_t start, end;
  clock_t start_deco, end_deco;
  clock_t start_count_edges, end_count_edges;
  clock_t start_doublets, end_doublets;
  clock_t start_sum, end_sum;
  clock_t start_geocuts, end_geocuts;
  clock_t start_triplets, end_triplets;
  clock_t start_reduction, end_reduction;
  clock_t start_free, end_free;
  clock_t start_memcpy, end_memcpy;

  start = clock();
//  std::cout << "nb of hits in event = " << size << std::endl;
//  std::cout << "nb blocks used = " << _blocks << std::endl;

  _event_id.push_back(cuda_hits.event_id());
  cudaDeviceSynchronize ();

  start_timer = clock ();
  dim3 block_dim = _blocks;

  // ------------------------------
  // compute hits decoration values
  // ------------------------------
cudaDeviceSynchronize();
GPU_ERROR_CHECK (cudaGetLastError());

  start_deco = clock ();
  dim3 grid_dim ((cuda_hits.size() + _blocks - 1) / _blocks);
  hits_constants<<<grid_dim,_blocks>>> (cuda_hits.cuda_R(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(), cuda_hits.cuda_x(), cuda_hits.cuda_y(), cuda_hits.cuda_z(), cuda_hits.size());
cudaDeviceSynchronize();
GPU_ERROR_CHECK (cudaGetLastError());
//  cuda_hits.decorations();
  cudaDeviceSynchronize ();
  end_deco = clock ();

  int nb_doublet_edges{};
  int *cuda_reduced_M1_hits{}, *cuda_reduced_M2_hits{};

  grid_dim = ((_nb_doublets + _blocks - 1) / _blocks);

  // ----------------------------------------
  // doublet cuts in the loop unrolling style
  // ----------------------------------------
  if (_loop_unrolling) {
    start_count_edges = clock();
    // Count the number of source-hits per doublet
    int *cuda_nb_src_hits_per_doublet = nullptr;
    cudaMalloc (&cuda_nb_src_hits_per_doublet, (_nb_doublets + 1) * sizeof(int));

    count_src_hits_per_doublet<<<grid_dim, block_dim>>> (cuda_nb_src_hits_per_doublet, _nb_doublets, _cuda_module_map_doublet.cuda_module1(), cuda_hits.cuda_hit_indice());

    thrust::exclusive_scan(thrust::device, cuda_nb_src_hits_per_doublet, cuda_nb_src_hits_per_doublet + _nb_doublets + 1, cuda_nb_src_hits_per_doublet);

    int sum_nb_src_hits_per_doublet{};
    cudaMemcpy (&sum_nb_src_hits_per_doublet, &cuda_nb_src_hits_per_doublet[_nb_doublets], sizeof(int), cudaMemcpyDeviceToHost);
    cudaDeviceSynchronize();

    if (! sum_nb_src_hits_per_doublet) {
      std::cout << "no edges, return" << std::endl;
      return;
    }

    int *cuda_edge_sum_per_src_hit;
    cudaMalloc (&cuda_edge_sum_per_src_hit, sizeof(int) * (sum_nb_src_hits_per_doublet + 1));

    // Count the number of edges while parallelizing over the source hits
    dim3 grid_dim_shpd = ((sum_nb_src_hits_per_doublet + block_dim.x - 1) / block_dim.x);

    count_doublet_edges_loop_unroll<T><<<grid_dim_shpd, block_dim>>> (cuda_edge_sum_per_src_hit,
                                                                      sum_nb_src_hits_per_doublet, _nb_doublets, cuda_nb_src_hits_per_doublet,
                                                                      _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                                                      cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                                                      _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(),
                                                                      _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                                                      cuda_hits.cuda_hit_indice(), std::numbers::pi_v<T>, epsilon<T>());

    // Extract the number of edges and copy to host
    thrust::exclusive_scan (thrust::device, cuda_edge_sum_per_src_hit, cuda_edge_sum_per_src_hit + sum_nb_src_hits_per_doublet + 1, cuda_edge_sum_per_src_hit);
    cudaMemcpyAsync (&nb_doublet_edges, &cuda_edge_sum_per_src_hit[sum_nb_src_hits_per_doublet], sizeof(int), cudaMemcpyDeviceToHost);
    cudaDeviceSynchronize();
    end_count_edges = clock();

    // Build the doublet edges
    start_doublets = clock();
    cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int));
    cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int));

    build_doublet_edges_loop_unroll<T><<<grid_dim_shpd, block_dim>>> (sum_nb_src_hits_per_doublet, _nb_doublets, cuda_nb_src_hits_per_doublet,
                                                                      _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                                                      cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                                                      _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(),
                                                                      _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                                                      cuda_hits.cuda_hit_indice(), cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_edge_sum_per_src_hit, std::numbers::pi_v<T>, epsilon<T>());

    // Build the prefix sum of the number of edges for the doublets
    doublet_edge_sum<<<grid_dim, block_dim>>> (_cuda_edge_sum, _nb_doublets, cuda_nb_src_hits_per_doublet, cuda_edge_sum_per_src_hit);
    cudaFree (cuda_edge_sum_per_src_hit);
    cudaFree (cuda_nb_src_hits_per_doublet);

    cudaDeviceSynchronize ();
    end_doublets = clock();
  }

  // -----------------------------------
  // Doublet cut without loop unrollilng
  // ----------------------------------- 

  else {

    // ------------------------------------
    // count the nb of edges on each module
    // ------------------------------------

    cudaDeviceSynchronize();
    start_count_edges = clock();

    count_edges<T><<<grid_dim,_blocks>>> (_cuda_nb_edges,
                                          _nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                          cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                          _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                          _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                          _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), 
                                          _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                          cuda_hits.cuda_hit_indice(), std::numbers::pi_v<T>, epsilon<T>());

    //  thrust_sort (_sort_by_size, _cuda_nb_edges, _nb_doublets, _blocks);
    nb_doublet_edges = scan (_cuda_edge_sum, _cuda_nb_edges, _blocks, _nb_doublets);
    cudaDeviceSynchronize();
    end_count_edges = clock();
  GPU_ERROR_CHECK (cudaGetLastError());

    // ---------------------------------------------
    // loop over module doublets to kill connections
    // ---------------------------------------------

    start_doublets = clock();
    cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int));
    cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int));

    doublet_cuts<T><<<grid_dim,block_dim>>> (cuda_reduced_M1_hits, cuda_reduced_M2_hits, _nb_doublets, //thrust::raw_pointer_cast(&_sort_by_size[0]),
                                            _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                            _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                            _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                            cuda_hits.cuda_hit_indice(), std::numbers::pi_v<T>, _cuda_edge_sum, epsilon<T>());

    cudaDeviceSynchronize ();
    end_doublets = clock();
  }
  GPU_ERROR_CHECK (cudaGetLastError());

  //-----------------------
  // sort by hid id M2 hits
  //-----------------------

  start_sum = clock ();
  int *cuda_sorted_M2_hits;
  cudaMalloc (&cuda_sorted_M2_hits, nb_doublet_edges * sizeof(int));
  grid_dim = (nb_doublet_edges + _blocks - 1) / _blocks;
  init_vector<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, nb_doublet_edges);
  grid_dim = ((_nb_doublets + _blocks - 1) / _blocks);
  partial_quick_sort<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, cuda_reduced_M2_hits, _cuda_edge_sum, _nb_doublets);
  end_sum = clock();

  // -----------------------------
  // build doublets geometric cuts
  // -----------------------------

  start_geocuts = clock();

  T *cuda_z0, *cuda_phi_slope, *cuda_deta, *cuda_dphi;
  cudaMalloc (&cuda_z0, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_phi_slope, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_deta, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_dphi, nb_doublet_edges * sizeof(T));
  grid_dim = (nb_doublet_edges + _blocks - 1) / _blocks;
  hits_geometric_cuts<<<grid_dim,block_dim>>> (cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(), std::numbers::pi_v<T>, nb_doublet_edges, epsilon<T>());

  CUDA_mask cuda_edge_tag (nb_doublet_edges);

  cudaDeviceSynchronize();
  end_geocuts = clock();
  GPU_ERROR_CHECK (cudaGetLastError());

  // -------------------------
  // loop over module triplets
  // -------------------------

  start_triplets = clock();
  int nb_triplets = _cuda_module_map_triplet.size();
  grid_dim = (nb_triplets + _blocks - 1) / _blocks;

  if (_loop_unrolling) {
 // Allocate memory for the number of hits per triplet
    int *cuda_src_hits_per_triplet = nullptr;
    cudaMalloc(&cuda_src_hits_per_triplet, (nb_triplets + 1) * sizeof(int));

    count_triplet_hits<<<grid_dim, block_dim>>>(
        nb_triplets, _cuda_module_map_triplet.cuda_module12_map(),
        _cuda_module_map_triplet.cuda_module23_map(), _cuda_edge_sum,
        cuda_src_hits_per_triplet);
    cudaDeviceSynchronize();

    // Perform prefix sum to get the offset for each triplet
    thrust::exclusive_scan(thrust::device, cuda_src_hits_per_triplet, cuda_src_hits_per_triplet + nb_triplets + 1, cuda_src_hits_per_triplet);

    int nb_src_hits_per_triplet_sum{};
    cudaMemcpyAsync(&nb_src_hits_per_triplet_sum,
                    &cuda_src_hits_per_triplet[nb_triplets],
                    sizeof(int), cudaMemcpyDeviceToHost);
    if (nb_src_hits_per_triplet_sum == 0) {
      std::cout << "no edges, return" << std::endl;
      return;
    }
  GPU_ERROR_CHECK (cudaGetLastError());

    dim3 grid_dim_shpt =
        ((nb_src_hits_per_triplet_sum + block_dim.x - 1) / block_dim.x);

    triplet_cuts_loop_unrolling<T><<<grid_dim_shpt, block_dim>>>(
        nb_src_hits_per_triplet_sum, nb_triplets, cuda_src_hits_per_triplet,
        _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_hits.cuda_x(),
        cuda_hits.cuda_y(), cuda_hits.cuda_z(), cuda_hits.cuda_R(), cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
        _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(),
        _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
        _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(),
        _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
        _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(),
        _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
        _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(),
        _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
        _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(),
        _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(), std::numbers::pi_v<T>,
        cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, cuda_hits.cuda_vertices(), cuda_edge_tag.cuda_mask(), epsilon<T>());
  }

 else
  triplet_cuts<T><<<grid_dim,block_dim>>> (cuda_hits.cuda_vertices(), cuda_edge_tag.cuda_mask(), nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_hits.cuda_x(), cuda_hits.cuda_y(), cuda_hits.cuda_z(), cuda_hits.cuda_R(),
                                          cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
                                          _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                          _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                          _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                          _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                          _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                          std::numbers::pi_v<T>, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, epsilon<T>());

  cudaDeviceSynchronize();
  end_triplets = clock();

  //----------------
  // nodes reduction
  //----------------

  start_reduction = clock();
  nodes.reduce (cuda_hits, _blocks);
  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());

  //----------------
  // edges reduction
  //----------------

  edges.reduce (cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_deta, cuda_dphi, cuda_phi_slope, cuda_edge_tag, cuda_hits, _blocks);
  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());

  int nb_graph_edges = edges.nb_edges();
  grid_dim = (nb_graph_edges + _blocks - 1) / _blocks;
  edge_features<<<grid_dim,_blocks>>> (edges.dR(), edges.dz(), edges.r_phi_slope(), edges.source(), edges.target(), cuda_hits.cuda_vertices_sum(), cuda_hits.cuda_R(), cuda_hits.cuda_z(), edges.phi_slope(), std::numbers::pi_v<T>, nb_graph_edges);

  cudaDeviceSynchronize();
  end_reduction = clock();

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);
  GPU_ERROR_CHECK (cudaGetLastError());

 //-------------------
  // free memory on GPU
  //-------------------

  start_free = clock();

  cudaFree (cuda_dphi);
  cudaFree (cuda_deta);
  cudaFree (cuda_phi_slope);
  cudaFree (cuda_z0);
  cudaFree (cuda_sorted_M2_hits);
  cudaFree (cuda_reduced_M2_hits);
  cudaFree (cuda_reduced_M1_hits);
  cudaDeviceSynchronize();
  end_free = clock();
  end = end_timer = clock();
  GPU_ERROR_CHECK (cudaGetLastError());

/*
  std::cout << "nb edges after MD cuts = " << nb_doublet_edges << std::endl;
  std::cout << "nb edges after MT cuts = " << nb_graph_edges << std::endl;

  std::cout << cyan << "cpu time for hits decorations: " << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to calculate the nb of edges: " << (long double)(end_count_edges - start_count_edges) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for doublets selection: " << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for sum edges: " << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for geometric cuts (doublets only): " << (long double)(end_geocuts - start_geocuts) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for geometric cuts (triplets only): " << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for reduction: " << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to free memory: " << (long double)(end_free - start_free) / CLOCKS_PER_SEC << reset;
  std::cout << magenta << "cpu time for global selection: " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
  std::cout << red << "cpu time for graph builder: " << (long double)(end - start_timer) / CLOCKS_PER_SEC << reset;
  std::cout << blue << "CUDA infos: used memory " << (total_memory - free_memory)/pow(1024,3) << " Go / " << total_memory/pow(1024,3) << "Go" << reset;
*/

  std::ofstream outfile;
  outfile.open("excel-data.txt", std::ios_base::app);
//  outfile.open("/scratch_ssd/chcollar/Tracking/excel-data.txt", std::ios_base::app);

  outfile << (long double)(end_timer - start_timer) / CLOCKS_PER_SEC << ","
            << nb_graph_edges << ","
            << nodes.nb_nodes() << ","
            << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << ","
            << (long double)(end_count_edges - start_count_edges) / CLOCKS_PER_SEC << ","
            << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << ","
            << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << ","
            << (long double)(end_geocuts - start_geocuts) / CLOCKS_PER_SEC << ","
            << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << ","
            << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << ","
            << (long double)(end_free - start_free) / CLOCKS_PER_SEC << ","
            << (total_memory - free_memory)/pow(1024,3)
            << std::endl;
  outfile.close();

  GPU_ERROR_CHECK (cudaGetLastError());
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::build (CUDA_nodes<T>& nodes, CUDA_edges<T>& edges, std::string eventID, uint64_t* hitID, uint64_t* moduleID, T* x, T* y, T* z, int size)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  CUDA_hits<T> cuda_hits (_cuda_module_map_doublet, hitID, moduleID, x, y, z, size, _blocks);
  build (nodes, edges, cuda_hits);

/*
  clock_t start_timer, end_timer;
  clock_t start, end;
  clock_t start_deco, end_deco;
  clock_t start_count_edges, end_count_edges;
  clock_t start_doublets, end_doublets;
  clock_t start_sum, end_sum;
  clock_t start_geocuts, end_geocuts;
  clock_t start_triplets, end_triplets;
  clock_t start_reduction, end_reduction;
  clock_t start_free, end_free;
  clock_t start_memcpy, end_memcpy;

  start = clock();
//  std::cout << "nb of hits in event = " << size << std::endl;
//  std::cout << "nb blocks used = " << _blocks << std::endl;

  _event_id.push_back (eventID);

  CUDA_hits<T> cuda_hits (_cuda_module_map_doublet, hitID, moduleID, x, y, z, size, _blocks);
  cudaDeviceSynchronize ();

  start_timer = clock ();
  dim3 block_dim = _blocks;

  // ------------------------------
  // compute hits decoration values
  // ------------------------------

  start_deco = clock ();
  dim3 grid_dim ((cuda_hits.size() + _blocks - 1) / _blocks);
  hits_constants<<<grid_dim,_blocks>>> (cuda_hits.cuda_R(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(), cuda_hits.cuda_x(), cuda_hits.cuda_y(), cuda_hits.cuda_z(), cuda_hits.size());
//  cuda_hits.decorations();
  cudaDeviceSynchronize ();
  end_deco = clock ();

  int nb_doublet_edges{};
  int *cuda_reduced_M1_hits{}, *cuda_reduced_M2_hits{};

  grid_dim = ((_nb_doublets + _blocks - 1) / _blocks);

  // ----------------------------------------
  // doublet cuts in the loop unrolling style
  // ----------------------------------------
  if (_loop_unrolling) {
    start_count_edges = clock();
    // Count the number of source-hits per doublet
    int *cuda_nb_src_hits_per_doublet;
    cudaMalloc (&cuda_nb_src_hits_per_doublet, sizeof(int) * (_nb_doublets + 1));

    count_src_hits_per_doublet<<<grid_dim, block_dim>>> (cuda_nb_src_hits_per_doublet, _nb_doublets, _cuda_module_map_doublet.cuda_module1(), cuda_hits.cuda_hit_indice());
    thrust::exclusive_scan(thrust::device, cuda_nb_src_hits_per_doublet, cuda_nb_src_hits_per_doublet + _nb_doublets + 1, cuda_nb_src_hits_per_doublet);

    int sum_nb_src_hits_per_doublet{};
    cudaMemcpy (&sum_nb_src_hits_per_doublet, &cuda_nb_src_hits_per_doublet[_nb_doublets], sizeof(int), cudaMemcpyDeviceToHost);
    cudaDeviceSynchronize();

    if (! sum_nb_src_hits_per_doublet) {
      std::cout << "no edges, return" << std::endl;
      return;
    }

    int *cuda_edge_sum_per_src_hit;
    cudaMalloc (&cuda_edge_sum_per_src_hit, sizeof(int) * (sum_nb_src_hits_per_doublet + 1));

    // Count the number of edges while parallelizing over the source hits
    dim3 grid_dim_shpd = ((sum_nb_src_hits_per_doublet + block_dim.x - 1) / block_dim.x);

    count_doublet_edges_loop_unroll<T><<<grid_dim_shpd, block_dim>>> (cuda_edge_sum_per_src_hit,
                                                                      sum_nb_src_hits_per_doublet, _nb_doublets, cuda_nb_src_hits_per_doublet,
                                                                      _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                                                      cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                                                      _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(),
                                                                      _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                                                      cuda_hits.cuda_hit_indice(), std::numbers::pi_v<T>, epsilon<T>());

    // Extract the number of edges and copy to host
    thrust::exclusive_scan (thrust::device, cuda_edge_sum_per_src_hit, cuda_edge_sum_per_src_hit + sum_nb_src_hits_per_doublet + 1, cuda_edge_sum_per_src_hit);
    cudaMemcpyAsync (&nb_doublet_edges, &cuda_edge_sum_per_src_hit[sum_nb_src_hits_per_doublet], sizeof(int), cudaMemcpyDeviceToHost);
    cudaDeviceSynchronize();
    end_count_edges = clock();

    // Build the doublet edges
    start_doublets = clock();
    cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int));
    cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int));

    build_doublet_edges_loop_unroll<T><<<grid_dim_shpd, block_dim>>> (sum_nb_src_hits_per_doublet, _nb_doublets, cuda_nb_src_hits_per_doublet,
                                                                      _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                                                      cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                                                      _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(),
                                                                      _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                                                      cuda_hits.cuda_hit_indice(), cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_edge_sum_per_src_hit, std::numbers::pi_v<T>, epsilon<T>());

    // Build the prefix sum of the number of edges for the doublets
    doublet_edge_sum<<<grid_dim, block_dim>>> (_cuda_edge_sum, _nb_doublets, cuda_nb_src_hits_per_doublet, cuda_edge_sum_per_src_hit);
    cudaFree (cuda_edge_sum_per_src_hit);
    cudaFree (cuda_nb_src_hits_per_doublet);

    cudaDeviceSynchronize ();
    end_doublets = clock();
  }

  // -----------------------------------
  // Doublet cut without loop unrollilng
  // ----------------------------------- 

  else {

    // ------------------------------------
    // count the nb of edges on each module
    // ------------------------------------

    cudaDeviceSynchronize();
    start_count_edges = clock();

    count_edges<T><<<grid_dim,_blocks>>> (_cuda_nb_edges,
                                          _nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                          cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                          _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                          _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                          _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), 
                                          _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                          cuda_hits.cuda_hit_indice(), std::numbers::pi_v<T>, epsilon<T>());

    //  thrust_sort (_sort_by_size, _cuda_nb_edges, _nb_doublets, _blocks);
    nb_doublet_edges = scan (_cuda_edge_sum, _cuda_nb_edges, _blocks, _nb_doublets);
    cudaDeviceSynchronize();
    end_count_edges = clock();

    // ---------------------------------------------
    // loop over module doublets to kill connections
    // ---------------------------------------------

    start_doublets = clock();
    cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int));
    cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int));

    doublet_cuts<T><<<grid_dim,block_dim>>> (cuda_reduced_M1_hits, cuda_reduced_M2_hits, _nb_doublets, //thrust::raw_pointer_cast(&_sort_by_size[0]),
                                            _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(),
                                            _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                            _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                            cuda_hits.cuda_hit_indice(), std::numbers::pi_v<T>, _cuda_edge_sum, epsilon<T>());

    cudaDeviceSynchronize ();
    end_doublets = clock();
  }

  //-----------------------
  // sort by hid id M2 hits
  //-----------------------

  start_sum = clock ();
  int *cuda_sorted_M2_hits;
  cudaMalloc (&cuda_sorted_M2_hits, nb_doublet_edges * sizeof(int));
  grid_dim = (nb_doublet_edges + _blocks - 1) / _blocks;
  init_vector<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, nb_doublet_edges);
  grid_dim = ((_nb_doublets + _blocks - 1) / _blocks);
  partial_quick_sort<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, cuda_reduced_M2_hits, _cuda_edge_sum, _nb_doublets);
  end_sum = clock();

  // -----------------------------
  // build doublets geometric cuts
  // -----------------------------

  start_geocuts = clock();

  T *cuda_z0, *cuda_phi_slope, *cuda_deta, *cuda_dphi;
  cudaMalloc (&cuda_z0, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_phi_slope, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_deta, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_dphi, nb_doublet_edges * sizeof(T));
  grid_dim = (nb_doublet_edges + _blocks - 1) / _blocks;
  hits_geometric_cuts<<<grid_dim,block_dim>>> (cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_hits.cuda_R(), cuda_hits.cuda_z(), cuda_hits.cuda_eta(), cuda_hits.cuda_phi(), std::numbers::pi_v<T>, nb_doublet_edges, epsilon<T>());

  CUDA_mask cuda_edge_tag (nb_doublet_edges);

  cudaDeviceSynchronize();
  end_geocuts = clock();

  // -------------------------
  // loop over module triplets
  // -------------------------

  start_triplets = clock();
  int nb_triplets = _cuda_module_map_triplet.size();
  grid_dim = (nb_triplets + _blocks - 1) / _blocks;

  if (_loop_unrolling) {
 // Allocate memory for the number of hits per triplet
    int *cuda_src_hits_per_triplet = nullptr;
    cudaMalloc(&cuda_src_hits_per_triplet, (nb_triplets + 1) * sizeof(int));

    count_triplet_hits<<<grid_dim, block_dim>>>(
        nb_triplets, _cuda_module_map_triplet.cuda_module12_map(),
        _cuda_module_map_triplet.cuda_module23_map(), _cuda_edge_sum,
        cuda_src_hits_per_triplet);
    cudaDeviceSynchronize();

    // Perform prefix sum to get the offset for each triplet
    thrust::exclusive_scan(thrust::device, cuda_src_hits_per_triplet, cuda_src_hits_per_triplet + nb_triplets + 1, cuda_src_hits_per_triplet);

    int nb_src_hits_per_triplet_sum{};
    cudaMemcpyAsync(&nb_src_hits_per_triplet_sum,
                    &cuda_src_hits_per_triplet[nb_triplets],
                    sizeof(int), cudaMemcpyDeviceToHost);
    if (nb_src_hits_per_triplet_sum == 0) {
      std::cout << "no edges, return" << std::endl;
      return;
    }

    dim3 grid_dim_shpt =
        ((nb_src_hits_per_triplet_sum + block_dim.x - 1) / block_dim.x);

    triplet_cuts_loop_unrolling<T><<<grid_dim_shpt, block_dim>>>(
        nb_src_hits_per_triplet_sum, nb_triplets, cuda_src_hits_per_triplet,
        _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_hits.cuda_x(),
        cuda_hits.cuda_y(), cuda_hits.cuda_z(), cuda_hits.cuda_R(), cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
        _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(),
        _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
        _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(),
        _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
        _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(),
        _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
        _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(),
        _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
        _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(),
        _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(), std::numbers::pi_v<T>,
        cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, cuda_hits.cuda_vertices(), cuda_edge_tag.cuda_mask(), epsilon<T>());
  }

 else
  triplet_cuts<T><<<grid_dim,block_dim>>> (cuda_hits.cuda_vertices(), cuda_edge_tag.cuda_mask(), nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_hits.cuda_x(), cuda_hits.cuda_y(), cuda_hits.cuda_z(), cuda_hits.cuda_R(),
                                          cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
                                          _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                          _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                          _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                          _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                          _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                          std::numbers::pi_v<T>, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, epsilon<T>());

  cudaDeviceSynchronize();
  end_triplets = clock();

  //----------------
  // nodes reduction
  //----------------

  start_reduction = clock();
  nodes.reduce (cuda_hits, _blocks);
  cudaDeviceSynchronize();

  //----------------
  // edges reduction
  //----------------

  edges.reduce (cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_deta, cuda_dphi, cuda_phi_slope, cuda_edge_tag, cuda_hits.cuda_ACORN_positions(), _blocks);
  cudaDeviceSynchronize();

  int nb_graph_edges = edges.nb_edges();
  grid_dim = (nb_graph_edges + _blocks - 1) / _blocks;
  edge_features<<<grid_dim,_blocks>>> (edges.dR(), edges.dz(), edges.r_phi_slope(), edges.source(), edges.target(), cuda_hits.cuda_vertices_sum(), cuda_hits.cuda_R(), cuda_hits.cuda_z(), edges.phi_slope(), std::numbers::pi_v<T>, nb_graph_edges);

  cudaDeviceSynchronize();
  end_reduction = clock();

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);

 //-------------------
  // free memory on GPU
  //-------------------

  start_free = clock();

  cudaFree (cuda_dphi);
  cudaFree (cuda_deta);
  cudaFree (cuda_phi_slope);
  cudaFree (cuda_z0);
  cudaFree (cuda_sorted_M2_hits);
  cudaFree (cuda_reduced_M2_hits);
  cudaFree (cuda_reduced_M1_hits);
  cudaDeviceSynchronize();
  end_free = clock();
  end = end_timer = clock();

/*
  std::cout << "nb edges after MD cuts = " << nb_doublet_edges << std::endl;
  std::cout << "nb edges after MT cuts = " << nb_graph_edges << std::endl;

  std::cout << cyan << "cpu time for hits decorations: " << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to calculate the nb of edges: " << (long double)(end_count_edges - start_count_edges) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for doublets selection: " << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for sum edges: " << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for geometric cuts (doublets only): " << (long double)(end_geocuts - start_geocuts) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for geometric cuts (triplets only): " << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for reduction: " << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to free memory: " << (long double)(end_free - start_free) / CLOCKS_PER_SEC << reset;
  std::cout << magenta << "cpu time for global selection: " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
  std::cout << red << "cpu time for graph builder: " << (long double)(end - start_timer) / CLOCKS_PER_SEC << reset;
  std::cout << blue << "CUDA infos: used memory " << (total_memory - free_memory)/pow(1024,3) << " Go / " << total_memory/pow(1024,3) << "Go" << reset;
*/

/*
  std::ofstream outfile;
  outfile.open("excel-data.txt", std::ios_base::app);
//  outfile.open("/scratch_ssd/chcollar/Tracking/excel-data.txt", std::ios_base::app);

  outfile << (long double)(end_timer - start_timer) / CLOCKS_PER_SEC << ","
            << nb_graph_edges << ","
            << nodes.nb_nodes() << ","
            << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << ","
            << (long double)(end_count_edges - start_count_edges) / CLOCKS_PER_SEC << ","
            << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << ","
            << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << ","
            << (long double)(end_geocuts - start_geocuts) / CLOCKS_PER_SEC << ","
            << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << ","
            << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << ","
            << (long double)(end_free - start_free) / CLOCKS_PER_SEC << ","
            << (total_memory - free_memory)/pow(1024,3)
            << std::endl;
  outfile.close();
*/

  GPU_ERROR_CHECK (cudaGetLastError());
}

//-------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::build (CUDA_nodes<T>& nodes, CUDA_edges<T>& edges, int event)
//-------------------------------------------------------------------------------------------------------
{
  build (nodes, edges, _cuda_hits[event]);

/*
  clock_t start, end;
  clock_t start_main, end_main;
  clock_t start_alloc, end_alloc;
  clock_t start_cpy, end_cpy;
  clock_t start_deco, end_deco;
  clock_t start_count_edges, end_count_edges;
  clock_t start_doublets, end_doublets;
  clock_t start_sum, end_sum;
  clock_t start_reduction, end_reduction;
  clock_t start_geocuts, end_geocuts;
  clock_t start_triplets, end_triplets;
  clock_t start_free, end_free;
  clock_t start_memcpy, end_memcpy;
  start_main = start = clock();

  cudaDeviceSynchronize ();
  start = clock();

  dim3 block_dim = _blocks;

  // ----------------
  // copy hits to GPU
  //-----------------

  start_cpy = clock ();
  _cuda_TThits[event].cuda_free();
  _cuda_TThits[event].HostToDevice();
  cudaDeviceSynchronize ();
  end_cpy = clock ();

  // ------------------------------
  // compute hits decoration values
  // ------------------------------

  start_deco = clock ();
  dim3 grid_dim = ((_cuda_TThits[event].size() + block_dim.x - 1) / block_dim.x);
  TTree_hits_constants<<<grid_dim,block_dim>>> (_cuda_TThits[event].size(), _cuda_TThits[event].cuda_x(), _cuda_TThits[event].cuda_y(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_eta(), _cuda_TThits[event].cuda_phi());
  cudaDeviceSynchronize ();
  end_deco = clock ();

  int nb_doublet_edges{};
  int *cuda_reduced_M1_hits{}, *cuda_reduced_M2_hits{};

  grid_dim = (_nb_doublets + _blocks - 1) / _blocks;

  // ----------------------------------------
  // doublet cuts in the loop unrolling style
  // ----------------------------------------
  if (_loop_unrolling) {

    start_count_edges = clock();
    // Count the number of source-hits per doublet
    int *cuda_nb_src_hits_per_doublet;
    cudaMalloc (&cuda_nb_src_hits_per_doublet, sizeof(int) * (_nb_doublets + 1));

    count_src_hits_per_doublet<<<grid_dim, block_dim>>> (cuda_nb_src_hits_per_doublet, _nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_TThits[event].cuda_hit_indice());
    thrust::exclusive_scan(thrust::device, cuda_nb_src_hits_per_doublet, cuda_nb_src_hits_per_doublet + _nb_doublets + 1, cuda_nb_src_hits_per_doublet);

    int sum_nb_src_hits_per_doublet{};
    cudaMemcpy (&sum_nb_src_hits_per_doublet, &cuda_nb_src_hits_per_doublet[_nb_doublets], sizeof(int), cudaMemcpyDeviceToHost);
    cudaDeviceSynchronize();

    if (! sum_nb_src_hits_per_doublet) {
      std::cout << "no edges, return" << std::endl;
      return;
    }

    int *cuda_edge_sum_per_src_hit;
    cudaMalloc (&cuda_edge_sum_per_src_hit, sizeof(int) * (sum_nb_src_hits_per_doublet + 1));

    // Count the number of edges while parallelizing over the source hits
    dim3 grid_dim_shpd = ((sum_nb_src_hits_per_doublet + block_dim.x - 1) / block_dim.x);

    count_doublet_edges_loop_unroll<T><<<grid_dim_shpd, block_dim>>> (cuda_edge_sum_per_src_hit,
                                                                      sum_nb_src_hits_per_doublet, _nb_doublets, cuda_nb_src_hits_per_doublet,
                                                                      _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                                                      _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_eta(), _cuda_TThits[event].cuda_phi(),
                                                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                                                      _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(),
                                                                      _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                                                      _cuda_TThits[event].cuda_hit_indice(), std::numbers::pi_v<T>, epsilon<T>());

    // Extract the number of edges and copy to host
    thrust::exclusive_scan (thrust::device, cuda_edge_sum_per_src_hit, cuda_edge_sum_per_src_hit + sum_nb_src_hits_per_doublet + 1, cuda_edge_sum_per_src_hit);
    cudaMemcpyAsync (&nb_doublet_edges, &cuda_edge_sum_per_src_hit[sum_nb_src_hits_per_doublet], sizeof(int), cudaMemcpyDeviceToHost);
    cudaDeviceSynchronize();
    end_count_edges = clock();

    // Build the doublet edges
    start_doublets = clock();
    cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int));
    cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int));

    build_doublet_edges_loop_unroll<T><<<grid_dim_shpd, block_dim>>> (sum_nb_src_hits_per_doublet, _nb_doublets, cuda_nb_src_hits_per_doublet,
                                                                      _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(),
                                                                      _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_eta(), _cuda_TThits[event].cuda_phi(),
                                                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(),
                                                                      _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(),
                                                                      _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                                                      _cuda_TThits[event].cuda_hit_indice(), cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_edge_sum_per_src_hit, std::numbers::pi_v<T>, epsilon<T>());

    // Build the prefix sum of the number of edges for the doublets
    doublet_edge_sum<<<grid_dim, block_dim>>> (_cuda_edge_sum, _nb_doublets, cuda_nb_src_hits_per_doublet, cuda_edge_sum_per_src_hit);
    cudaFree (cuda_edge_sum_per_src_hit);
    cudaFree (cuda_nb_src_hits_per_doublet);

    cudaDeviceSynchronize ();
    end_doublets = clock();
  }

  // -----------------------------------
  // Doublet cut without loop unrollilng
  // ----------------------------------- 

  else {


    // ------------------------------------
    // count the nb of edges on each module
    // ------------------------------------

    start_count_edges = clock();

    grid_dim = ((_nb_doublets + block_dim.x - 1) / block_dim.x);

    count_edges<T><<<grid_dim,block_dim>>> (_cuda_nb_edges, _nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_eta(), _cuda_TThits[event].cuda_phi(),
                                            _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                            _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                            _cuda_TThits[event].cuda_hit_indice(), std::numbers::pi_v<T>, epsilon<T>());

//  thrust_sort (_sort_by_size, _cuda_nb_edges, _nb_doublets, _blocks);
//  print_vector<<<1,1>>> (thrust::raw_pointer_cast(&_sort_by_size[0]), 50);

    nb_doublet_edges = scan (_cuda_edge_sum, _cuda_nb_edges, _blocks, _nb_doublets);

    cudaDeviceSynchronize();
    end_count_edges = clock();

    // ---------------------------------------------
    // loop over module doublets to kill connections
    // ---------------------------------------------

    start_doublets = clock();

    cudaMalloc (&cuda_reduced_M1_hits, nb_doublet_edges * sizeof(int));
    cudaMalloc (&cuda_reduced_M2_hits, nb_doublet_edges * sizeof(int));

    grid_dim = ((_nb_doublets + block_dim.x - 1) / block_dim.x);
    doublet_cuts<T><<<grid_dim,block_dim>>> (cuda_reduced_M1_hits, cuda_reduced_M2_hits, _nb_doublets, //thrust::raw_pointer_cast(&_sort_by_size[0]),
                                            _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_eta(), _cuda_TThits[event].cuda_phi(),
                                            _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                            _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                            _cuda_TThits[event].cuda_hit_indice(), std::numbers::pi_v<T>, _cuda_edge_sum, epsilon<T>());

    cudaDeviceSynchronize();
    grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
    end_doublets = clock();
  }

  //-----------------------
  // sort by hid id M2 hits
  //-----------------------

  start_sum = clock ();

  int *cuda_sorted_M2_hits;
  cudaMalloc (&cuda_sorted_M2_hits, nb_doublet_edges * sizeof(int));
  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  init_vector<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, nb_doublet_edges);
  grid_dim = ((_nb_doublets + block_dim.x - 1) / block_dim.x);
  partial_quick_sort<<<grid_dim,block_dim>>> (cuda_sorted_M2_hits, cuda_reduced_M2_hits, _cuda_edge_sum, _nb_doublets);

  end_sum = clock();

  // -----------------------------
  // build doublets geometric cuts
  // -----------------------------

  start_geocuts = clock();

  T *cuda_z0, *cuda_phi_slope, *cuda_deta, *cuda_dphi;
  cudaMalloc (&cuda_z0, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_phi_slope, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_deta, nb_doublet_edges * sizeof(T));
  cudaMalloc (&cuda_dphi, nb_doublet_edges * sizeof(T));
  grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
  hits_geometric_cuts<<<grid_dim,block_dim>>> (cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi, cuda_reduced_M1_hits, cuda_reduced_M2_hits, _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_eta(), _cuda_TThits[event].cuda_phi(), std::numbers::pi_v<T>, nb_doublet_edges, epsilon<T>());

  CUDA_mask cuda_edge_tag (nb_doublet_edges);

  cudaDeviceSynchronize();
  end_geocuts = clock();

  // -------------------------
  // loop over module triplets
  // -------------------------

  start_triplets = clock();
  int nb_triplets = _cuda_module_map_triplet.size();
  grid_dim = ((nb_triplets + _blocks - 1) / _blocks);
  cudaMemset (_cuda_TThits[event].cuda_vertices(), 0, _cuda_TThits[event].size() * sizeof(bool));

  if (_loop_unrolling) {
 // Allocate memory for the number of hits per triplet
    int *cuda_src_hits_per_triplet = nullptr;
    cudaMalloc(&cuda_src_hits_per_triplet, (nb_triplets + 1) * sizeof(int));

    count_triplet_hits<<<grid_dim, block_dim>>>(
        nb_triplets, _cuda_module_map_triplet.cuda_module12_map(),
        _cuda_module_map_triplet.cuda_module23_map(), _cuda_edge_sum,
        cuda_src_hits_per_triplet);
    cudaDeviceSynchronize();

    // Perform prefix sum to get the offset for each triplet
    thrust::exclusive_scan(thrust::device, cuda_src_hits_per_triplet, cuda_src_hits_per_triplet + nb_triplets + 1, cuda_src_hits_per_triplet);

    int nb_src_hits_per_triplet_sum{};
    cudaMemcpyAsync(&nb_src_hits_per_triplet_sum,
                    &cuda_src_hits_per_triplet[nb_triplets],
                    sizeof(int), cudaMemcpyDeviceToHost);
    if (!nb_src_hits_per_triplet_sum) {
      std::cout << "no edges, return" << std::endl;
      return;
    }

    dim3 grid_dim_shpt = (nb_src_hits_per_triplet_sum + block_dim.x - 1) / block_dim.x;

    triplet_cuts_loop_unrolling<T><<<grid_dim_shpt, block_dim>>>(
        nb_src_hits_per_triplet_sum, nb_triplets, cuda_src_hits_per_triplet,
        _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), _cuda_TThits[event].cuda_x(),
        _cuda_TThits[event].cuda_y(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_R(), cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
        _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(),
        _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
        _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(),
        _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
        _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(),
        _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
        _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(),
        _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
        _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(),
        _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(), std::numbers::pi_v<T>,
        cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, _cuda_TThits[event].cuda_vertices(), cuda_edge_tag.cuda_mask(), epsilon<T>());
  }

  else {
    triplet_cuts<T><<<grid_dim,block_dim>>> (_cuda_TThits[event].cuda_vertices(), cuda_edge_tag.cuda_mask(), nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), _cuda_TThits[event].cuda_x(), _cuda_TThits[event].cuda_y(), _cuda_TThits[event].cuda_z(), _cuda_TThits[event].cuda_R(),
                                            cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi,
                                            _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                            _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                            _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                            _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                            _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                            std::numbers::pi_v<T>, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_sorted_M2_hits, _cuda_edge_sum, epsilon<T>());
  }

  cudaDeviceSynchronize();
  end_triplets = clock();

  //----------------
  // nodes reduction
  //----------------

  start_reduction = clock();

  int nb_hits = _cuda_TThits[event].size();
  std::cout << "***** NB HITS = " << nb_hits << std::endl;
  int *cuda_graph_vertices_sum;
  cudaMalloc (&cuda_graph_vertices_sum, (nb_hits+1) * sizeof(int));
  int nb_graph_hits = scan (cuda_graph_vertices_sum, _cuda_TThits[event].cuda_vertices(), _blocks, nb_hits);

  nodes.reduce (_cuda_TThits[event], cuda_graph_vertices_sum, nb_graph_hits, _blocks);

  //----------------
  // edges reduction
  //----------------

  edges.reduce (cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_deta, cuda_dphi, cuda_phi_slope, cuda_edge_tag, _blocks);

  int nb_graph_edges = edges.nb_edges();

  grid_dim = ((nb_graph_edges + block_dim.x - 1) / block_dim.x);
  edge_features<<<grid_dim,_blocks>>> (edges.dR(), edges.dz(), edges.r_phi_slope(), edges.source(), edges.target(), cuda_graph_vertices_sum, _cuda_TThits[event].cuda_R(), _cuda_TThits[event].cuda_z(), edges.phi_slope(), std::numbers::pi_v<T>, nb_graph_edges);

  cudaDeviceSynchronize();
  end_reduction = clock();

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);

  //-------------------
  // free memory on GPU
  //-------------------

  start_free = clock();

  cudaFree (cuda_graph_vertices_sum);
  cudaFree (cuda_dphi);
  cudaFree (cuda_deta);
  cudaFree (cuda_phi_slope);
  cudaFree (cuda_z0);
  cudaFree (cuda_sorted_M2_hits);
  cudaFree (cuda_reduced_M2_hits);
  cudaFree (cuda_reduced_M1_hits);

  end_free = clock();
  end = clock ();

  std::cout << "nb nodes = " << nb_graph_hits << std::endl;
  std::cout << "nb edges after MD cuts = " << nb_doublet_edges << std::endl;
  std::cout << "nb edges after MT cuts = " << nb_graph_edges << std::endl;

  std::cout << cyan << "cpu time for hits copy to GPU memory: " << (long double)(end_cpy - start_cpy) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for hits decorations: " << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to calculate the nb of edges: " << (long double)(end_count_edges - start_count_edges) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for doublets selection: " << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for sum edges: " << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for geometric cuts (doublets only): " << (long double)(end_geocuts - start_geocuts) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for triplets selection: " << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for reduction: " << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to free memory: " << (long double)(end_free - start_free) / CLOCKS_PER_SEC << reset;
  std::cout << red << "cpu time for event processing (loop only - no i/o - no graphml): " << (long double)(end_free - start) / CLOCKS_PER_SEC << reset;
  std::cout << magenta << "cpu time for global selection (graphml construction): " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
  std::cout << blue << "CUDA infos: used memory " << (total_memory - free_memory)/pow(1024,3) << " Go / " << total_memory/pow(1024,3) << "Go" << reset;

  std::ofstream outfile;
  outfile.open("excel-data.txt", std::ios_base::app);

  outfile << (long double)(end_free - start) / CLOCKS_PER_SEC << ","
            << nb_graph_edges << ","
            << nb_graph_hits << ","
            << (long double)(end_cpy - start_cpy) / CLOCKS_PER_SEC << ","
            << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << ","
            << (long double)(end_count_edges - start_count_edges) / CLOCKS_PER_SEC << ","
            << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << ","
            << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << ","
            << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << ","
            << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << ","
            << (long double)(end_free - start_free) / CLOCKS_PER_SEC << ","
            << (total_memory - free_memory)/pow(1024,3)
            << std::endl;
  outfile.close();
*/

//  end_main = clock();
//  std::cout << "cpu time for GraphCreatorWriterModuleTriplet: " << (long double)(end_main - start_main) / CLOCKS_PER_SEC << std::endl;
GPU_ERROR_CHECK (cudaGetLastError());
}

//--------------------------------------------------------------------------
template <class T, class module_map_type>
std::string& CUDA_graph_creator<T,module_map_type>::get_event_id (int event)
//--------------------------------------------------------------------------
{
  assert (event>0 && event<=_nb_events);

  return _event_id[event-1];
}

//-------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::save (CUDA_nodes<T>* nodes, CUDA_edges<T>* edges)
//-------------------------------------------------------------------------------------------
{
  clock_t start_memcpy, end_memcpy;

  for (int event=0; event<_nb_events && event<_event_id.size(); event++)
    if (nodes[event].nb_nodes()) {
      int nb_nodes = nodes[event].nb_nodes();
      int nb_edges = edges[event].nb_edges();

      // --------------------
      // copy data GPU -> CPU
      // --------------------

      start_memcpy = clock();

      std::vector<uint64_t> hitsID (nb_nodes);
      std::vector<T> R(nb_nodes), z(nb_nodes), eta(nb_nodes), phi(nb_nodes);
      cudaMemcpy (hitsID.data(), nodes[event].cuda_hitID(), nb_nodes * sizeof(uint64_t), cudaMemcpyDeviceToHost);
      cudaMemcpy (R.data(), nodes[event].cuda_R(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (z.data(), nodes[event].cuda_z(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (eta.data(), nodes[event].cuda_eta(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (phi.data(), nodes[event].cuda_phi(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);

      std::vector<int> M1_hits (nb_edges), M2_hits (nb_edges);

      std::vector<T> dR(nb_edges), dz(nb_edges), deta(nb_edges), dphi(nb_edges), phi_slope(nb_edges), r_phi_slope(nb_edges);

      cudaMemcpy (M1_hits.data(), edges[event].source(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
      cudaMemcpy (M2_hits.data(), edges[event].target(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
      cudaMemcpy (dR.data(), edges[event].dR(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (dz.data(), edges[event].dz(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (deta.data(), edges[event].deta(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (dphi.data(), edges[event].dphi(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (phi_slope.data(), edges[event].phi_slope(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
      cudaMemcpy (r_phi_slope.data(), edges[event].r_phi_slope(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);

      cudaDeviceSynchronize();
      end_memcpy = clock();

      std::cout << green << "nb nodes = " << nb_nodes << reset;

      graph<T> G;

      for (int i=0; i<nb_nodes; i++)
        vertex_type<T> v1 = G.add_vertex (hitsID[i], R[i], z[i], eta[i], phi[i]);

      for (int i=0; i<nb_edges; i++) {
        edge<T> edg (deta[i], dphi[i], dR[i], dz[i], phi_slope[i], r_phi_slope[i]);
        G.add_edge (M1_hits[i], M2_hits[i], edg);
      }

      // std::string event_id = _cuda_TThits[event].event_id();
      if (_save_graph_graphml) {
        std::cout << "writing output in directory " << _output_dir << std::endl;
        std::cout << "event id = " << _event_id[event] << std::endl;
        G.save (_event_id[event], _output_dir, _extra_features);
//        if (_true_graph) G_true.save (event_id, _output_dir);
      }

#ifdef WITH_NUMPY_EXPORT
      if (_save_graph_npz) {
      G.save_npz (_event_id[event], _output_dir, _extra_features);
//      if (_true_graph) G_true.save_npz (event_id, _output_dir);
      }
#endif

/*
      if (_save_graph_pyg) {
        G.save_pyg (event_id, _output_dir, _extra_features);
        //if (_true_graph) G_true.save_pyg (event_id, _output_dir);
      }
  */

      if (_save_graph_csv) {
        G.save_csv (_event_id[event], _output_dir, _extra_features);
    //        if (_true_graph) G_true.save (event_id, _output_dir);
      }
    }
}

//----------------------------------------------------------------------------------------------------------------
template <class T, class module_map_type>
void CUDA_graph_creator<T,module_map_type>::save (CUDA_nodes<T>& nodes, CUDA_edges<T>& edges, std::string eventID)
//----------------------------------------------------------------------------------------------------------------
{
  clock_t start_memcpy, end_memcpy;

  if (nodes.nb_nodes()) {
    int nb_nodes = nodes.nb_nodes();
    int nb_edges = edges.nb_edges();

    // --------------------
    // copy data GPU -> CPU
    // --------------------

    start_memcpy = clock();

    std::vector<uint64_t> hitsID (nb_nodes);
    std::vector<T> R(nb_nodes), z(nb_nodes), eta(nb_nodes), phi(nb_nodes);
    cudaMemcpy (hitsID.data(), nodes.cuda_hitID(), nb_nodes * sizeof(uint64_t), cudaMemcpyDeviceToHost);
    cudaMemcpy (R.data(), nodes.cuda_R(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (z.data(), nodes.cuda_z(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (eta.data(), nodes.cuda_eta(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (phi.data(), nodes.cuda_phi(), nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);

    std::vector<int> M1_hits (nb_edges), M2_hits (nb_edges);

    std::vector<T> dR(nb_edges), dz(nb_edges), deta(nb_edges), dphi(nb_edges), phi_slope(nb_edges), r_phi_slope(nb_edges);

    cudaMemcpy (M1_hits.data(), edges.source(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
    cudaMemcpy (M2_hits.data(), edges.target(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
    cudaMemcpy (dR.data(), edges.dR(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (dz.data(), edges.dz(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (deta.data(), edges.deta(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (dphi.data(), edges.dphi(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (phi_slope.data(), edges.phi_slope(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);
    cudaMemcpy (r_phi_slope.data(), edges.r_phi_slope(), nb_edges * sizeof(T), cudaMemcpyDeviceToHost);

    cudaDeviceSynchronize();
    end_memcpy = clock();

    std::cout << green << "nb nodes = " << nb_nodes << reset;

    graph<T> G;

    for (int i=0; i<nb_nodes; i++)
      vertex_type<T> v1 = G.add_vertex (hitsID[i], R[i], z[i], eta[i], phi[i]);

    for (int i=0; i<nb_edges; i++) {
      edge<T> edg (deta[i], dphi[i], dR[i], dz[i], phi_slope[i], r_phi_slope[i]);
      G.add_edge (M1_hits[i], M2_hits[i], edg);
    }

    // std::string event_id = _cuda_TThits[event].event_id();
    if (_save_graph_graphml) {
      std::cout << "writing output in directory " << _output_dir << std::endl;
      std::cout << "event id = " << eventID << std::endl;
      G.save (eventID, _output_dir, _extra_features);
//        if (_true_graph) G_true.save (event_id, _output_dir);
    }

#ifdef WITH_NUMPY_EXPORT
      if (_save_graph_npz) {
      G.save_npz (eventID, _output_dir, _extra_features);
//      if (_true_graph) G_true.save_npz (event_id, _output_dir);
      }
#endif

/*
      if (_save_graph_pyg) {
        G.save_pyg (event_id, _output_dir, _extra_features);
        //if (_true_graph) G_true.save_pyg (event_id, _output_dir);
      }
  */

      if (_save_graph_csv) {
        G.save_csv (eventID, _output_dir, _extra_features);
    //        if (_true_graph) G_true.save (event_id, _output_dir);
      }
    }
}
