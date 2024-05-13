/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph_creator.cuh"

//=====GPU functions for graph creator=======================================

__global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}

/*
__global__ void reduce (int *g_idata, int *g_odata)
{ 
  extern __shared__ int sdata[]; // each thread loads one element from global to shared mem
 unsigned int tid = threadIdx.x; unsigned int i = blockIdx.x*blockDim.x + threadIdx.x; sdata[tid] = g_idata[i]; __syncthreads(); // do reduction in shared mem for(unsigned int s=1; s < blockDim.x; s *= 2) { if (tid % (2*s) == 0) { sdata[tid] += sdata[tid + s]; } __syncthreads(); } // write result for this block to global mem if (tid == 0) g_odata[blockIdx.x] = sdata[0]; 7 }
*/
//#define NUM_BANKS 16
//#define LOG_NUM_BANKS 4
//#ifdef ZERO_BANK_CONFLICTS
//  #define CONFLICT_FREE_OFFSET(n) ((n) >> NUM_BANKS + (n) >> (2 * LOG_NUM_BANKS))
//#else
//  #define CONFLICT_FREE_OFFSET(n) ((n) >> LOG_NUM_BANKS)
//#endif 

//__global__ void prescan(int *g_odata, int *g_idata, int n)
//{
//  extern  __shared__  int temp[];// allocated on invocation
//  int thid = threadIdx.x;
//  int offset = 1;

//  int ai = thid;
//  int bi = thid + (n/2);
//  int bankOffsetA = CONFLICT_FREE_OFFSET(ai);
//  int bankOffsetB = CONFLICT_FREE_OFFSET(ai);
//  temp[ai + bankOffsetA] = g_idata[ai];
//  temp[bi + bankOffsetB] = g_idata[bi];

//  for (int d = n>>1; d > 0; d >>= 1) {  // build sum in place up the tree
//    __syncthreads();
//    if (thid < d) {
//  }

//}

//-----------------------------------------------------
//__global__ void sum_edges (int nb_doublets, int *edges_sum, int *edges)
__global__ void scan (int n, int *i_data, int* o_data)
//-----------------------------------------------------
{
  extern __shared__ int temp[]; // allocated on invocation
//  int thid = threadIdx.x;
//  int offset = 1;

//  int ai = thid;
//  int bi = thid + (n/2);
//  int bankOffsetA = CONFLICT_FREE_OFFSET(ai);
//  int bankOffsetB = CONFLICT_FREE_OFFSET(bi);
//  printf ("ai %d bi %d bankA %d, bank B %d \n", ai, bi, bankOffsetA, bankOffsetB);
//  temp[ai + bankOffsetA] = i_data[ai];
//if (ai + bankOffsetA > n) printf ("OUT OF RANGFE \n");
//temp[ai + bankOffsetA] = 10;
//i_data[ai];
/*
/*
  temp[bi + bankOffsetB] = i_data[bi];

/*
  for (int d = n>>1; d > 0; d >>= 1) { // build sum in place up the tree
    __syncthreads();
    if (thid <= d) {
      int ai = offset * (2*thid + 1) - 1;
      int bi = offset * (2*thid + 2) - 1;
      ai += CONFLICT_FREE_OFFSET(ai);
      bi += CONFLICT_FREE_OFFSET(bi);
      temp[bi] += temp[ai];
    }
    offset *= 2;
  }

  if (thid==0)
    temp[n - 1 + CONFLICT_FREE_OFFSET(n - 1)] = 0;

  for (int d = 1; d < n; d *= 2) { // traverse down tree & build scan
    offset >>= 1;
    __syncthreads();
    if (thid < d) {
      int ai = offset * (2*thid + 1) - 1;
      int bi = offset * (2*thid + 2) - 1;
      ai += CONFLICT_FREE_OFFSET(ai);
      bi += CONFLICT_FREE_OFFSET(bi);
      float t = temp[ai];
      temp[ai] = temp[bi];
      temp[bi] += t;
    }
  }
  __syncthreads();

  o_data[ai] = temp[ai + bankOffsetA];
  o_data[bi] = temp[bi + bankOffsetB];
*/

int i = blockIdx.x * blockDim.x + threadIdx.x;
if (i > n) return;
o_data[0] = 0;
temp[0] = i_data[i];
o_data[i+1] = i_data[i];


//      int a = offset * (2 * tid); //offset*(2*thid+1)-1;
//      int b = offset * (2 * tid + 1);
//      int offset = (a >> LOG_NUM_BANKS); // first level
//      a += offset + (offset >>LOG_NUM_BANKS); // second level
//      offset = (b >> LOG_NUM_BANKS);     // first level
//      b += offset + (offset >>LOG_NUM_BANKS); // second level
//      o_data[a] += o_data[b];
//    }
//  }
//  int i = blockIdx.x * blockDim.x + threadIdx.x;
//  int j = blockIdx.y * blockDim.y + threadIdx.y;
////  edges_sum[0] = edges[0] = 0;
//  edges_sum[0] = edges[0] = 0;
//
//  int k = i + j + 1;
//  if (k > nb_doublets) return;
//  atomicAdd (&edges_sum[k], edges[i]);
}




//----------------------------------------------------------------------------------------------------------------
__global__ void count_doublet_edges (int nb_doublets, int *edge_indices, int *edge_tag, int* reduced_edge_indices)
//----------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int nb_edges = 0;

  for (int k = edge_indices[i]; k<edge_indices[i+1]; k++)
    nb_edges += edge_tag[k];
  reduced_edge_indices[i+1] = nb_edges;
}

//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void reduce_edges (int nb_doublets, int *M1_SP, int *M2_SP, int *reduced_M1_SP, int *reduced_M2_SP, int* edge_tag, int* edge_indices, int *reduced_edge_indices, int max_edges,
                              data_type1 *R, data_type1 *z, data_type1 *eta, data_type1 *phi, data_type1 *reduced_dR, data_type1 *reduced_dz, data_type1 *reduced_deta, data_type1 *reduced_dphi, data_type1 pi)
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int p = reduced_edge_indices[i];
  if (i >= nb_doublets || (p == reduced_edge_indices[i+1])) return;
  int shift = i * max_edges;
  int ind = edge_indices[i];

  for (int k=0; p<reduced_edge_indices[i+1]; k++)
    if (edge_tag[ind+k]) {
      int q = shift+k;
      int SP1 = reduced_M1_SP[p] = M1_SP[q];
      int SP2 = reduced_M2_SP[p] = M2_SP[q];
      reduced_dR[p] =  R[SP2] - R[SP1];
      reduced_dz[p] = z[SP2] - z[SP1];
      reduced_deta[p] = eta[SP1] - eta[SP2];
      reduced_dphi[p] = phi[SP2] - phi[SP1];
      if (reduced_dphi[p] > pi)  reduced_dphi[p] -= (data_type1) 2 * pi;
      else if (reduced_dphi[p] < -pi) reduced_dphi[p] += (data_type1) 2 * pi;
      p++;
    }
}

//=====Private methods for graph creator=====================================

//=====Public methods for graph creator======================================

//--------------------------------------------------------------------------------------
template <class T>
CUDA_graph_creator<T>::CUDA_graph_creator (boost::program_options::variables_map &po_vm)
//--------------------------------------------------------------------------------------
{
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _output_dir = po_vm["output-dir"].as<std::string>();
  _true_graph = po_vm["give-true-graph"].as<bool>();
  _module_map_dir = po_vm["input-module-map"].template as<std::string>();
  _save_graph_graphml = po_vm["save-graph-on-disk-graphml"].as<bool>();
  _save_graph_npz = po_vm["save-graph-on-disk-npz"].as<bool>();
  _save_graph_pyg = po_vm["save-graph-on-disk-pyg"].as<bool>();
  _save_graph_csv = po_vm["save-graph-on-disk-csv"].as<bool>();
  _min_N_hits = po_vm["min-nhits"].as<long unsigned int>();
  _min_pt = po_vm["min-pt-cut"].as<T>();
  _max_pt = po_vm["max-pt-cut"].as<T>();
  _phi_slice = po_vm["phi-slice"].as<bool>();
  _phi_slice_cut1 = po_vm["cut1-phi-slice"].as<T>();
  _phi_slice_cut2 = po_vm["cut2-phi-slice"].as<T>();
  _eta_region = po_vm["eta-region"].as<bool>();
  _eta_cut1 = po_vm["cut1-eta"].as<T>();
  _eta_cut2 = po_vm["cut2-eta"].as<T>();
  _strip_hit_pair = po_vm["strip-hit-pair"].as<bool>();
  _extra_features = po_vm["extra-features"].as<bool>();

  if (_strip_hit_pair)
  {
    _strip_module_DB = strip_module_DB<data_type2>(po_vm["input-strip-modules"].as<std::string>());
    _extra_features = true;
  }

  if (_module_map_dir.empty())
    throw std::invalid_argument ("Missing Module Map");

  size_t f, t;
  cudaDeviceReset();
  cudaSetDevice(0);
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: " << f/1024 << " " << t/1024 << std::endl;

  module_map_triplet<T> module_map_triplet;
  module_map_triplet.read_TTree(_module_map_dir.c_str());
  if (!module_map_triplet)
    throw std::runtime_error("Cannot retrieve ModuleMap from " + _module_map_dir);

  _cuda_module_map_doublet = CUDA_module_map_doublet<T> (module_map_triplet);
  _cuda_module_map_doublet.HostToDevice();
  _cuda_module_map_triplet = CUDA_module_map_triplet<T> (module_map_triplet);
  _cuda_module_map_triplet.HostToDevice();

  std::cout << "# of modules = " << module_map_triplet.module_map().size() << std::endl;

  // log all hits events filenames
  std::string log_hits_filenames = "events-hits.txt";
  std::string cmd_hits = "ls " + _events_dir + "|grep event |grep hits.* > " + log_hits_filenames;
  system(cmd_hits.c_str());
  cmd_hits = "ls " + _events_dir + "|grep event |grep truth.* >> " + log_hits_filenames;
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
  h_file >> hits_filename;
  p_file >> particles_filename;

  int i = 0;
  for (; !h_file.eof() && !p_file.eof(); i++)
  {
    build (hits_filename, particles_filename);

    h_file >> hits_filename;
    p_file >> particles_filename;
  }

  h_file.close();
  p_file.close();
}

//-------------------------------------------------------------------------------------------
template <class T>
void CUDA_graph_creator<T>::build (std::string hits_filename, std::string particles_filename)
//-------------------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_main, end_main;
  clock_t start_cpy, end_cpy;
  clock_t start_alloc, end_alloc;
  clock_t start_deco, end_deco;
  clock_t start_doublets, end_doublets;
  clock_t start_sum, end_sum;
  clock_t start_reduction, end_reduction;
  clock_t start_triplets, end_triplets;
  clock_t start_free, end_free;
  clock_t start_memcpy, end_memcpy;
  start_main = start = clock();

  std::vector<uint64_t> _hit_id;
  std::vector<T> _R, _z, _eta, _phi;
  std::vector<T> _dR, _dz, _deta, _dphi;
  std::vector<int> _M1_hits, _M2_hits; // edges hit M1 -> M2

  std::string event_id = boost::regex_replace(hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
  if (event_id != boost::regex_replace(particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
    throw std::invalid_argument("hits and particules file are not part of the same event");
  std::stringstream ID;
  ID << event_id;
  int eventID = 0;
  ID >> eventID;

  std::cout << "event dir location " << _events_dir + hits_filename << std::endl;

  // load event hits
  hits<T> hit_pts(_true_graph, _extra_features);
  TTree_hits<T> TThits (_true_graph, _extra_features);
  std::filesystem::path hits_path = hits_filename;
  if (hits_path.extension() == ".csv")
  {
    hit_pts.read_csv (_events_dir, hits_filename);
    TThits = hit_pts;
  }
  else if (hits_path.extension() == ".root")
    TThits.read (_events_dir + hits_filename);
  else
    throw std::invalid_argument("unknow extension for hit file: " + hits_filename);

  // load event particles
  particles<T> p;
  TTree_particles<T> TTp;
  std::filesystem::path particles_path = particles_filename;
  if (particles_path.extension() == ".csv")
  {
    p.read_csv(_events_dir, particles_filename);
    TTp = p;
  }
  else if (particles_path.extension() == ".root")
    TTp.read(_events_dir + particles_filename);
  else
    throw std::invalid_argument("unknow extension for particles file: " + particles_filename);

  CUDA_TTree_hits<T> cuda_TThits (TThits, _cuda_module_map_doublet.module_map());
  graph<T> G;
  ///  graph_true<T> G_true;
  std::cout << "start GPU" << std::endl;

  cudaDeviceSynchronize ();
  start = clock();

  int blocks = 512;
  dim3 block_dim = blocks;
  int max_edges = 3000;

  // ----------------
  // copy hits to GPU
  //-----------------

  start_cpy = clock ();
  cuda_TThits.HostToDevice();
  end_cpy = clock ();

  // ------------------------------
  // compute hits decoration values
  // ------------------------------

  start_deco = clock ();
  dim3 grid_dim = ((cuda_TThits.size() + block_dim.x - 1) / block_dim.x);
  TTree_hits_constants<<<grid_dim,block_dim>>> (cuda_TThits.size(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_z(), cuda_TThits.cuda_R(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi());
  cudaDeviceSynchronize ();
  end_deco = clock ();

  // ----------------------------------
  // memory allocation for hits + edges
  // ----------------------------------
  start_alloc = clock ();
  int nb_doublets = _cuda_module_map_doublet.size();
  int *cuda_M1_hits, *cuda_M2_hits, *cuda_sorted_M2_hits;
  cudaMalloc (&cuda_M1_hits, nb_doublets * max_edges * sizeof(int));
  cudaMalloc (&cuda_M2_hits, nb_doublets * max_edges * sizeof(int));
  cudaMalloc (&cuda_sorted_M2_hits, nb_doublets * max_edges * sizeof(int));

  int *cuda_nb_edges;
  cudaMalloc (&cuda_nb_edges, nb_doublets * sizeof(int));
  std::vector<int> nb_edges (nb_doublets);
  end_alloc = clock ();

  // ---------------------------------------------
  // loop over module doublets to kill connections
  // ---------------------------------------------

  start_doublets = clock();
  grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
  doublet_cuts<<<grid_dim,block_dim>>> (nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
                                        _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                        _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                        cuda_TThits.cuda_hit_indice(), TMath::Pi(), std::numeric_limits<T>::max(), cuda_M1_hits, cuda_M2_hits, cuda_sorted_M2_hits, cuda_nb_edges, max_edges);
  cudaDeviceSynchronize ();
  end_doublets = clock();

  //----------------
  // sum nb of edges
  //----------------

  start_sum = clock();
  cudaMemcpy (nb_edges.data(), cuda_nb_edges, nb_doublets * sizeof(int), cudaMemcpyDeviceToHost);
  std::vector<int> edge_indices;
  edge_indices.push_back(0);
  for (int i=0; i<nb_doublets; i++)
    edge_indices.push_back (edge_indices[i] + nb_edges[i]);
//  cudaMemcpy (cuda_nb_edges, edge_indices.data(), edge_indices.size() * sizeof(int), cudaMemcpyHostToDevice);
  end_sum = clock();

  int *cuda_edge_indices, *sums, *cumulative_sums, *sums_sums;
  int nb_sums = (nb_doublets + block_dim.x - 1) / block_dim.x;
  cudaMalloc (&cuda_edge_indices, (nb_doublets+1) * sizeof(int));
  cudaMalloc (&sums, nb_sums * sizeof(int));

  std::cout << "nb sums = " << nb_sums << std::endl;
  prescan_large<<<nb_sums, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (cuda_edge_indices, cuda_nb_edges, THREADS_PER_BLOCK, sums);
  cudaDeviceSynchronize ();

  int nb_cumulative_sums = (nb_sums + block_dim.x + 1) / block_dim.x; // (nb_sums + 2 + block_dim.x - 1)
  std::cout << "nb cumulative sums = " << nb_cumulative_sums << std::endl;
  cudaMalloc (&cumulative_sums, (nb_sums+1) * sizeof(int));
  cudaMalloc (&sums_sums, nb_cumulative_sums * sizeof(int));
  prescan_large<<<nb_cumulative_sums, THREADS_PER_BLOCK, 2 * ELEMENTS_PER_BLOCK * sizeof(int)>>> (cumulative_sums, sums, THREADS_PER_BLOCK, sums_sums,1);

  int *new_sums;
  cudaMalloc (&new_sums, nb_sums * sizeof(int));
  blocks_partial_sums<<<nb_cumulative_sums,blocks>>> (new_sums, blocks, cuda_edge_indices);

  add_no_offset<<<nb_cumulative_sums,blocks>>> (cumulative_sums, blocks, sums_sums);
  add<<<nb_sums,blocks>>> (cuda_edge_indices, blocks, cumulative_sums);
//  cudaDeviceSynchronize ();

//  std::vector<int> sumofsums (nb_cumulative_sums+1);
//  cudaMemcpy (sumofsums.data(), sums_sums, (nb_cumulative_sums+1) * sizeof(int), cudaMemcpyDeviceToHost);
//  std::cout << "SUMSOFSUMS = " << sumofsums[0] << " " << sumofsums[1] << " " << sumofsums[2] << std::endl;
// delete this debug code ---------------------------------------------------------------------------------------------------------------------------------------------
  std::vector<int> temp_v (nb_doublets+1), temp_sums(nb_sums+2), temp_cum_sums (nb_sums+1), temp_sums_sums (nb_cumulative_sums+1);
  cudaMemcpy (temp_v.data(), cuda_edge_indices, (nb_doublets+1) * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (temp_sums.data(), sums, nb_sums * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (temp_cum_sums.data(), cumulative_sums, (nb_sums+1) * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (temp_sums_sums.data(), sums_sums, nb_cumulative_sums * sizeof(int), cudaMemcpyDeviceToHost);

  std::vector<int> temp_new_sums (nb_sums+1);
  cudaMemcpy (temp_new_sums.data(), new_sums, (nb_sums+1) * sizeof(int), cudaMemcpyDeviceToHost);

  int sumof[2];
  sumof[0] = sumof[1] = 0;
  for (int i=0; i<nb_sums; i++) {
    int edges_sum;
    if (!i) edges_sum = edge_indices[512];
    else if (i==nb_sums-1) edges_sum = edge_indices[nb_doublets] - edge_indices[512*i];
    else edges_sum = edge_indices[512*(i+1)] - edge_indices[512*i];
    std::cout << "i = " << i << " sums = " << temp_sums[i] << " vs = " << edges_sum << std::endl;
    if (i<512) sumof[0] += temp_sums[i];
    else sumof[1] += temp_sums[i];
  }

  std::cout << "----------------------------------------------------" << std::endl;

  for (int i=0; i<nb_cumulative_sums; i++)
    std::cout << "i = " << i << " sums_sums = " << temp_sums_sums[i] << " vs " << sumof[i] << std::endl;

  std::cout << "----------------------------------------------------" << std::endl;

  for (int i=0; i<=nb_sums; i++)
    std::cout << "i = " << i << " cumulative sums = " << temp_cum_sums[i] << std::endl;
//    std::cout << "i = " << i << " sums = " << temp_sums[i] << " cum sums = " << temp_cum_sums[i] << " new sums = " << temp_new_sums[i] << std::endl;

//  std:: cout << "nb cumulative sums = " << nb_cumulative_sums << " sums_sums0 = " << temp_sums_sums[0] << " sums_sums1 = " << temp_sums_sums[1] << std::endl;
  for (int i=0; i<1025; i++)
    std::cout << "I1 = " << i << " " << edge_indices[i] << " vs " << temp_v[i] << std::endl;
  std::cout << "------------------------------------------------\n";
  for (int i=nb_doublets-10; i<nb_doublets+1; i++)
    std::cout << "I2 = " << i << " " << edge_indices[i] << " vs " << temp_v[i] << std::endl;
  std::cout << "------------------------------------------------\n";
  for (int i=512*512-10; i<512*512+10; i++)
    std::cout << "I3 = " << i << " " << edge_indices[i] << " vs " << temp_v[i] << std::endl;
  std::cout << "------------------------------------------------\n";
  for (int i=510; i<nb_sums+1; i++)
    std::cout << "sums = " << temp_sums[i] << " / cum sums = " << temp_cum_sums[i] << std::endl;
  std::cout << "------------------------------------------------\n";
  for (int i=0; i<nb_cumulative_sums+1; i++)
    std::cout << "sums sums = " << temp_sums_sums[i] << std::endl;
  for (int i=1; i<nb_doublets+1; i++)
    if (!temp_v[i]) {
      std::cout << "nb sums = " << nb_sums << "cum sums = " << temp_cum_sums << std::endl;
      std::cout << "nb cumulative sums = " << nb_cumulative_sums << std::endl;
      std::cout << "i = " << i << " " << edge_indices[i] << " vs " << temp_v[i] << std::endl;
      exit(0);
    }
// end of debug code ----------------------------------------------------------------------------------------------------------------------------------------------------

  cudaMemcpy (cuda_nb_edges, edge_indices.data(), edge_indices.size() * sizeof(int), cudaMemcpyHostToDevice);
///  cudaMemcpy (cuda_edge_indices, cuda_nb_edges, (nb_doublets+1) * sizeof(int), cudaMemcpyDeviceToDevice);
///  sum_edges<<<grid2d,block2d_dim>>> (nb_doublets, cuda_edge_indices, cuda_nb_edges);
//  sum_edges<<<grid2d,block2d_dim>>> (nb_doublets, cuda_nb_edges);
//  int *nb_connected_doublets;
//  cudaMemcpy (nb_connected_doublets, cuda_nb_edges[nb_doublets+1], sizeof(int), cudaMemcpyDeviceToHost);
//  sum_edges<<<grid2d,block2d_dim>>> (nb_doublets, nb_connected_doublets, cuda_nb_edges);
///  std::vector<int> sum_edges (nb_doublets+1);
///  cudaMemcpy (sum_edges.data(), cuda_edge_indices, (nb_doublets+1) * sizeof(int), cudaMemcpyDeviceToHost);
//  for (int i=0; i<=edge_indices.size(); i++)
///  for (int i=0; i<=10; i++)
///    if (edge_indices[i] != sum_edges[i]) {
///      std::cout << "i=" << i << " / " << edge_indices[i] << " / " << sum_edges[i] << std::endl;
///    }
///exit(0);

  int *cuda_edge_tag;
  std::vector<int> edge_tag (edge_indices[nb_doublets]);
  cudaMalloc (&cuda_edge_tag, edge_indices[nb_doublets] * sizeof(int));
  cudaMemset (cuda_edge_tag, 0, edge_indices[nb_doublets] * sizeof(int));

  // -------------------------
  // loop over module triplets
  // -------------------------

  start_triplets = clock();
  int nb_triplets = _cuda_module_map_triplet.size();
  grid_dim = ((nb_triplets + block_dim.x - 1) / block_dim.x);

  triplet_cuts<<<grid_dim,block_dim>>> (nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_z(), cuda_TThits.cuda_R(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
                                        _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                        _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                        _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                        _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                        _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                        TMath::Pi(), std::numeric_limits<T>::max(), cuda_M1_hits, cuda_M2_hits, cuda_sorted_M2_hits, cuda_nb_edges, max_edges, cuda_TThits.cuda_vertices(), cuda_edge_tag);

  cudaDeviceSynchronize();
  end_triplets = clock();

  //--------------------------
  // nodes and edges reduction
  //--------------------------

  start_reduction = clock();

  std::vector<int> reduced_edge_indices (nb_doublets+1);
  int* cuda_reduced_edge_indices;
  cudaMalloc (&cuda_reduced_edge_indices, (nb_doublets+1) * sizeof(int));
  cudaMemcpy (cuda_TThits.vertices().data(), cuda_TThits.cuda_vertices(), cuda_TThits.size() * sizeof(int), cudaMemcpyDeviceToHost);

  grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
  count_doublet_edges<<<grid_dim,block_dim>>> (nb_doublets, cuda_nb_edges, cuda_edge_tag, cuda_reduced_edge_indices);

  cudaMemcpy (reduced_edge_indices.data(), cuda_reduced_edge_indices, (nb_doublets+1) * sizeof(int), cudaMemcpyDeviceToHost);
  reduced_edge_indices[0] = 0;

  // build graph vertices
  int nb_vertices = 0;
  for (int i=0; i<cuda_TThits.size(); i++)
    if (cuda_TThits.vertices()[i]) {
      cuda_TThits.vertices()[i] = nb_vertices;
      nb_vertices++;
      _hit_id.push_back (cuda_TThits.hit_id(i));
    }

  cuda_TThits.DeviceToHost();

  for (int i=1; i<=nb_doublets; i++)
    reduced_edge_indices[i] += reduced_edge_indices[i-1];

  cudaMemcpy (cuda_reduced_edge_indices, reduced_edge_indices.data(), (nb_doublets+1) * sizeof(int), cudaMemcpyHostToDevice);

  int nb_connected_edges = reduced_edge_indices[nb_doublets];
  int *cuda_reduced_M1_hits, *cuda_reduced_M2_hits;
  data_type1 *cuda_reduced_dR, *cuda_reduced_dz, *cuda_reduced_deta, *cuda_reduced_dphi;
  _dR = _dz = _deta = _dphi = std::vector<T> (nb_connected_edges);
  cudaMalloc (&cuda_reduced_M1_hits, nb_connected_edges * sizeof(int));
  cudaMalloc (&cuda_reduced_M2_hits, nb_connected_edges * sizeof(int));
  cudaMalloc (&cuda_reduced_dR, nb_connected_edges * sizeof(data_type1));
  cudaMalloc (&cuda_reduced_dz, nb_connected_edges * sizeof(data_type1));
  cudaMalloc (&cuda_reduced_deta, nb_connected_edges * sizeof(data_type1));
  cudaMalloc (&cuda_reduced_dphi, nb_connected_edges * sizeof(data_type1));

  reduce_edges<<<grid_dim,block_dim>>> (edge_tag.size(), cuda_M1_hits, cuda_M2_hits, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_edge_tag, cuda_nb_edges, cuda_reduced_edge_indices, max_edges,
                                        cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(), cuda_reduced_dR, cuda_reduced_dz, cuda_reduced_deta, cuda_reduced_dphi, TMath::Pi());

  cudaDeviceSynchronize();
  end_reduction = clock();

  // --------------------
  // copy data GPU -> CPU
  // --------------------

  start_memcpy = clock();
  _M1_hits = std::vector<int> (nb_connected_edges);
  _M2_hits = std::vector<int> (nb_connected_edges);
  cudaMemcpy (_M1_hits.data(), cuda_reduced_M1_hits, nb_connected_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (_M2_hits.data(), cuda_reduced_M2_hits, nb_connected_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (_dR.data(), cuda_reduced_dR, nb_connected_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaMemcpy (_dz.data(), cuda_reduced_dz, nb_connected_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaMemcpy (_deta.data(), cuda_reduced_deta, nb_connected_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaMemcpy (_dphi.data(), cuda_reduced_dphi, nb_connected_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
  end_memcpy = clock();

  // free memory on GPU
  start_free = clock();
  cudaFree (cuda_reduced_dphi);
  cudaFree (cuda_reduced_deta);
  cudaFree (cuda_reduced_dz);
  cudaFree (cuda_reduced_dR);
  cudaFree (cuda_reduced_M2_hits);
  cudaFree (cuda_reduced_M1_hits);
  cudaFree (cuda_reduced_edge_indices);
  cudaFree (cuda_edge_tag);
//  cudaFree (cuda_edge_indices);
  cudaFree (cuda_nb_edges);
  cudaFree (cuda_sorted_M2_hits);
  cudaFree (cuda_M2_hits);
  cudaFree (cuda_M1_hits);

  cudaDeviceSynchronize();
  end_free = clock();

  for (int i=1; i<nb_doublets; i++)
    if (nb_edges[i] >= max_edges) {
      std::cout << red << "ERROR: element " << i << " increase max edges value to (at least) " << nb_edges[i] << reset;
    }

  for (int i=0; i<_hit_id.size(); i++) {
    cuda_TThits.get(_hit_id[i]);
    G.add_vertex (cuda_TThits.hit_id(), cuda_TThits.R(), cuda_TThits.z(), cuda_TThits.eta(), cuda_TThits.phi());
  }

  for (int i=0; i<nb_connected_edges; i++) {
    edge<T> edg (_deta[i], _dphi[i], _dR[i], _dz[i]);
    G.add_edge (cuda_TThits.vertices()[_M1_hits[i]], cuda_TThits.vertices()[_M2_hits[i]], edg);
  }

  std::cout << "nb nodes = " << _hit_id.size() << std::endl;
//  std::cout << "nb edges after MD cuts = " << edge_indices[nb_doublets] << std::endl;
  std::cout << "nb edges after MT cuts = " << nb_connected_edges << std::endl;

  end = clock ();


  std::cout << "cpu time for doublets loop: " << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << std::endl;

  cudaMemcpy (nb_edges.data(), cuda_nb_edges, nb_doublets * sizeof(int), cudaMemcpyDeviceToHost);
  int sum = 0;
  int max_nb_elts = 0;
  for (int i=0; i<nb_doublets; i++) {
//    std::cout << "nb edges = " << nb_edges[i] << std::endl;
    sum += nb_edges[i];
    if (max_nb_elts < nb_edges[i]) max_nb_elts = nb_edges[i];
  }

  std::cout << cyan << "cpu time for hits copy to GPU memory: " << (long double)(end_cpy - start_cpy) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for hits decorations: " << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for memory allocation: " << (long double)(end_alloc - start_alloc) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for doublets selection: " << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for sum edges: " << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for triplets selection (loop only - no i/o): " << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for reduction: " << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to copy data from device to host: " << (long double)(end_memcpy - start_memcpy) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to free memory: " << (long double)(end_free - start_free) / CLOCKS_PER_SEC << reset;
  std::cout << red << "cpu time for event processing (loop only - no i/o - no graphml): " << (long double)(end_free - start) / CLOCKS_PER_SEC << reset;
  std::cout << magenta << "cpu time for global selection (graphml construction): " << (long double)(end - start) / CLOCKS_PER_SEC << reset;

_save_graph_graphml = false; // delete this
  if (_save_graph_graphml) {
    std::cout << "writing output in directory " << _output_dir << std::endl;
    std::cout << "event id = " << event_id << std::endl;
    G.save (event_id, _output_dir, _extra_features);
//        if (_true_graph) G_true.save (event_id, _output_dir);
  }

  std::ofstream outfile;
  outfile.open("excel-data.txt", std::ios_base::app);

  outfile << (long double)(end_free - start_doublets) / CLOCKS_PER_SEC << ","
            <<  nb_connected_edges << ","
            << _hit_id.size() << ","
            << (long double)(end_cpy - start_cpy) / CLOCKS_PER_SEC << ","
            << (long double)(end_deco - start_deco) / CLOCKS_PER_SEC << ","
            << (long double)(end_alloc - start_alloc) / CLOCKS_PER_SEC << ","
            << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << ","
            << (long double)(end_sum - start_sum) / CLOCKS_PER_SEC << ","
            << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << ","
            << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << ","
            << (long double)(end_memcpy - start_memcpy) / CLOCKS_PER_SEC << ","
            << (long double)(end_free - start_free) / CLOCKS_PER_SEC
            << std::endl;
  outfile.close();
/*
      if (_save_graph_npz) {
        G.save_npz (event_id, _output_dir, _extra_features);
        if (_true_graph) G_true.save_npz (event_id, _output_dir);
      }

      if (_save_graph_pyg) {
        G.save_pyg (event_id, _output_dir, _extra_features);
        //if (_true_graph) G_true.save_pyg (event_id, _output_dir);
      }
  */

  if (_save_graph_csv) {
    G.save_csv (event_id, _output_dir, _extra_features);
    //        if (_true_graph) G_true.save (event_id, _output_dir);
  }


  end_main = clock();
  std::cout << "cpu time for GraphCreatorWriterModuleTriplet: " << (long double)(end_main - start_main) / CLOCKS_PER_SEC << std::endl;
}
