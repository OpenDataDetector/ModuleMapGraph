/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph_creator.cuh"

//=====GPU functions for graph creator=======================================

//-----------------------------------
__device__ void swap (int &a, int &b)
//-----------------------------------
{
  int t = a;
  a = b;
  b = t;
}

//-------------------------------------------
__device__ void swap (int &a, int &b, int& c)
//-------------------------------------------
{
  int t = a;
  a = b;
  b = c;
  c = t;
}
//----------------------------------------------------------------------------
__device__ void quick_sort (int *M2_SP, int *sorted_M2_SP, int start, int end)
//----------------------------------------------------------------------------
{
  if (start >= end) return;

  // select the lefttmost element as pivot
  int pivot = M2_SP[sorted_M2_SP[start]];
  int low = start;
  int high = start;

  // traverse each element of the array
  // compare them with the pivot
  for (int j=start+1; j<=end; j++) {
    // if element smaller than pivot is found swap it with the greater element pointed by i
    if (M2_SP[sorted_M2_SP[j]] < pivot) {
      high++;
      swap (sorted_M2_SP[j], sorted_M2_SP[high], sorted_M2_SP[low]);
      low++;
    }
    else
      if (M2_SP[sorted_M2_SP[j]] == pivot) {
        high++;
        swap (sorted_M2_SP[high], sorted_M2_SP[j]);
      }
  }

  quick_sort (M2_SP, sorted_M2_SP, start, low-1);
  quick_sort (M2_SP, sorted_M2_SP, high+1, end);
}

//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
__device__ void hits_geometric_cuts (const data_type1& R1, const data_type1& R2, const data_type1& z1, const data_type1 z2, const data_type1& eta1, const data_type1& eta2, const data_type1& phi1, const data_type1& phi2,
                                     const data_type1& pi, const data_type1& max, data_type1& z0, data_type1& phi_slope, data_type1& deta, data_type1& dphi)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  data_type1 dr = R2 - R1;
  data_type1 dz = z2 - z1;
  deta = eta1 - eta2;
  dphi = phi2 - phi1;

  if (dphi > pi) dphi -= 2 * pi;
  else if (dphi < -pi) dphi += 2 * pi;

  if (dr) {
    phi_slope = dphi / dr;
    z0 = z1 - R1 * dz / dr;
  }
  else {
    z0 = (dz < 0) ? -max : max;
    phi_slope = dphi * max;
  }
}

//---------------------------------------------------------------------------------------------------------------------------------------------
__device__ bool apply_geometric_cuts (int i, const data_type1& z0, const data_type1& phi_slope, const data_type1& deta, const data_type1& dphi,
                                      data_type1 *z0_min, data_type1 *z0_max, data_type1 *deta_min, data_type1 *deta_max,
                                      data_type1 *phi_slope_min, data_type1 *phi_slope_max, data_type1 *dphi_min, data_type1 *dphi_max)
//---------------------------------------------------------------------------------------------------------------------------------------------
{
  bool accept = (z0_min[i] <= z0) * (dphi_min[i] <= dphi) * (phi_slope_min[i] <= phi_slope) * (deta_min[i] <= deta);
  accept *= (z0 <= z0_max[i]) * (dphi <= dphi_max[i]) * (phi_slope <= phi_slope_max[i]) * (deta <= deta_max[i]);

  return accept;
}

//-------------------------------------------------------------------------------------------------------------------------------------------
__device__ data_type1 Diff_dydx (data_type1 *x, data_type1 *y, data_type1 *z, const int& it1, const int& it2, const int& it3, data_type1 max)
//-------------------------------------------------------------------------------------------------------------------------------------------
{
  data_type1 dy_12 = y[it2] - y[it1];
  data_type1 dy_23 = y[it2] - y[it3];
  data_type1 dx_12 = x[it1] - x[it2];
  data_type1 dx_23 = x[it2] - x[it3];

  data_type1 diff_dydx;

  if (dx_12 && dx_23)
    diff_dydx = (dy_12 / dx_12) - (dy_23 / dx_23);
  else if (dx_12)
    diff_dydx = (dy_12 * dx_12 >= 0) ? max : -max;
  else if (dx_23)
    diff_dydx = (dy_23 * dx_23 < 0) ? max : -max;
  else
    diff_dydx = 0;

    return diff_dydx;
}

//----------------------------------------------------------------------------------------------------------------------------
__device__ data_type1 Diff_dzdr (data_type1 *R, data_type1 *z, const int& it1, const int& it2, const int& it3, data_type1 max)
//----------------------------------------------------------------------------------------------------------------------------
{
  data_type1 dz_12 = z[it2] - z[it1];
  data_type1 dz_23 = z[it3] - z[it2];
  data_type1 dr_12 = R[it2] - R[it1];
  data_type1 dr_23 = R[it3] - R[it2];

  data_type1 diff_dzdr;

  if (dr_12 && dr_23)
    diff_dzdr = (dz_12 / dr_12) - (dz_23 / dr_23);
  else if (dr_12)
    diff_dzdr = (dz_12 * dr_12 >= 0) ? max : -max;
  else if (dr_23)
    diff_dzdr = (dz_23 * dr_23 < 0) ? max : -max;
  else
    diff_dzdr = 0;

    return diff_dzdr;
}

//-----------------------------------------------------------------------------------------------------------------
__global__ void count_doublet_edges (int nb_doublets, int *edge_indices, int *edge_tag, int* reduced_edge_indices)
//-----------------------------------------------------------------------------------------------------------------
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

//-------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void doublet_cuts (int nb_doublets, int *modules1, int *modules2, data_type1 *R, data_type1 *z, data_type1 *eta, data_type1 *phi,
                              data_type1 *z0_min, data_type1 *z0_max, data_type1 *deta_min, data_type1 *deta_max,
                              data_type1 *phi_slope_min, data_type1 *phi_slope_max, data_type1 *dphi_min, data_type1 *dphi_max,
                              int *indices, data_type1 pi, data_type1 max, int *M1_SP, int *M2_SP, int* sorted_M2_SP, int *nb_edges, int max_edges)
//-------------------------------------------------------------------------------------------------------------------------------------------------
{
  // loop over module1 SP
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  int module2 = modules2[i];
  int nb_hits_M1 = indices[module1 + 1] - indices[module1];
  int nb_hits_M2 = indices[module2 + 1] - indices[module2];
  int shift = i * max_edges;
  int edges = shift;

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    data_type1 phi_SP1 = phi[k];
    data_type1 eta_SP1 = eta[k];
    data_type1 R_SP1 = R[k];
    data_type1 z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      data_type1 z0, phi_slope, deta, dphi;
      hits_geometric_cuts (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, max, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max)) {
        M1_SP[edges] = k;
        M2_SP[edges] = l;
        edges++;
      }
    }
  }

  nb_edges[i] = edges-shift;

//  if (!i) {
  for (int p=shift; p<edges; p++)
    sorted_M2_SP[p] = p;

  quick_sort (M2_SP, sorted_M2_SP, shift, edges-1);
//    for (int p=shift; p<edges; p++)
//      printf ("pos = %d, value = %d, old value = %d \n", sorted_M2_SP[p], M2_SP[sorted_M2_SP[p]], M2_SP[p]);
//  }
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void triplet_cuts (int nb_triplets, int *modules12_map, int *modules23_map, data_type1 *x, data_type1 *y, data_type1 *z, data_type1 *R, data_type1 *eta, data_type1 *phi,
                              data_type1 *MD12_z0_min, data_type1 *MD12_z0_max, data_type1 *MD12_deta_min, data_type1 *MD12_deta_max,
                              data_type1 *MD12_phi_slope_min, data_type1 *MD12_phi_slope_max, data_type1 *MD12_dphi_min, data_type1 *MD12_dphi_max,
                              data_type1 *MD23_z0_min, data_type1 *MD23_z0_max, data_type1 *MD23_deta_min, data_type1 *MD23_deta_max,
                              data_type1 *MD23_phi_slope_min, data_type1 *MD23_phi_slope_max, data_type1 *MD23_dphi_min, data_type1 *MD23_dphi_max,
                              data_type1 *diff_dydx_min, data_type1 *diff_dydx_max, data_type1 *diff_dzdr_min, data_type1 *diff_dzdr_max,
                              data_type1 pi, data_type1 max, int *M1_SP, int *M2_SP, int* sorted_M2_SP, int* edge_indices, int max_edges, int *vertices, int *edge_tag)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_triplets) return;

  int module12 = modules12_map[i];
  int module23 = modules23_map[i];

  int shift12 = module12 * max_edges;
  int shift23 = module23 * max_edges;

  int edge_shift12 = edge_indices[module12] - shift12;
  int edge_shift23 = edge_indices[module23] - shift23;

  int nb_hits_M12 = edge_indices[module12 + 1] - edge_indices[module12];
  int nb_hits_M23 = edge_indices[module23 + 1] - edge_indices[module23];

  bool hits_on_modules = nb_hits_M12 * nb_hits_M23;
  if (!hits_on_modules) return;

  int q = shift23;
  for (int k=shift12; k<shift12+nb_hits_M12; k++) {
    int p = sorted_M2_SP[k];
    int SP1 = M1_SP[p];
    int SP2 = M2_SP[p];
    bool next = (k < shift12+nb_hits_M12-1);
    if (next) next = SP2 != (M2_SP[sorted_M2_SP[k+1]]);

    data_type1 z0, phi_slope, deta, dphi;
    hits_geometric_cuts (R[SP1], R[SP2], z[SP1], z[SP2], eta[SP1], eta[SP2], phi[SP1], phi[SP2], pi, max, z0, phi_slope, deta, dphi);
    if (!apply_geometric_cuts (i, z0, phi_slope, deta, dphi, MD12_z0_min, MD12_z0_max, MD12_deta_min, MD12_deta_max, MD12_phi_slope_min, MD12_phi_slope_max, MD12_dphi_min, MD12_dphi_max)) continue;

//    int l = shift23;
    int l = q;
    for (; l<shift23+nb_hits_M23 && SP2 != M1_SP[l]; l++); // search first hit indice on M23_1 = M12_2

//    for (int l=shift23; l<shift23+nb_hits_M23; l++) {
    for (; l<shift23+nb_hits_M23 && SP2 == M1_SP[l]; l++) {
//      if (SP2 != M1_SP[l]) continue;
      int SP3 = M2_SP[l];

      hits_geometric_cuts (R[SP2], R[SP3], z[SP2], z[SP3], eta[SP2], eta[SP3], phi[SP2], phi[SP3], pi, max, z0, phi_slope, deta, dphi);
      if (!apply_geometric_cuts (i, z0, phi_slope, deta, dphi, MD23_z0_min, MD23_z0_max, MD23_deta_min, MD23_deta_max, MD23_phi_slope_min, MD23_phi_slope_max, MD23_dphi_min, MD23_dphi_max)) continue;

      data_type1 diff_dydx = Diff_dydx (x, y, z, SP1, SP2, SP3, max);
      if (!((diff_dydx >= diff_dydx_min[i]) * (diff_dydx <= diff_dydx_max[i]))) continue;

      data_type1 diff_dzdr = Diff_dzdr (R, z, SP1, SP2, SP3, max);
      if (! ((diff_dzdr >= diff_dzdr_min[i]) * (diff_dzdr <= diff_dzdr_max[i]))) continue;
      vertices[SP1] = vertices[SP2] = vertices[SP3] = true;
      edge_tag[edge_shift12+p] = edge_tag[edge_shift23+l] = true;
      if (next) q = l;
    }
  }
}


//=====Public methods for graph creator======================================

//-------------------------------------------------------------------------------------
template <class T>
CUDA_graph_creator<T>::CUDA_graph_creator(boost::program_options::variables_map &po_vm)
//-------------------------------------------------------------------------------------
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
void CUDA_graph_creator<T>::build(std::string hits_filename, std::string particles_filename)
//-------------------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_main, end_main;
  clock_t start_doublets, end_doublets;
  clock_t start_reduction, end_reduction;
  clock_t start_triplets, end_triplets;
  clock_t start_free, end_free;
  clock_t start_memcpy, end_memcpy;
  cudaEvent_t start_gpu, stop_gpu;
  cudaEventCreate(&start_gpu);
  cudaEventCreate(&stop_gpu);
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
  TTree_hits<T> TThits(_true_graph, _extra_features);
  std::filesystem::path hits_path = hits_filename;
  if (hits_path.extension() == ".csv")
  {
    hit_pts.read_csv(_events_dir, hits_filename);
    TThits = hit_pts;
  }
  else if (hits_path.extension() == ".root")
    TThits.read(_events_dir + hits_filename);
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

  // ---------------------------------------------
  // loop over module doublets to kill connections
  // ---------------------------------------------

  start = start_doublets = clock();
  cudaEventRecord(start_gpu, 0);

  dim3 block_dim = 512;
  int max_edges = 3000;

  cuda_TThits.HostToDevice();

  dim3 grid_dim = ((cuda_TThits.size() + block_dim.x - 1) / block_dim.x);
  TTree_hits_constants<<<grid_dim,block_dim>>> (cuda_TThits.size(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_z(), cuda_TThits.cuda_R(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi());
  int nb_doublets = _cuda_module_map_doublet.size();
  int **host_hits, *cuda_M1_hits, *cuda_M2_hits, *cuda_sorted_M2_hits;

  cudaMalloc (&cuda_M1_hits, nb_doublets * max_edges * sizeof(int));
  cudaMalloc (&cuda_M2_hits, nb_doublets * max_edges * sizeof(int));
  cudaMalloc (&cuda_sorted_M2_hits, nb_doublets * max_edges * sizeof(int));

  int *cuda_nb_edges;
  cudaMalloc (&cuda_nb_edges, nb_doublets * sizeof(int));
  std::vector<int> nb_edges (nb_doublets);

  grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
  doublet_cuts<<<grid_dim,block_dim>>> (nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
                                        _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                        _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                        cuda_TThits.cuda_hit_indice(), TMath::Pi(), std::numeric_limits<data_type2>::max(), cuda_M1_hits, cuda_M2_hits, cuda_sorted_M2_hits, cuda_nb_edges, max_edges);
  cudaDeviceSynchronize ();
  end_doublets = clock();
  cudaEventRecord(stop_gpu, 0);
  float elapsed = 0;
  cudaEventElapsedTime(&elapsed, start_gpu, stop_gpu);
  printf ("The elapsed time in gpu was %.2f ms \n", elapsed);
  cudaEventDestroy(start_gpu);
  cudaEventDestroy(stop_gpu);

  //----------------
  // sum nb of edges
  //----------------

  cudaMemcpy (nb_edges.data(), cuda_nb_edges, nb_doublets * sizeof(int), cudaMemcpyDeviceToHost);
  int nb_triplets = _cuda_module_map_triplet.size();
  std::vector<int> edge_indices;
  edge_indices.push_back(0);
  for (int i=0; i<nb_doublets; i++)
    edge_indices.push_back (edge_indices[i] + nb_edges[i]);
  int* cuda_edge_indices;
  cudaMalloc (&cuda_edge_indices, (nb_doublets+1) * sizeof(int));
  cudaMemcpy (cuda_edge_indices, edge_indices.data(), edge_indices.size() * sizeof(int), cudaMemcpyHostToDevice);

  int *cuda_edge_tag;
  std::vector<int> edge_tag (edge_indices[nb_doublets]);
  cudaMalloc (&cuda_edge_tag, edge_indices[nb_doublets] * sizeof(int));
  cudaMemset (cuda_edge_tag, 0, edge_indices[nb_doublets] * sizeof(int));

  // -------------------------
  // loop over module triplets
  // -------------------------

  start_triplets = clock();

  grid_dim = ((nb_triplets + block_dim.x - 1) / block_dim.x);

  triplet_cuts<<<grid_dim,block_dim>>> (nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_z(), cuda_TThits.cuda_R(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
                                        _cuda_module_map_triplet.module12().cuda_z0_min(), _cuda_module_map_triplet.module12().cuda_z0_max(), _cuda_module_map_triplet.module12().cuda_deta_min(), _cuda_module_map_triplet.module12().cuda_deta_max(),
                                        _cuda_module_map_triplet.module12().cuda_phi_slope_min(), _cuda_module_map_triplet.module12().cuda_phi_slope_max(), _cuda_module_map_triplet.module12().cuda_dphi_min(), _cuda_module_map_triplet.module12().cuda_dphi_max(),
                                        _cuda_module_map_triplet.module23().cuda_z0_min(), _cuda_module_map_triplet.module23().cuda_z0_max(), _cuda_module_map_triplet.module23().cuda_deta_min(), _cuda_module_map_triplet.module23().cuda_deta_max(),
                                        _cuda_module_map_triplet.module23().cuda_phi_slope_min(), _cuda_module_map_triplet.module23().cuda_phi_slope_max(), _cuda_module_map_triplet.module23().cuda_dphi_min(), _cuda_module_map_triplet.module23().cuda_dphi_max(),
                                        _cuda_module_map_triplet.cuda_diff_dydx_min(), _cuda_module_map_triplet.cuda_diff_dydx_max(), _cuda_module_map_triplet.cuda_diff_dzdr_min(), _cuda_module_map_triplet.cuda_diff_dzdr_max(),
                                        TMath::Pi(), std::numeric_limits<data_type2>::max(), cuda_M1_hits, cuda_M2_hits, cuda_sorted_M2_hits, cuda_edge_indices, max_edges, cuda_TThits.cuda_vertices(), cuda_edge_tag);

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
  cudaMemcpy (edge_tag.data(), cuda_edge_tag, edge_indices[nb_doublets] * sizeof(int), cudaMemcpyDeviceToHost);

  grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
  count_doublet_edges<<<grid_dim,block_dim>>> (nb_doublets, cuda_edge_indices, cuda_edge_tag, cuda_reduced_edge_indices);

  cudaMemcpy (reduced_edge_indices.data(), cuda_reduced_edge_indices, (nb_doublets+1) * sizeof(int), cudaMemcpyDeviceToHost);
  reduced_edge_indices[0] = 0;

  // build graph vertices
  int nb_vertices = 0;
  for (int i=0; i<TThits.size(); i++)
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

  reduce_edges<<<grid_dim,block_dim>>> (edge_tag.size(), cuda_M1_hits, cuda_M2_hits, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_edge_tag, cuda_edge_indices, cuda_reduced_edge_indices, max_edges,
                                        cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(), cuda_reduced_dR, cuda_reduced_dz, cuda_reduced_deta, cuda_reduced_dphi, TMath::Pi());

  cudaDeviceSynchronize();
  end_reduction = clock();

  // copy data GPU -> CPU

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
  cudaFree (cuda_M1_hits);
  cudaFree (cuda_M2_hits);
  cudaFree (cuda_sorted_M2_hits);
  cudaFree (cuda_nb_edges);
  cudaFree (cuda_edge_indices);
  cudaFree (cuda_edge_tag);
  cudaFree (cuda_reduced_edge_indices);
  cudaFree (cuda_reduced_M1_hits);
  cudaFree (cuda_reduced_M2_hits);
  cudaFree (cuda_reduced_dR);
  cudaFree (cuda_reduced_dz);
  cudaFree (cuda_reduced_deta);
  cudaFree (cuda_reduced_dphi);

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
  std::cout << "nb edges after MD cuts = " << edge_indices[nb_doublets] << std::endl;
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

  std::cout << cyan << "cpu time for doublets selection (loop only - no i/o): " << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for triplets selection (loop only - no i/o): " << (long double)(end_triplets - start_triplets) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for reduction: " << (long double)(end_reduction - start_reduction) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to copy data from device to host: " << (long double)(end_memcpy - start_memcpy) / CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time to free memory: " << (long double)(end_free - start_free) / CLOCKS_PER_SEC << reset;
  std::cout << red << "cpu time for event processing (loop only - no i/o - no graphml): " << (long double)(end_free - start_doublets) / CLOCKS_PER_SEC << reset;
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
            << (long double)(end_doublets - start_doublets) / CLOCKS_PER_SEC << ","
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
