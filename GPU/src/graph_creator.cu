/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph_creator.cuh"

#include <cuda_runtime_api.h>
#include <cuda.h>

#include <algorithm>
#include <sstream>
//=====GPU functions for graph creator=======================================

inline __global__ void print_value (int* vector, int pos)
{
  printf ("vector value at %d = %d \n", pos, vector[pos]);
}


inline __global__ void print (bool* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}
inline __global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
}
inline __global__ void print (float *vector, int size) {
  for (int i=0; i<size; ++i) 
		printf("%f ", vector[i]);
}
inline __global__ void print (uint64_t *vector, int size) {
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

//--------------------------------------------------------------------------------------
template <class T>
CUDA_graph_creator<T>::CUDA_graph_creator (boost::program_options::variables_map &po_vm)
//--------------------------------------------------------------------------------------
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

  if (_strip_hit_pair)
  {
    _strip_module_DB = strip_module_DB<data_type2>(po_vm["input-strip-modules"].as<std::string>());
    _extra_features = true;
  }

  if (_module_map_dir.empty())
    throw std::invalid_argument ("Missing Module Map");

  size_t f, t;
  cudaDeviceReset();
  cudaSetDevice(1);
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: free memory " << f/pow(1024,3) << " Go / " << t/pow(1024,3) << "Go" << std::endl;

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

  for (; !h_file.eof() && !p_file.eof();)
  {
    build (hits_filename, particles_filename);

h_file >> hits_filename;
p_file >> particles_filename;
}

h_file.close();
p_file.close();
}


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

//-------------------------------------------------------------------------------------------
template <class T>
void CUDA_graph_creator<T>::build (std::string hits_filename, std::string particles_filename)
//-------------------------------------------------------------------------------------------
{
graph_building_stats stats;
stats.start_main = clock();

std::vector<T> _R, _z, _eta, _phi;
std::vector<T> _dR, _dz, _deta, _dphi;
std::vector<int> _M1_hits, _M2_hits; // edges hit M1 -> M2

std::string event_id = boost::regex_replace(hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
if (event_id != boost::regex_replace(particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
throw std::invalid_argument("hits and particules file are not part of the same event");

std::cout << green << "event location " << _events_dir + hits_filename << reset;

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

auto G = build_impl(TThits, stats, false);

stats.end = clock ();

_save_graph_graphml = false; // delete this
if (_save_graph_graphml) {
std::cout << "writing output in directory " << _output_dir << std::endl;
std::cout << "event id = " << event_id << std::endl;
G.save (event_id, _output_dir, _extra_features);
//        if (_true_graph) G_true.save (event_id, _output_dir);
}

std::ofstream outfile;
outfile.open("excel-data.txt", std::ios_base::app);

outfile << (long double)(stats.end_free - stats.start) / CLOCKS_PER_SEC << ","
        << stats.nb_graph_edges << ","
        << stats.nb_graph_hits << ","
        << (long double)(stats.end_cpy - stats.start_cpy) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_deco - stats.start_deco) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_alloc - stats.start_alloc) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_doublets - stats.start_doublets) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_sum - stats.start_sum) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_triplets - stats.start_triplets) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_reduction - stats.start_reduction) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_memcpy - stats.start_memcpy) / CLOCKS_PER_SEC << ","
        << (long double)(stats.end_free - stats.start_free) / CLOCKS_PER_SEC << ","
//            << (total_memory - free_memory)/pow(1024,3)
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

stats.end_main = clock();
std::cout << magenta << "cpu time for global selection (graphml construction): " << (long double)(stats.end - stats.start) / CLOCKS_PER_SEC << reset;
std::cout << "cpu time for GraphCreatorWriterModuleTriplet: " << (long double)(stats.end_main - stats.start_main) / CLOCKS_PER_SEC << std::endl;
}

#if 0 
#define CUDA_PRINTV(ptr, size) \
std::cout << #ptr << ": "; \
cudaDeviceSynchronize(); \
print<<<1,1>>>(ptr, size); \
cudaDeviceSynchronize(); \
std::cout << std::endl; 
#else
#define CUDA_PRINTV(ptr, size) /*nothing*/
#endif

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

#if 1
#define GPU_ERROR_CHECK(ans) { gpuAssert((ans), __FILE__, __LINE__); }
#else 
#define GPU_ERROR_CHECK(ans) /*nothing*/
#endif

template<typename T>
graph<T> CUDA_graph_creator<T>::build_impl(TTree_hits<T>& hits, graph_building_stats &stats, bool do_print)
{
auto lastError = cudaGetLastError();

stats.start_cpy_host_host = clock();
CUDA_TTree_hits<T> cuda_TThits (hits, _cuda_module_map_doublet.module_map());
stats.end_cpy_host_host = clock();

cudaDeviceSynchronize ();

stats.start = clock();

dim3 block_dim = _blocks;
// ----------------
// copy hits to GPU
//-----------------

stats.start_cpy = clock ();
cuda_TThits.HostToDevice();
stats.end_cpy = clock ();

// ------------------------------
// compute hits decoration values
// ------------------------------

stats.start_deco = clock ();
dim3 grid_dim = ((cuda_TThits.size() + block_dim.x - 1) / block_dim.x);
TTree_hits_constants<<<grid_dim,block_dim>>> (cuda_TThits.size(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_z(), cuda_TThits.cuda_R(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi());
GPU_ERROR_CHECK( cudaGetLastError() );
cudaDeviceSynchronize ();
stats.end_deco = clock ();

// Pass to 2nd impl function
CUDA_hit_data<T> hit_data;
hit_data.m_size = cuda_TThits.size();
hit_data.m_cuda_x = cuda_TThits.cuda_x();
hit_data.m_cuda_y = cuda_TThits.cuda_y();
hit_data.m_cuda_z = cuda_TThits.cuda_z();
hit_data.m_cuda_R = cuda_TThits.cuda_R();
hit_data.m_cuda_z = cuda_TThits.cuda_z();
hit_data.m_cuda_eta = cuda_TThits.cuda_eta();
hit_data.m_cuda_phi = cuda_TThits.cuda_phi();
hit_data.m_cuda_hit_id = cuda_TThits.cuda_hit_id();

int *hit_indice = cuda_TThits.cuda_hit_indice();

auto [edge_data, new_hit_data] = build_impl2(hit_data, hit_indice, stats);

auto cuda_graph_hitsID = new_hit_data.cuda_hit_id();
auto cuda_graph_R = new_hit_data.cuda_R();
auto cuda_graph_phi = new_hit_data.cuda_phi();
auto cuda_graph_eta = new_hit_data.cuda_eta();
auto cuda_graph_z = new_hit_data.cuda_z();

auto cuda_graph_dR = edge_data.cuda_graph_dR;
auto cuda_graph_dphi = edge_data.cuda_graph_dphi;
auto cuda_graph_dz = edge_data.cuda_graph_dz;
auto cuda_graph_deta = edge_data.cuda_graph_deta;
auto cuda_graph_phi_slope = edge_data.cuda_graph_phi_slope;
auto cuda_graph_r_phi_slope = edge_data.cuda_graph_r_phi_slope;

auto cuda_graph_M1_hits = edge_data.cuda_graph_M1_hits;
auto cuda_graph_M2_hits = edge_data.cuda_graph_M2_hits;

auto nb_graph_hits = new_hit_data.size();
auto nb_graph_edges = edge_data.size;

// --------------------
// copy data GPU -> CPU
// --------------------

stats.start_memcpy = clock();

std::vector<uint64_t> hitsID (nb_graph_hits);
std::vector<T> R(nb_graph_hits), z(nb_graph_hits), eta(nb_graph_hits), phi(nb_graph_hits);
cudaMemcpy (hitsID.data(), cuda_graph_hitsID, nb_graph_hits * sizeof(uint64_t), cudaMemcpyDeviceToHost);
cudaMemcpy (R.data(), cuda_graph_R, nb_graph_hits * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (z.data(), cuda_graph_z, nb_graph_hits * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (eta.data(), cuda_graph_eta, nb_graph_hits * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (phi.data(), cuda_graph_phi, nb_graph_hits * sizeof(T), cudaMemcpyDeviceToHost);

std::vector<int> M1_hits (nb_graph_edges), M2_hits (nb_graph_edges);

std::vector<T> dR(nb_graph_edges), dz(nb_graph_edges), deta(nb_graph_edges), dphi(nb_graph_edges), phi_slope(nb_graph_edges), r_phi_slope(nb_graph_edges);
cudaMemcpy (M1_hits.data(), cuda_graph_M1_hits, nb_graph_edges * sizeof(int), cudaMemcpyDeviceToHost);
cudaMemcpy (M2_hits.data(), cuda_graph_M2_hits, nb_graph_edges * sizeof(int), cudaMemcpyDeviceToHost);
cudaMemcpy (dR.data(), cuda_graph_dR, nb_graph_edges * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (dz.data(), cuda_graph_dz, nb_graph_edges * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (deta.data(), cuda_graph_deta, nb_graph_edges * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (dphi.data(), cuda_graph_dphi, nb_graph_edges * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (phi_slope.data(), cuda_graph_phi_slope, nb_graph_edges * sizeof(T), cudaMemcpyDeviceToHost);
cudaMemcpy (r_phi_slope.data(), cuda_graph_r_phi_slope, nb_graph_edges * sizeof(T), cudaMemcpyDeviceToHost);

cudaDeviceSynchronize();
stats.end_memcpy = clock();


// get memory info
size_t free_memory, total_memory;
cudaMemGetInfo (&free_memory, &total_memory);

/*
//----------------------------------------------------------------------------------
// check _max_edges is correctly calibrated - comment this part for performance tests
// do not move this test - must be executed before cudaFree
std::vector<int> nb_edges (nb_doublets);
cudaMemcpy (nb_edges.data(), cuda_nb_edges, nb_doublets * sizeof(int), cudaMemcpyDeviceToHost);
for (int i=0; i<nb_doublets; i++)
if (nb_edges[i] >= _max_edges-2) {
  std::cout << red << "ERROR: element " << i << " increase max edges value - actual value is over " << nb_edges[i] << reset;
  exit(0);
}
//----------------------------------------------------------------------------------
*/

//-------------------
// free memory on GPU
//-------------------

stats.start_free = clock();

cudaFree (cuda_graph_r_phi_slope);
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
cudaFree (cuda_graph_hitsID);

cudaDeviceSynchronize();
stats.end_free = clock();

graph<T> G;
for (int i=0; i<nb_graph_hits; i++)
vertex_type<T> v1 = G.add_vertex (hitsID[i], R[i], z[i], eta[i], phi[i]);

for (int i=0; i<nb_graph_edges; i++) {
edge<T> edg (deta[i], dphi[i], dR[i], dz[i], phi_slope[i], r_phi_slope[i]);
G.add_edge (M1_hits[i], M2_hits[i], edg);
}

if(do_print) {
std::cout << "nb nodes = " << stats.nb_graph_hits << std::endl;
std::cout << "nb edges after MD cuts = " << stats.nb_doublet_edges << std::endl;
std::cout << "nb edges after MT cuts = " << stats.nb_graph_edges << std::endl;

std::cout << "cpu time for doublets loop: " << (long double)(stats.end_doublets - stats.start_doublets) / CLOCKS_PER_SEC << std::endl;
std::cout << cyan << "cpu time for hits copy in datastructure: " << (long double)(stats.end_cpy_host_host - stats.start_cpy_host_host) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for hits copy to GPU memory: " << (long double)(stats.end_cpy - stats.start_cpy) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for hits decorations: " << (long double)(stats.end_deco - stats.start_deco) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for memory allocation: " << (long double)(stats.end_alloc - stats.start_alloc) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for doublets selection: " << (long double)(stats.end_doublets - stats.start_doublets) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for sum edges: " << (long double)(stats.end_sum - stats.start_sum) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for geometric cuts (doublets only): " << (long double)(stats.end_geocuts - stats.start_geocuts) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for triplets selection: " << (long double)(stats.end_triplets - stats.start_triplets) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time for reduction: " << (long double)(stats.end_reduction - stats.start_reduction) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time to copy data from device to host: " << (long double)(stats.end_memcpy - stats.start_memcpy) / CLOCKS_PER_SEC << reset;
std::cout << cyan << "cpu time to free memory: " << (long double)(stats.end_free - stats.start_free) / CLOCKS_PER_SEC << reset;
std::cout << red << "cpu time for event processing (loop only - no i/o - no graphml): " << (long double)(stats.end_free - stats.start) / CLOCKS_PER_SEC << reset;
std::cout << blue << "CUDA infos: used memory " << (stats.total_memory - stats.free_memory)/pow(1024,3) << " Go / " << stats.total_memory/pow(1024,3) << "Go" << reset;
}
lastError = cudaGetLastError();

return G;

}


template<typename T>
std::pair<CUDA_edge_data<T>, CUDA_hit_data<T>> CUDA_graph_creator<T>::build_impl2(CUDA_hit_data<T> cuda_TThits, int *cuda_hit_indice, graph_building_stats &stats)
{ 
dim3 block_dim = _blocks;
// ----------------------------------
// memory allocation for hits + edges
// ----------------------------------
stats.start_alloc = clock ();
int nb_doublets = _cuda_module_map_doublet.size();
int *cuda_M1_hits, *cuda_M2_hits;
GPU_ERROR_CHECK(cudaMalloc(&cuda_M1_hits, nb_doublets * _max_edges * sizeof(int)));
GPU_ERROR_CHECK(cudaMalloc(&cuda_M2_hits, nb_doublets * _max_edges * sizeof(int)));

int *cuda_nb_edges;
GPU_ERROR_CHECK(cudaMalloc(&cuda_nb_edges, nb_doublets * sizeof(int)));
stats.end_alloc = clock ();

// ---------------------------------------------
// loop over module doublets to kill connections
// ---------------------------------------------

std::cout << "hits size: " << cuda_TThits.size() << std::endl;
CUDA_PRINTV(cuda_TThits.cuda_R(), 10);
CUDA_PRINTV(cuda_TThits.cuda_R()+cuda_TThits.size()-10, 10);
CUDA_PRINTV(cuda_TThits.cuda_phi(), 10);
CUDA_PRINTV(cuda_TThits.cuda_phi()+cuda_TThits.size()-10, 10);
CUDA_PRINTV(cuda_TThits.cuda_eta(), 10);
CUDA_PRINTV(cuda_TThits.cuda_eta()+cuda_TThits.size()-10, 10);
CUDA_PRINTV(cuda_TThits.cuda_z(), 10);
CUDA_PRINTV(cuda_TThits.cuda_z()+cuda_TThits.size()-10, 10);
CUDA_PRINTV(cuda_hit_indice, 10);
CUDA_PRINTV(cuda_hit_indice+_cuda_module_map_doublet.module_map().size()-10, 10);

stats.start_doublets = clock();
dim3 grid_dim = ((nb_doublets + block_dim.x - 1) / block_dim.x);
doublet_cuts<T><<<grid_dim,block_dim>>> (nb_doublets, _cuda_module_map_doublet.cuda_module1(), _cuda_module_map_doublet.cuda_module2(), cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(),
                                      _cuda_module_map_doublet.cuda_z0_min(), _cuda_module_map_doublet.cuda_z0_max(), _cuda_module_map_doublet.cuda_deta_min(), _cuda_module_map_doublet.cuda_deta_max(),
                                      _cuda_module_map_doublet.cuda_phi_slope_min(), _cuda_module_map_doublet.cuda_phi_slope_max(), _cuda_module_map_doublet.cuda_dphi_min(), _cuda_module_map_doublet.cuda_dphi_max(),
                                      cuda_hit_indice, TMath::Pi(), std::numeric_limits<T>::max(), cuda_M1_hits, cuda_M2_hits, cuda_nb_edges, _max_edges);
GPU_ERROR_CHECK( cudaGetLastError() );
cudaDeviceSynchronize ();
stats.end_doublets = clock();

CUDA_PRINTV(cuda_nb_edges, 10)
CUDA_PRINTV(cuda_M1_hits, 10)
//----------------
// sum nb of edges
//----------------

stats.start_sum = clock();

int *cuda_edge_sum;
GPU_ERROR_CHECK(cudaMalloc (&cuda_edge_sum, (nb_doublets+1) * sizeof(int)));
scan (cuda_edge_sum, cuda_nb_edges, _blocks, nb_doublets);

//---------------------------------------------
// reduce nb of hits and sort by hid id M2 hits
//---------------------------------------------

int &nb_doublet_edges = stats.nb_doublet_edges;
GPU_ERROR_CHECK(cudaMemcpy(&nb_doublet_edges, &(cuda_edge_sum[nb_doublets]), sizeof(int), cudaMemcpyDeviceToHost));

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

stats.end_sum = clock();

// -----------------------------
// build doublets geometric cuts
// -----------------------------

stats.start_geocuts = clock();

T *cuda_z0, *cuda_phi_slope, *cuda_deta, *cuda_dphi;
GPU_ERROR_CHECK(cudaMalloc (&cuda_z0, nb_doublet_edges * sizeof(T)));
GPU_ERROR_CHECK(cudaMalloc (&cuda_phi_slope, nb_doublet_edges * sizeof(T)));
GPU_ERROR_CHECK(cudaMalloc (&cuda_deta, nb_doublet_edges * sizeof(T)));
GPU_ERROR_CHECK(cudaMalloc (&cuda_dphi, nb_doublet_edges * sizeof(T)));
grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
hits_geometric_cuts<<<grid_dim,block_dim>>> (cuda_z0, cuda_phi_slope, cuda_deta, cuda_dphi, cuda_reduced_M1_hits, cuda_reduced_M2_hits, cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_TThits.cuda_eta(), cuda_TThits.cuda_phi(), TMath::Pi(), std::numeric_limits<T>::max(), nb_doublet_edges);
// free mem at the end

CUDA_mask cuda_edge_tag (nb_doublet_edges);
GPU_ERROR_CHECK(cudaMemset (cuda_edge_tag.cuda_mask(), 0, nb_doublet_edges * sizeof(bool)));

cudaDeviceSynchronize();
stats.end_geocuts = clock();

cudaDeviceSynchronize();
stats.end_geocuts = clock();

// -------------------------
// loop over module triplets
// -------------------------
CUDA_PRINTV(cuda_sorted_M2_hits, 10)
stats.start_triplets = clock();
int nb_triplets = _cuda_module_map_triplet.size();
grid_dim = ((nb_triplets + block_dim.x - 1) / block_dim.x);

int *cuda_vertices;
GPU_ERROR_CHECK(cudaMalloc(&cuda_vertices, cuda_TThits.size() * sizeof(int)));
GPU_ERROR_CHECK(cudaMemset (cuda_vertices, 0, cuda_TThits.size() * sizeof(int)));

triplet_cuts<T><<<grid_dim,block_dim>>> (nb_triplets, _cuda_module_map_triplet.cuda_module12_map(), _cuda_module_map_triplet.cuda_module23_map(), cuda_TThits.cuda_x(), cuda_TThits.cuda_y(), cuda_TThits.cuda_z(), cuda_TThits.cuda_R(),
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
stats.end_triplets = clock();

//----------------
// edges reduction
//----------------

stats.start_reduction = clock();

stats.nb_graph_edges = cuda_edge_tag.scan (_blocks);
int &nb_graph_edges = stats.nb_graph_edges;

int *cuda_graph_M1_hits, *cuda_graph_M2_hits;
T *cuda_reduced_dR, *cuda_reduced_dz, *cuda_reduced_deta, *cuda_reduced_dphi;
T *cuda_graph_dR, *cuda_graph_dz, *cuda_graph_deta, *cuda_graph_dphi, *cuda_graph_phi_slope, *cuda_graph_r_phi_slope;
cudaMalloc (&cuda_graph_M1_hits, nb_graph_edges * sizeof(int));
cudaMalloc (&cuda_graph_M2_hits, nb_graph_edges * sizeof(int));
cudaMalloc (&cuda_graph_deta, nb_graph_edges * sizeof(T));
cudaMalloc (&cuda_graph_dphi, nb_graph_edges * sizeof(T));
cudaMalloc (&cuda_graph_phi_slope, nb_graph_edges * sizeof(T));

grid_dim = ((nb_doublet_edges + block_dim.x - 1) / block_dim.x);
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_M1_hits, cuda_reduced_M1_hits, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_M2_hits, cuda_reduced_M2_hits, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_deta, cuda_deta, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_dphi, cuda_dphi, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_phi_slope, cuda_phi_slope, cuda_edge_tag.cuda_mask(), cuda_edge_tag.cuda_mask_sum(), nb_doublet_edges);
GPU_ERROR_CHECK( cudaGetLastError() );

std::cout << "nb_graph_edges: " << nb_graph_edges << std::endl;
CUDA_PRINTV(cuda_graph_M1_hits, 10);
CUDA_PRINTV(cuda_graph_M2_hits, 10);
CUDA_PRINTV(cuda_graph_M1_hits+nb_graph_edges-10, 10);
CUDA_PRINTV(cuda_graph_M2_hits+nb_graph_edges-10, 10);

//----------------
// nodes reduction
//----------------

int nb_hits = cuda_TThits.size();
int *cuda_graph_vertices_sum;
cudaMalloc (&cuda_graph_vertices_sum, (nb_hits+1) * sizeof(int));
scan (cuda_graph_vertices_sum, cuda_vertices, _blocks, nb_hits);
int &nb_graph_hits = stats.nb_graph_hits;
cudaMemcpy (&nb_graph_hits, &(cuda_graph_vertices_sum[nb_hits]), sizeof(int), cudaMemcpyDeviceToHost);

uint64_t *cuda_graph_hitsID;
T *cuda_graph_R, *cuda_graph_z, *cuda_graph_eta, *cuda_graph_phi;
cudaMalloc (&cuda_graph_hitsID, nb_graph_hits * sizeof(uint64_t));
cudaMalloc (&cuda_graph_R, nb_graph_hits * sizeof(T));
cudaMalloc (&cuda_graph_z, nb_graph_hits * sizeof(T));
cudaMalloc (&cuda_graph_eta, nb_graph_hits * sizeof(T));
cudaMalloc (&cuda_graph_phi, nb_graph_hits * sizeof(T));

grid_dim = ((nb_hits + block_dim.x - 1) / block_dim.x);
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_hitsID, cuda_TThits.cuda_hit_id(), cuda_vertices, cuda_graph_vertices_sum, nb_hits);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_R, cuda_TThits.cuda_R(), cuda_vertices, cuda_graph_vertices_sum, nb_hits);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_z, cuda_TThits.cuda_z(), cuda_vertices, cuda_graph_vertices_sum, nb_hits);
GPU_ERROR_CHECK( cudaGetLastError() );
compact_stream<<<grid_dim,block_dim>>> (cuda_graph_phi, cuda_TThits.cuda_phi(), cuda_vertices, cuda_graph_vertices_sum, nb_hits);
GPU_ERROR_CHECK( cudaGetLastError() );

CUDA_PRINTV(cuda_graph_hitsID, 20);

cudaMalloc (&cuda_graph_dR, nb_graph_edges * sizeof(T));
cudaMalloc (&cuda_graph_dz, nb_graph_edges * sizeof(T));
cudaMalloc (&cuda_graph_r_phi_slope, nb_graph_edges * sizeof(T));
grid_dim = ((nb_graph_edges + block_dim.x - 1) / block_dim.x);
edge_features<<<grid_dim,_blocks>>> (cuda_graph_dR, cuda_graph_dz, cuda_graph_r_phi_slope, cuda_graph_M1_hits, cuda_graph_M2_hits, cuda_graph_vertices_sum, cuda_TThits.cuda_R(), cuda_TThits.cuda_z(), cuda_graph_phi_slope, TMath::Pi(), std::numeric_limits<T>::max(), nb_graph_edges);
GPU_ERROR_CHECK( cudaGetLastError() );

cudaDeviceSynchronize();
stats.end_reduction = clock();

cudaFree (cuda_dphi);
cudaFree (cuda_deta);
cudaFree (cuda_phi_slope);
cudaFree (cuda_z0);
cudaFree (cuda_sorted_M2_hits);
cudaFree (cuda_reduced_M2_hits);
cudaFree (cuda_reduced_M1_hits);
cudaFree (cuda_edge_sum);
cudaFree (cuda_nb_edges);
cudaFree (cuda_M2_hits);
cudaFree (cuda_M1_hits);
cudaFree (cuda_graph_vertices_sum);

CUDA_edge_data<T> edge_data;
edge_data.size = nb_graph_edges;
edge_data.cuda_graph_M1_hits = cuda_graph_M1_hits;
edge_data.cuda_graph_M2_hits = cuda_graph_M2_hits;
edge_data.cuda_graph_dR = cuda_graph_dR;
edge_data.cuda_graph_dz = cuda_graph_dz;
edge_data.cuda_graph_deta = cuda_graph_deta;
edge_data.cuda_graph_dphi = cuda_graph_dphi;
edge_data.cuda_graph_r_phi_slope = cuda_graph_r_phi_slope;
edge_data.cuda_graph_phi_slope = cuda_graph_phi_slope;

CUDA_hit_data<T> hit_data;
hit_data.m_size = nb_graph_hits;
hit_data.m_cuda_R = cuda_graph_R;
hit_data.m_cuda_z = cuda_graph_z;
hit_data.m_cuda_eta = cuda_graph_eta;
hit_data.m_cuda_phi = cuda_graph_phi;
hit_data.m_cuda_hit_id = cuda_graph_hitsID;
CUDA_PRINTV(edge_data.cuda_graph_M1_hits, 10);
CUDA_PRINTV(edge_data.cuda_graph_M2_hits, 10);
return {edge_data, hit_data};
}
