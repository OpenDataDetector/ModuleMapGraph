/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "walkthrough.cuh"

//=====GPU functions for walk through========================================

//-----------------------------------------------------------------
template <class T>
__global__ void edge_cuts (int size, T* weights, T cut, int* edges)
//-----------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  edges[i] = (weights[i] > cut);
}

//-----------------------------------------------------------------------
__global__ void first_vertex (int size, int* overtex, int* first_vertex)
//-----------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i > size) return;

  first_vertex[overtex[i]] = 0;
}

//-----------------------------------------------------------------------
//__global__ void select_edges (int size, int nb_vertices, int* ivertex, int* overtex, int* reduced_first_vertex)
__global__ void select_edges (int size, int nb_vertices, int* ivertex, int* overtex, int* reduced_first_vertex, int* edge_range)
//-----------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i > size) return;

  for (int k=0; k<nb_vertices && !edge_range[i]; k++)
    if (ivertex[i] == reduced_first_vertex[k])
      edge_range[i] = overtex[i];
}

//=====CPU functions for walk through========================================


//----------------------------------------------------------------------------------
template <class T>
CUDA_walkthrough<T>::CUDA_walkthrough (boost::program_options::variables_map &po_vm)
//----------------------------------------------------------------------------------
{
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _output_dir = po_vm["output-dir"].as<std::string>();
  _module_map_dir = po_vm["input-module-map"].template as<std::string>();

  // log all vertices events filenames
  std::string log_vertices_filenames = "events-vertices.txt";
  std::string cmd_vertices = "ls " + _events_dir + "|grep event |grep vertices.* > " + log_vertices_filenames;
  system(cmd_vertices.c_str());

  // log all edges events filenames
  std::string log_edges_filenames = "events-edges.txt";
  std::string cmd_edges = "ls " + _events_dir + "|grep event |grep edges.* > " + log_edges_filenames;
  system(cmd_edges.c_str());

  // open files containing events filenames
  std::ifstream v_file (log_vertices_filenames);
  if (v_file.fail())
    throw std::invalid_argument("Cannot open file " + log_vertices_filenames);

  std::ifstream e_file (log_edges_filenames);
  if (e_file.fail())
    throw std::invalid_argument("Cannot open file " + log_edges_filenames);

  std::string vertices_filename, edges_filename;
  v_file >> vertices_filename;
  e_file >> edges_filename;

  for (; !e_file.eof() && !v_file.eof();) {
    std::cout << "vertices filename = " << vertices_filename << std::endl;
    std::cout << "edges filename = " << edges_filename << std::endl;
    CUDA_graph<T> G (_events_dir, vertices_filename, edges_filename);
    cudaMemset (_first_vertex, 1, G.vertices() * sizeof(int));
    cudaMalloc (&_edge_range, G.edges() * sizeof(int));
    cudaMemset (_edge_range, 0, G.edges() * sizeof(int));
    e_file >> edges_filename;
    incoming_vertex(G);
//    cudaFree (_first_vertex);
    std::cout << "end step" << std::endl;
    cudaDeviceSynchronize();
  }

  e_file.close();

  module_map_triplet<T> module_map_triplet;
  module_map_triplet.read_TTree(_module_map_dir.c_str());
  if (!module_map_triplet)
    throw std::runtime_error("Cannot retrieve ModuleMap from " + _module_map_dir);

  _cuda_module_map_doublet = CUDA_module_map_doublet<T> (module_map_triplet);
  _cuda_module_map_doublet.HostToDevice();
  _cuda_module_map_triplet = CUDA_module_map_triplet<T> (module_map_triplet);
  _cuda_module_map_triplet.HostToDevice();

  std::cout << "# of modules = " << module_map_triplet.module_map().size() << std::endl;
}


//----------------------------------------------------------------------------------
template <class T>
void CUDA_walkthrough<T>::incoming_vertex (const CUDA_graph<T>& G)
//----------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_cut, end_cut;
  clock_t start_stream_reduction, end_stream_reduction;
  start = clock();

  int blocks = 512;
  dim3 block_dim = blocks;
  dim3 grid_dim = ((G.edges() + block_dim.x - 1) / block_dim.x);

/*
// debug scan
  int nelts =3*512*512;
  std::vector<int> v (nelts);
  for (int i=0; i<nelts; i++)
    v[i] = i;
  int *cudav;
  cudaMalloc (&cudav, nelts * sizeof(int));
  cudaMemcpy (cudav, v.data(), nelts * sizeof(int), cudaMemcpyHostToDevice);
  int *cudaw;
  cudaMalloc (&cudaw, (nelts+1) * sizeof(int));
  scan (cudaw, cudav, blocks, nelts);
  std::vector<int> w (nelts+1);
  cudaMemcpy (w.data(), cudaw, (nelts+1) * sizeof(int), cudaMemcpyDeviceToHost);
  for (int i=0; i<=nelts; i++)
    std::cout << "i = " << i << " : " << i * (i-1) /2 << " vs " << w[i] << std::endl;
  exit(0);
// end debug scan
*/


  // -------------------
  // cuts on edge weight (weights are issued by the GNN algorithm)
  // -------------------
  
  start_cut = clock();

  T cut = 0.01;
  int *cuda_edge_indices;
  cudaMalloc (&cuda_edge_indices, G.edges() * sizeof(int));
  edge_cuts<<<grid_dim,block_dim>>> (G.edges(), G.weights(), cut, cuda_edge_indices);

  end_cut = clock ();
  std::cout << magenta << "edge cuts: " << (long double)(end_cut-start_cut)/CLOCKS_PER_SEC << reset;

  // ----------------------
  // sum nb of edges (scan)
  //-----------------------

  clock_t start_scan = clock();
  int *cuda_edge_sum;
  cudaMalloc (&cuda_edge_sum, (G.edges() + 1) * sizeof(int));
  scan (cuda_edge_sum, cuda_edge_indices, blocks, G.edges());

  clock_t end_scan = clock();

  std::cout << magenta << "scan: " << (long double)(end_scan-start_scan)/CLOCKS_PER_SEC << reset;

  std::vector<int> edge_indices (G.edges());
  cudaMemcpy (edge_indices.data(), cuda_edge_indices, G.edges() * sizeof(int), cudaMemcpyDeviceToHost);
  std::vector<int> cp_sums (G.edges()+1), sums;
  cudaMemcpy (cp_sums.data(), cuda_edge_sum, (G.edges()+1) * sizeof(int), cudaMemcpyDeviceToHost);

  int nb_edges = 0;  

sums.push_back(0);
  for (int i=0; i<G.edges(); i++) {
    nb_edges += edge_indices[i];
    sums.push_back (sums[i]+edge_indices[i]);
    if (sums[i+1] != cp_sums[i+1]) {
      std::cout << "i= " << i+1 << " : " << sums[i+1] << " vs " << cp_sums[i+1] << " / " << nb_edges << std::endl;
      exit(0);
    }
  }

//  cudaMemcpy (cuda_edge_indices, edge_indices.data(), G.edges() * sizeof(int), cudaMemcpyHostToDevice);
  cudaMemcpy (&nb_edges, & cuda_edge_sum[G.edges()+1], sizeof(int), cudaMemcpyDeviceToHost);

  std::cout << "nb edges after cut = " << nb_edges << std::endl;


//  cudaMemcpy (&nb_edges, &(cuda_edge_sum[G.edges()]), sizeof(int), cudaMemcpyDeviceToHost);

  // ------------------------------------
  // stream reduction of hits and weigths
  // ------------------------------------

  start_stream_reduction = clock();

  int *reduced_vertices_in;
  cudaMalloc (&reduced_vertices_in, nb_edges * sizeof(int));
  compact_stream<int><<<grid_dim,block_dim>>> (reduced_vertices_in, G.vertices_in(), cuda_edge_indices, cuda_edge_sum, G.edges());

  int *reduced_vertices_out;
  cudaMalloc (&reduced_vertices_out, nb_edges * sizeof(int));
  compact_stream<int><<<grid_dim,block_dim>>> (reduced_vertices_out, G.vertices_out(), cuda_edge_indices, cuda_edge_sum, G.edges());

  T *reduced_weights;
  cudaMalloc (&reduced_weights, nb_edges * sizeof(T));
  compact_stream<T><<<grid_dim,block_dim>>> (reduced_weights, G.weights(), cuda_edge_indices, cuda_edge_sum, G.edges());

  end_stream_reduction = clock();

  std::cout << magenta << "stream reduction: " << (long double)(end_stream_reduction-start_stream_reduction)/CLOCKS_PER_SEC << reset;


  // ---------------------
  // look for 1st vertices
  // ---------------------

  grid_dim = ((nb_edges + block_dim.x - 1) / block_dim.x);
  cudaMalloc (&_first_vertex, nb_edges * sizeof(int));

  first_vertex<<<grid_dim,block_dim>>> (nb_edges, reduced_vertices_out, _first_vertex);

  std::cout << "nb vertices = " << nb_edges << std::endl;
  std::vector<int> first_vertex (nb_edges);
  cudaMemcpy (first_vertex.data(), _first_vertex, nb_edges * sizeof(int), cudaMemcpyDeviceToHost);


  std::vector<int> first_vertex_sum;
  first_vertex_sum.push_back(0);
  for (int i=0; i<nb_edges; i++)
    first_vertex_sum.push_back (first_vertex_sum[i] + first_vertex[i]);

  //std::cout << "nb of edges = " << G.edges() << std::endl;
  //std::cout << "nb of edges as 1st component = " << G.edges() - reduced_edges.size() << std::endl;
  //std::cout << "nb of reduced edges = " << reduced_edges.size() << std::endl;
  cudaFree (cuda_edge_indices);

  end = clock ();
  std::cout << magenta << "incoming vertex cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
}
