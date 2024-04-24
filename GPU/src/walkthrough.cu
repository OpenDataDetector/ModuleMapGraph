/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "walkthrough.cuh"

//=====GPU functions for walk through========================================

__global__ void add (int *output, int length, int *n) {
	int blockID = blockIdx.x;
	int threadID = threadIdx.x;
	int blockOffset = blockID * length;

	output[blockOffset + threadID] += n[blockID];
}

//-----------------------------------------------------------------
template <class T>
__global__ void edge_cuts (int size, T* weights, T cut, int* edges)
//-----------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i > size) return;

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
    cudaMalloc (&_first_vertex, G.vertices() * sizeof(int));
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
}

//----------------------------------------------------------------------------------
template <class T>
void CUDA_walkthrough<T>::incoming_vertex (const CUDA_graph<T>& G)
//----------------------------------------------------------------------------------
{
  clock_t start, end;
  start = clock();

  dim3 block_dim = 512;
  dim3 grid_dim = ((G.edges() + block_dim.x - 1) / block_dim.x);

  T cut = 0.01;
  int *cuda_edge_indices;
  std::vector<int> edge_indices (G.edges());
  cudaMalloc (&cuda_edge_indices, G.edges() * sizeof(int));
  edge_cuts<<<grid_dim,block_dim>>> (G.edges(), G.weights(), cut, cuda_edge_indices);
  cudaMemcpy (edge_indices.data(), cuda_edge_indices, G.edges() * sizeof(int), cudaMemcpyDeviceToHost);

  int nb_edges = 0;  
  for (int i=0; i<G.edges(); i++)
    nb_edges += edge_indices[i];
  std::cout << "nb edges after cut = " << nb_edges << std::endl;

  // look for 1st vertices
  first_vertex<<<grid_dim,block_dim>>> (G.edges(), G.vertices_out(), _first_vertex);
  cudaDeviceSynchronize();

  std::cout << "nb vertices = " << G.vertices() << std::endl;
  std::vector<int> first_vertex (G.vertices());
  cudaMemcpy (first_vertex.data(), _first_vertex, G.vertices() * sizeof(int), cudaMemcpyDeviceToHost);

//  std::vector<int> reduced_first_vertex;
//  int nb_first_vertex = 0;
//  for (int i=0; i<G.vertices(); i++)
//    if (first_vertex[i]) reduced_first_vertex.push_back (i);
//  std::cout << "nb of vertices = " << G.vertices() << std::endl;
//  std::cout << "nb of first vertices = " << reduced_first_vertex.size() << std::endl;

//  int *cuda_reduced_first_vertex;
//  cudaMalloc (&cuda_reduced_first_vertex, reduced_first_vertex.size() * sizeof(int));
//  cudaMemcpy (cuda_reduced_first_vertex, reduced_first_vertex.data(), reduced_first_vertex.size() * sizeof(int), cudaMemcpyHostToDevice);
//  select_edges<<<grid_dim,block_dim>>> (G.edges(), reduced_first_vertex.size(), G.vertices_in(), G.vertices_out(), cuda_reduced_first_vertex, _edge_range);
//  cudaDeviceSynchronize();

//  std::vector<int> edge_range (G.edges()), reduced_edges;
//  cudaMemcpy (edge_range.data(), _edge_range, G.edges() * sizeof(int), cudaMemcpyDeviceToHost);
//  for (int i=0; i<G.edges(); i++)
//    if (!edge_range[i]) reduced_edges.push_back (edge_range[i]);

  //std::cout << "nb of edges = " << G.edges() << std::endl;
  //std::cout << "nb of edges as 1st component = " << G.edges() - reduced_edges.size() << std::endl;
  //std::cout << "nb of reduced edges = " << reduced_edges.size() << std::endl;

  end = clock ();
  std::cout << magenta << "incoming vertex cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
}
