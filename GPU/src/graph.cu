/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph.cuh"

//=====Private methods for graph=============================================

//=====Public methods for graph==============================================

//------------------------------------------------------------------------------------
template <class T>
CUDA_graph<T>::CUDA_graph (const std::string& events_dir, const std::string& filename)
//------------------------------------------------------------------------------------
{
  _size = 0;

  // read edges
  std::string path_ReadGraphs = events_dir + filename;
  std::ifstream file_edges (path_ReadGraphs);
  if (file_edges.fail()) throw std::invalid_argument ("Cannot open file " + events_dir + filename);

  std::string csv_content;
  file_edges >> csv_content;  // delete first line = comments

  char delimiter = ',';
  std::string v1, v2;
  std::vector<int> input_vertex, output_vertex;
  file_edges >> csv_content;  // delete first line = comments

  for (; !file_edges.eof(); _size++) {
    std::stringstream ss (csv_content);
    getline (ss, v1, delimiter);
    getline (ss, v2, delimiter);
    input_vertex.push_back (std::stoi(v1));
    output_vertex.push_back (std::stoi(v2));
    file_edges >> csv_content;  // delete first line = comments
  }

  file_edges.close();

  // sort on output vertices
  std::multimap <int, int> sorted_output_vertices;
  for (int i=0; i<_size; i++)
    sorted_output_vertices.insert (std::pair<int,int> (output_vertex[i], i));

  std::vector<int> sorted_output_vertices_edges;
  for (std::pair<int,int> vertex :sorted_output_vertices)
    sorted_output_vertices_edges.push_back(vertex.second);

  // copy data to device
  cudaMalloc (&_ivertex, _size * sizeof(int));
  cudaMalloc (&_overtex, _size * sizeof(int));
  cudaMalloc (&_sorted_overtex, _size * sizeof(int));
  cudaMemcpy (&_ivertex, input_vertex.data(), _size * sizeof(int), cudaMemcpyHostToDevice);
  cudaMemcpy (&_overtex, output_vertex.data(), _size * sizeof(int), cudaMemcpyHostToDevice);
  cudaMemcpy (&_sorted_overtex, sorted_output_vertices_edges.data(), _size * sizeof(int), cudaMemcpyHostToDevice);
}

//---------------------------
template <class T>
CUDA_graph<T>::~CUDA_graph ()
//---------------------------
{
  cudaFree (_sorted_overtex);
  cudaFree (_overtex);
  cudaFree (_ivertex);
}

/*
  // read nodes
  std::string filename="/event" + event_id + "_vertices.csv";
  std::string path_SaveGraphs = output_dir + filename;
  std::ofstream file_vertices (path_SaveGraphs);
  if (file_vertices.fail()) throw std::invalid_argument ("Cannot open file " + filename);

  std::multimap<uint64_t, std::vector<T>> vertices;
  vertex_iterator<T> vi, vi_end;
  for (boost::tie (vi, vi_end) = boost::vertices(G); vi != vi_end; ++vi)
    vertices.insert (std::pair<uint64_t, std::vector<T>> (G[*vi].hit_id(), {G[*vi].r(), G[*vi].z(), G[*vi].phi()}));

  file_vertices << "hit_id,R,z,phi \n";
  for (std::pair<uint64_t, std::vector<T>> vertex : vertices)
    file_vertices << vertex.first << "," << vertex.second[0] << "," << vertex.second[1] << "," << vertex.second[2] << std::endl;

  file_vertices.close ();
*/
