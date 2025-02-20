/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "nodes.cuh"

//=====GPU functions for nodes===============================================


//=====CPU functions for nodes===============================================

//---------------------------
template <class T>
CUDA_nodes<T>::~CUDA_nodes ()
//---------------------------
{
  if (_nb_nodes) {
    cudaFree (_cuda_phi);
    cudaFree (_cuda_eta);
    cudaFree (_cuda_z);
    cudaFree (_cuda_R);
    cudaFree (_cuda_hit_id);
  }
}

//------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_nodes<T>::reduce (CUDA_TTree_hits<T>& cuda_TThits, int* cuda_graph_vertices_sum, int nb_nodes, int blocks)
//------------------------------------------------------------------------------------------------------------------
{
  assert (!_nb_nodes);
  _nb_nodes = nb_nodes;
  int nb_hits = cuda_TThits.size();
//  int *cuda_graph_vertices_sum;
//  cudaMalloc (&cuda_graph_vertices_sum, (_nb_hits+1) * sizeof(int));
//  scan (cuda_graph_vertices_sum, cuda_TThits.cuda_vertices(), blocks, _nb_hits);
//  int nb_graph_hits;
//  cudaMemcpy (&nb_graph_hits, &(cuda_graph_vertices_sum[_nb_hits]), sizeof(int), cudaMemcpyDeviceToHost);

  cudaMalloc (&_cuda_hit_id, _nb_nodes * sizeof(uint64_t));
  cudaMalloc (&_cuda_R, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_z, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_eta, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_phi, _nb_nodes * sizeof(T));

  int grid_dim = ((nb_hits + blocks - 1) / blocks);
  compact_stream<<<grid_dim,blocks>>> (_cuda_hit_id, cuda_TThits.cuda_hit_id(), cuda_TThits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_R, cuda_TThits.cuda_R(), cuda_TThits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_z, cuda_TThits.cuda_z(), cuda_TThits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_eta, cuda_TThits.cuda_eta(), cuda_TThits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_phi, cuda_TThits.cuda_phi(), cuda_TThits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
}

//----------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_nodes<T>::reduce (CUDA_hits<T>& cuda_hits, int* cuda_graph_vertices_sum, int nb_nodes, int blocks)
//----------------------------------------------------------------------------------------------------------
{
  assert (!_nb_nodes);
  _nb_nodes = nb_nodes;
  int nb_hits = cuda_hits.size();
//  int *cuda_graph_vertices_sum;
//  cudaMalloc (&cuda_graph_vertices_sum, (_nb_hits+1) * sizeof(int));
//  scan (cuda_graph_vertices_sum, cuda_TThits.cuda_vertices(), blocks, _nb_hits);
//  int nb_graph_hits;
//  cudaMemcpy (&nb_graph_hits, &(cuda_graph_vertices_sum[_nb_hits]), sizeof(int), cudaMemcpyDeviceToHost);

  cudaMalloc (&_cuda_hit_id, _nb_nodes * sizeof(uint64_t));
  cudaMalloc (&_cuda_R, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_z, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_eta, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_phi, _nb_nodes * sizeof(T));
  cudaMalloc (&_cuda_ACORN_positions, _nb_nodes * sizeof(int));

  int grid_dim = ((nb_hits + blocks - 1) / blocks);
  compact_stream<<<grid_dim,blocks>>> (_cuda_hit_id, cuda_hits.cuda_hit_id(), cuda_hits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_R, cuda_hits.cuda_R(), cuda_hits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_z, cuda_hits.cuda_z(), cuda_hits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_eta, cuda_hits.cuda_eta(), cuda_hits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_phi, cuda_hits.cuda_phi(), cuda_hits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
  compact_stream<<<grid_dim,blocks>>> (_cuda_ACORN_positions, cuda_hits.cuda_ACORN_positions(), cuda_hits.cuda_vertices(), cuda_graph_vertices_sum, nb_hits);
}

//-------------------------
template <class T>
void CUDA_nodes<T>::kill ()
//-------------------------
{
  if (_nb_nodes) {
    cudaFree (_cuda_ACORN_positions);
    cudaFree (_cuda_phi);
    cudaFree (_cuda_eta);
    cudaFree (_cuda_z);
    cudaFree (_cuda_R);
    cudaFree (_cuda_hit_id);
  }
  _nb_nodes = 0;
}

//--------------------------------------------
template <class T>
void CUDA_nodes<T>::DeviceToHost (nodes<T>& n)
//--------------------------------------------
{
  n = nodes<T> (_nb_nodes);
  cudaMemcpy (n.hitID().data(), _cuda_hit_id, _nb_nodes * sizeof(uint64_t), cudaMemcpyDeviceToHost);
  cudaMemcpy (n.R().data(), _cuda_R, _nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
  cudaMemcpy (n.z().data(), _cuda_z, _nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
  cudaMemcpy (n.eta().data(), _cuda_eta, _nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
  cudaMemcpy (n.phi().data(), _cuda_phi, _nb_nodes * sizeof(T), cudaMemcpyDeviceToHost);
}
