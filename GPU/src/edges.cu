/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "edges.cuh"

//-------------------------------
template <class T>
CUDA_edges<T>::CUDA_edges (int n)
//-------------------------------
{
  _nb_edges = n;
  cudaMalloc (&_edge_source, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_target, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_weight, _nb_edges * sizeof(T));
}


//-------------------------------
template <class T>
CUDA_edges<T>::CUDA_edges (CUDA_edges<T>* edges, CUDA_mask& mask, int blocks)
//-------------------------------
{
  dim3 grid_dim = (((*edges)._nb_edges + blocks - 1) / blocks);

  _nb_edges = mask.scan (blocks);
  cudaMalloc (&_edge_source, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_target, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_weight, _nb_edges * sizeof(T));

  compact_stream<int><<<grid_dim,blocks>>> (_edge_source, (*edges)._edge_source, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_edge_target, (*edges)._edge_target, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<T><<<grid_dim,blocks>>> (_edge_weight, (*edges)._edge_weight, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
}


//---------------------------
template <class T>
CUDA_edges<T>::~CUDA_edges ()
//---------------------------
{
  cudaFree (_edge_weight);
  cudaFree (_edge_target);
  cudaFree (_edge_source);
}


/*
//--------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::compact (CUDA_edges<T>& edges, CUDA_mask& mask, dim3 grid_dim, int blocks)
//--------------------------------------------------------------------
{
  assert (!_nb_edges);

  dim3 grid_dim = ((edges._nb_edges + blocks - 1) / blocks);
  _nb_edges = mask.scan (blocks);
  cudaMalloc (&_edge_source, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_target, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_weight, _nb_edges * sizeof(T));

  compact_stream<int><<<grid_dim,blocks>>> (_edge_source, edges._edge_source, mask.cuda_mask(), mask.cuda_mask_sum(), edges._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_edge_target, edges._edge_target, mask.cuda_mask(), mask.cuda_mask_sum(), edges._nb_edges);
  compact_stream<T><<<grid_dim,blocks>>> ((*_edges).weight(), (*_G).weights(), mask.cuda_mask(), mask.cuda_mask_sum(), (*_G).size());
}
*/
