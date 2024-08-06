/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "edges.cuh"

__global__ void print (bool* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
    printf ("\n");
}

__global__ void print (int* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[i]);
    printf ("\n");
}

__global__ void print (float* vector, int size)
{
  for (int i=0; i<size; i++)
    printf ("%f ", vector[i]);
    printf ("\n");
}

//=====GPU functions for edges===============================================

//--------------------------------------------------------
template <class T>
__global__ void init_vector (T* vector, T value, int size)
//--------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    vector[i] = value;
}

//-------------------------------------------------
__global__ void tag (int *layer, int tag, int size)
//-------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  layer[i] = tag + i + 1;
}


//--------------------------------------------------------------------------------------
template <class T>
__global__ void duplicate_vertices (bool *mask, int *vertex, T* weight, int nb_vertices)
//--------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= nb_vertices || i >= j) return;
  if (vertex[i] != vertex[j]) return;

  int k = (weight[i] < weight[j]) ? i : j;
  mask[k] = false;
}


//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void update_weigths (int nb_source_edges, int *SourceLayer_target_vertices, T* source_layer_weights, int nb_target_edges, int *TargetLayer_source_vertices, T *target_layer_weights)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= nb_source_edges || j >= nb_target_edges) return;
  if (SourceLayer_target_vertices[i] != TargetLayer_source_vertices[j]) return;

  source_layer_weights[i] *= target_layer_weights[j];
}


//----------------------------------------------------------------------------------------------------------------------------
// current layer -> target
// previous layer -> source
// end -> beginning
__global__ void connect_edges (bool *mask, int layer_source_size, int *layer_source, int layer_target_size, int *layer_target)
//----------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= layer_source_size || j >= layer_target_size) return;

  if (layer_source[i] == layer_target[j])
    mask[j] = true;
}


//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
// current layer -> target
// previous layer -> source
// end -> beginning
__global__ void connect_edges (bool *mask, int layer_source_size, int *layer_source, int *layer_source_tags, int layer_target_size, int *layer_target, int *layer_target_tags)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= layer_source_size || j >= layer_target_size) return;

  if (layer_source[i] == layer_target[j]) {
    layer_target_tags[j] = layer_source_tags[i];
    mask[j] = true;
  }
}


//---------------------------------------------------------------------
template <class T>
__global__ void merge_edges (T* source, T* edge, int pos, int nb_edges)
//---------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges) return;

  source[pos+i] = edge[i];
}


//--------------------------------------------------------------------------------------------------
template <class T>
__global__ void dead_end_connections (T *mask, int nb_source_edges, int *SourceLayer_target_vertices, int nb_target_edges, int *TargetLayer_source_vertices)
//--------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= nb_source_edges || j >= nb_target_edges) return;

  if (SourceLayer_target_vertices[i] == TargetLayer_source_vertices[j])
    mask[i] = true;
}


//=====CPU functions for edges===============================================

//-------------------------------
template <class T>
CUDA_edges<T>::CUDA_edges (int n)
//-------------------------------
{
  _nb_edges = n;
  _tag = 0;
  cudaMalloc (&_edge_source, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_target, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_weight, _nb_edges * sizeof(T));
  cudaMalloc (&_layer_tags, _nb_edges * sizeof(int));
  cudaMemset (&_layer_tags, 0, _nb_edges * sizeof(int));
}


//---------------------------------------------------------------------------
template <class T>
CUDA_edges<T>::CUDA_edges (CUDA_edges<T>* edges, CUDA_mask& mask, int blocks)
//---------------------------------------------------------------------------
{
  build (edges, mask, blocks);

/*
  dim3 grid_dim = (((*edges)._nb_edges + blocks - 1) / blocks);

  _nb_edges = mask.scan (blocks);
  cudaMalloc (&_edge_source, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_target, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_weight, _nb_edges * sizeof(T));

  compact_stream<int><<<grid_dim,blocks>>> (_edge_source, (*edges)._edge_source, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_edge_target, (*edges)._edge_target, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<T><<<grid_dim,blocks>>> (_edge_weight, (*edges)._edge_weight, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
*/
}


//---------------------------
template <class T>
CUDA_edges<T>::~CUDA_edges ()
//---------------------------
{
  if (_nb_edges) {
    cudaFree (_edge_weight);
    cudaFree (_edge_target);
    cudaFree (_edge_source);
    cudaFree (_layer_tags);
  }
}


//---------------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::build (CUDA_edges<T>* edges, CUDA_mask& mask, int blocks)
//---------------------------------------------------------------------------
{
  dim3 grid_dim = (((*edges)._nb_edges + blocks - 1) / blocks);

  _nb_edges = mask.scan (blocks);
  _tag = (*edges)._tag;
  cudaMalloc (&_edge_source, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_target, _nb_edges * sizeof(int));
  cudaMalloc (&_edge_weight, _nb_edges * sizeof(T));
  cudaMalloc (&_layer_tags, _nb_edges * sizeof(int));

  compact_stream<int><<<grid_dim,blocks>>> (_edge_source, (*edges)._edge_source, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_edge_target, (*edges)._edge_target, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<T><<<grid_dim,blocks>>> (_edge_weight, (*edges)._edge_weight, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_layer_tags, (*edges)._layer_tags, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
}


//------------------------------------------------------
template <class T>
void CUDA_edges<T>::reduce (CUDA_mask& mask, int blocks)
//------------------------------------------------------
{
  if (!_nb_edges) return;

  CUDA_edges<T> new_edges (this, mask, blocks);
  cudaFree (_layer_tags);
  cudaFree (_edge_weight);
  cudaFree (_edge_target);
  cudaFree (_edge_source);
  _nb_edges = new_edges._nb_edges;
  _edge_source = new_edges._edge_source;
  _edge_target = new_edges._edge_target;
  _edge_weight = new_edges._edge_weight;
  _layer_tags = new_edges._layer_tags;
  new_edges._nb_edges = 0; // to avoid memory deletion of temporary object (reallocated to current object)
}


//----------------------------------------------------------------
template <class T>
void CUDA_edges<T>::tag_edges (int blocks, int previous_layer_tag)
//----------------------------------------------------------------
{
  assert (_nb_edges);
  _tag = previous_layer_tag;

  dim3 grid_dim = (_nb_edges + blocks - 1) / blocks;
  tag<<<grid_dim,blocks>>> (_layer_tags, _tag, _nb_edges);
  _tag += _nb_edges;
}


//---------------------------------------------------------------------------------------------------
template <class T>
void connect_edges (CUDA_edges<T>& source_edges_layer, CUDA_edges<T>& target_edges_layer, int blocks)
//---------------------------------------------------------------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int nb_source_edges = source_edges_layer.size();
  int nb_target_edges = target_edges_layer.size();
//  std::cout << "source edges = " << nb_source_edges << " target edges = " << nb_target_edges << std::endl;
  int size_source = (nb_source_edges + blocks_2D - 1) / blocks_2D;
  int size_target = (nb_target_edges + blocks_2D - 1) / blocks_2D;

  dim3 grid_dim_2D (size_target, size_target);
  dim3 grid_dim ((nb_target_edges + blocks - 1) / blocks);
  CUDA_mask duplicate_edges (nb_target_edges);
  init_vector<<<grid_dim,blocks>>> (duplicate_edges.cuda_mask(), true, nb_target_edges);
  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (duplicate_edges.cuda_mask(), target_edges_layer.source(), target_edges_layer.weight(), nb_target_edges);
  target_edges_layer.reduce (duplicate_edges, blocks);
  nb_target_edges = target_edges_layer.size();

//  print<<<1,1>>> (duplicate_edges.cuda_mask(), nb_target_edges);
//  print<<<1,1>>> (target_edges_layer.source(), nb_target_edges);
//  print<<<1,1>>> (target_edges_layer.weight(), nb_target_edges);
//  print<<<1,1>>> (source_edges_layer.weight(), nb_target_edges);

  grid_dim_2D = (size_target, size_target);
  update_weigths<<<grid_dim_2D,block_dim_2D>>> (nb_source_edges, source_edges_layer.target(), source_edges_layer.weight(), nb_target_edges, target_edges_layer.source(), target_edges_layer.weight());
//  print<<<1,1>>> (source_edges_layer.weight(), nb_target_edges);
}


//---------------------------------------------------------------------------------------------------
template <class T>
void select_edges (CUDA_edges<T>& source_edges_layer, CUDA_edges<T>& target_edges_layer, int blocks)
//---------------------------------------------------------------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int nb_source_edges = source_edges_layer.size();
  int nb_target_edges = target_edges_layer.size();
  int size_source = (nb_source_edges + blocks_2D - 1) / blocks_2D;
  int size_target = (nb_target_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (size_source, size_source);
  dim3 grid_dim ((nb_source_edges + blocks - 1) / blocks);

  CUDA_mask duplicate_edges (nb_source_edges);
  init_vector<<<grid_dim,blocks>>> (duplicate_edges.cuda_mask(), true, nb_source_edges);
  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (duplicate_edges.cuda_mask(), source_edges_layer.target(), source_edges_layer.weight(), nb_source_edges);
  source_edges_layer.reduce (duplicate_edges, blocks);
  nb_source_edges = source_edges_layer.size();
}


//---------------------------------------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::cut_new_edges (CUDA_edges<T>& target_edges_layer, int blocks)
//---------------------------------------------------------------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int nb_source_edges = _nb_edges;
  int nb_target_edges = target_edges_layer.size();
  int size_source = (nb_source_edges + blocks_2D - 1) / blocks_2D;
  int size_target = (nb_target_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (size_source, size_source);
  dim3 grid_dim ((nb_source_edges + blocks - 1) / blocks);

  CUDA_mask mask (_nb_edges);
  cudaMemset (mask.cuda_mask(), false, _nb_edges * sizeof (bool));
  dead_end_connections<<<grid_dim_2D,block_dim_2D>>> (mask.cuda_mask(), nb_source_edges, _edge_target, nb_target_edges, target_edges_layer.source());
  (*this).reduce (mask, blocks);
}


//--------------------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::sort (CUDA_mask& mask, CUDA_edges<T> source_layer, int blocks)
//--------------------------------------------------------------------------------
{
  dim3 grid_dim ((_nb_edges + blocks - 1) / blocks);

  int nb_connected_edges = mask.scan (blocks);
  CUDA_mask rmask (_nb_edges);
  reverse_mask<<<grid_dim,blocks>>> (rmask.cuda_mask(), mask.cuda_mask(), _nb_edges);
  int nb_new_edges = rmask.scan (blocks);

  if (nb_new_edges) {
    int *edges_source, *new_edges_source, *edges_target, *new_edges_target;
    T *edges_weight, *new_edges_weight;
    cudaMalloc (&edges_source, nb_connected_edges * sizeof(int));
    cudaMalloc (&edges_target, nb_connected_edges * sizeof(int));
    cudaMalloc (&edges_weight, nb_connected_edges * sizeof(T));

    compact_stream<<<grid_dim,blocks>>> (edges_source, _edge_source, mask.cuda_mask(), mask.cuda_mask_sum(), _nb_edges);
    compact_stream<<<grid_dim,blocks>>> (edges_target, _edge_target, mask.cuda_mask(), mask.cuda_mask_sum(), _nb_edges);
    compact_stream<<<grid_dim,blocks>>> (edges_weight, _edge_weight, mask.cuda_mask(), mask.cuda_mask_sum(), _nb_edges);
  }

  CUDA_mask duplicate_edges (source_layer.size());
  dim3 grid ((nb_connected_edges + blocks - 1) / blocks);
  duplicate_vertices<<<grid,blocks>>> (duplicate_edges.cuda_mask(), source_layer.source(), source_layer.weight(), source_layer.size());
  print<<<1,1>>> (duplicate_edges.cuda_mask(), source_layer.size());
//  kill_duplicates<<<grid_kill,blocks>>>> (unique.cuda_mask(), nb_connected_edges, edges_target, source_layer.size(), source_layer.source());

/*
    cudaMalloc (&new_edges_source, nb_new_edges * sizeof(int));
    cudaMalloc (&new_edges_target, nb_new_edges * sizeof(int));
    cudaMalloc (&new_edges_weight, nb_new_edges * sizeof(int));

  compact_stream<<<grid_dim,blocks>>> (new_edges_source, _edge_source, rmask.cuda_mask(), rmask.cuda_mask_sum(), _nb_edges);
  compact_stream<<<grid_dim,blocks>>> (new_edges_target, _edge_target, rmask.cuda_mask(), rmask.cuda_mask_sum(), _nb_edges);
  compact_stream<<<grid_dim,blocks>>> (new_edges_weight, _edge_weight, rmask.cuda_mask(), rmask.cuda_mask_sum(), _nb_edges);

  grid_dim = ((nb_connected_edges + blocks - 1) / blocks);
  merge_edges<<<grid_dim,blocks>>> (_edge_source, edges_source, 0, nb_connected_edges);
  merge_edges<<<grid_dim,blocks>>> (_edge_target, edges_target, 0, nb_connected_edges);
  merge_edges<<<grid_dim,blocks>>> (_edge_weight, edges_weight, 0, nb_connected_edges);

  grid_dim = ((nb_new_edges + blocks - 1) / blocks);
  merge_edges<<<grid_dim,blocks>>> (_edge_source, new_edges_source, nb_connected_edges, nb_new_edges);
  merge_edges<<<grid_dim,blocks>>> (_edge_target, new_edges_target, nb_connected_edges, nb_new_edges);
  merge_edges<<<grid_dim,blocks>>> (_edge_weight, new_edges_weight, nb_connected_edges, nb_new_edges);

  cudaFree (edges_source);
  cudaFree (edges_target);
  cudaFree (edges_weight);
  cudaFree (new_edges_source);
  cudaFree (new_edges_target);
  cudaFree (new_edges_weight);
*/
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
