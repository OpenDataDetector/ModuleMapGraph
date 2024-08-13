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


//-----------------------------------------------------------------------------------------------------------------------------------------------
__global__ void tag (int layer_nb_edges, int *layer_target, int *layer_tag, int next_layer_nb_edges, int *next_layer_source, int* next_layer_tag)
//-----------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= layer_nb_edges || j >= next_layer_nb_edges) return;

  if (layer_target[i] == next_layer_source[j] && next_layer_tag[j])
    layer_tag[i] = next_layer_tag [j];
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


//----------------------------------------------------------------------------------------------
template <class T>
__global__ void duplicate_vertices (int *vertex, T* weight, int *tag, T factor, int nb_vertices)
//----------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= nb_vertices || i == j) return;
  if (vertex[i] != vertex[j]) return;

  if (factor*weight[i] < weight[j]) tag[i] = 0;
}


//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void unset_multiple_sources (bool *duplicate_mask, int nb_target_vertices, int *SourceLayer_target_edges, int nb_source_vertices, int *TargetLayer_source_edges)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i >= nb_target_vertices || duplicate_mask[i]) return;

  int sum = 0;
  int target_vertex = SourceLayer_target_edges[i];
  for (int j=0; j<nb_source_vertices && sum < 2; j++) {
    sum += (target_vertex == TargetLayer_source_edges[j]);
  if (sum > 1) printf ("found multiple value for edge %d, %d \n", target_vertex, TargetLayer_source_edges[j]);
  }

  if (sum > 1) duplicate_mask[i] = 1;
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


//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void update_weigths (int nb_source_edges, int *SourceLayer_target_vertices, T* source_layer_weights, int nb_target_edges, int *TargetLayer_source_vertices, T *target_layer_weights, int *target_layer_tags)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= nb_source_edges || j >= nb_target_edges || !target_layer_tags[j]) return;
  if (SourceLayer_target_vertices[i] != TargetLayer_source_vertices[j]) return;

  source_layer_weights[i] *= target_layer_weights[j];
}


//---------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void connect_edges (T *mask, int nb_source_edges, int *SourceLayer_target_vertices, int nb_target_edges, int *TargetLayer_source_vertices)
//---------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= nb_source_edges || j >= nb_target_edges) return;

  if (SourceLayer_target_vertices[i] == TargetLayer_source_vertices[j])
    mask[i] = true;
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


//------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
// connect edges -> update tag and weight
template <class T>
__global__ void connect_edges (int layer_nb_edges, int *layer_target, T *layer_weight, int *layer_tag, int next_layer_nb_edges, int *next_layer_source, T *next_layer_weight, int* next_layer_tag)
//------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= layer_nb_edges || j >= next_layer_nb_edges) return;

  if (layer_target[i] == next_layer_source[j] && next_layer_tag[j]) {
    layer_tag[i] = next_layer_tag [j];
    layer_weight[i] *= next_layer_weight[j];
  }
}


//---------------------------------------------------------------------------------------------
template <class T>
__global__ void merge (T *vertex, T *next_layer_vertices, T *new_vertices, int n, int nb_edges)
//---------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i >= nb_edges) return;
  T *edge_set;
  int k = i;
  if (i < n) edge_set = next_layer_vertices;
  else {
    edge_set = new_vertices;
    k = i-n;
  }

  vertex[i] = edge_set[k];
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
  cudaMalloc (&_edge_tag, _nb_edges * sizeof(int));
  cudaMemset (_edge_tag, 0, _nb_edges * sizeof(int));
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
    cudaFree (_edge_tag);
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
  cudaMalloc (&_edge_tag, _nb_edges * sizeof(int));

  compact_stream<int><<<grid_dim,blocks>>> (_edge_source, (*edges)._edge_source, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_edge_target, (*edges)._edge_target, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<T><<<grid_dim,blocks>>> (_edge_weight, (*edges)._edge_weight, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
  compact_stream<int><<<grid_dim,blocks>>> (_edge_tag, (*edges)._edge_tag, mask.cuda_mask(), mask.cuda_mask_sum(), (*edges)._nb_edges);
}


//------------------------------------------------------
template <class T>
void CUDA_edges<T>::reduce (CUDA_mask& mask, int blocks)
//------------------------------------------------------
{
  if (!_nb_edges) return;

  CUDA_edges<T> new_edges (this, mask, blocks);
  cudaFree (_edge_tag);
  cudaFree (_edge_weight);
  cudaFree (_edge_target);
  cudaFree (_edge_source);
  _nb_edges = new_edges._nb_edges;
  _tag = 0;
  _edge_source = new_edges._edge_source;
  _edge_target = new_edges._edge_target;
  _edge_weight = new_edges._edge_weight;
  _edge_tag = new_edges._edge_tag;
  new_edges._nb_edges = 0; // to avoid memory deletion of temporary object (reallocated to current object)
}


//-------------------------------------------------------------
template <class T>
void CUDA_edges<T>::tag_edges (int blocks, int next_layer_tags)
//-------------------------------------------------------------
{
  _tag = next_layer_tags;

  dim3 grid_dim = (_nb_edges + blocks - 1) / blocks;
  tag<<<grid_dim,blocks>>> (_edge_tag, _tag, _nb_edges);
  _tag += _nb_edges;
}


//-------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::tag_edges (CUDA_edges<T>& next_layer, int blocks)
//-------------------------------------------------------------------
{
  _tag = next_layer._tag;

  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int layer_size = (_nb_edges + blocks_2D - 1) / blocks_2D;
  int next_layer_size = (next_layer._nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (layer_size, next_layer_size);

  tag<<<grid_dim_2D,block_dim_2D>>> (_nb_edges, _edge_target, _edge_tag, next_layer._nb_edges, next_layer._edge_source, next_layer._edge_tag);
}


//-----------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::connect_edges (CUDA_edges<T>& next_layer, int blocks)
//-----------------------------------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int size = (_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (size, size);

  dim3 grid_dim ((_nb_edges + blocks - 1) / blocks);
  CUDA_mask duplicate_edges (_nb_edges);
  init_vector<<<grid_dim,blocks>>> (duplicate_edges.cuda_mask(), true, _nb_edges);
  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (duplicate_edges.cuda_mask(), _edge_source, _edge_weight, _nb_edges);
  print<<<1,1>>> (duplicate_edges.cuda_mask(), _nb_edges);
  std::cout << reset;

  int next_layer_nb_edges = next_layer.size();
  //unset_multiple_sources<<<grid_dim,blocks>>> (duplicate_edges.cuda_mask(), _nb_edges, _edge_target, next_layer_nb_edges, next_layer.source());
  reduce (duplicate_edges, blocks);

  int next_layer_size = (next_layer_nb_edges + blocks_2D - 1) / blocks_2D;
  grid_dim_2D = (next_layer_size, size);
  update_weigths<<<grid_dim_2D,block_dim_2D>>> (_nb_edges, _edge_target, _edge_weight, next_layer_nb_edges, next_layer.source(), next_layer.weight());
}


//---------------------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::connect_edges (CUDA_edges<T>& next_layer, T factor, int blocks)
//---------------------------------------------------------------------------------
{
  _tag = next_layer._tag;

  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int layer_size = (_nb_edges + blocks_2D - 1) / blocks_2D;
  int next_layer_size = (next_layer._nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (layer_size, next_layer_size);

  ::connect_edges<<<grid_dim_2D,block_dim_2D>>> (_nb_edges, _edge_target, _edge_weight, _edge_tag, next_layer._nb_edges, next_layer._edge_source, next_layer._edge_weight, next_layer._edge_tag);


//  int blocks_2D = sqrt (2 * blocks);
//  dim3 block_dim_2D (blocks_2D, blocks_2D);

// to delete
//  dim3 grid_dim ((next_layer._nb_edges + blocks - 1) / blocks);
//  int size = (next_layer._nb_edges + blocks_2D - 1) / blocks_2D;
//  dim3 grid_dim_2D (size, size);
//  CUDA_mask next_layer_duplicate_edges (next_layer._nb_edges);
//  init_vector<<<grid_dim,blocks>>> (next_layer_duplicate_edges.cuda_mask(), true, next_layer._nb_edges);
//  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (next_layer_duplicate_edges.cuda_mask(), next_layer._edge_source, next_layer._edge_weight, next_layer._nb_edges);

//  grid_dim = ((_nb_edges + blocks - 1) / blocks);
//  size = (_nb_edges + blocks_2D - 1) / blocks_2D;
//  grid_dim_2D = (size, size);
//  CUDA_mask duplicate_edges (_nb_edges);
//  init_vector<<<grid_dim,blocks>>> (duplicate_edges.cuda_mask(), true, _nb_edges);
//  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (duplicate_edges.cuda_mask(), _edge_source, _edge_weight, _nb_edges);
//  print<<<1,1>>> (next_layer._edge_source, next_layer._nb_edges);
//  print<<<1,1>>> (_edge_target, _nb_edges);
//  print<<<1,1>>> (_edge_source, _nb_edges);
////  print<<<1,1>>> (next_layer_duplicate_edges.cuda_mask(), next_layer._nb_edges);
//  print<<<1,1>>> (duplicate_edges.cuda_mask(), _nb_edges);
//  std::cout << reset;
// end deletion

//  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (_edge_source, _edge_weight, _edge_tag, factor, _nb_edges);
//  std::cout << reset;
//  print<<<1,1>>> (_edge_weight, _nb_edges);
//  update_weigths<<<grid_dim_2D,block_dim_2D>>> (_nb_edges, _edge_target, _edge_weight, next_layer._nb_edges, next_layer.source(), next_layer._edge_weight, next_layer._edge_tag);
//  print<<<1,1>>> (_edge_weight, _nb_edges);
//  print<<<1,1>>> (_edge_tag, _nb_edges);
}


//-------------------------------------------
template <class T>
void CUDA_edges<T>::select_edges (int blocks)
//-------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int block_dim = (_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (block_dim, block_dim);
  dim3 grid_dim ((_nb_edges + blocks_2D - 1) / blocks_2D);

  CUDA_mask duplicate_edges (_nb_edges);
  init_vector<<<grid_dim,blocks>>> (duplicate_edges.cuda_mask(), true, _nb_edges);
  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (duplicate_edges.cuda_mask(), _edge_target, _edge_weight, _nb_edges);
  reduce (duplicate_edges, blocks);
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
  dim3 grid_dim_2D (size_source, size_target);

  CUDA_mask mask (_nb_edges);
  cudaMemset (mask.cuda_mask(), false, _nb_edges * sizeof (bool));
  ::connect_edges<<<grid_dim_2D,block_dim_2D>>> (mask.cuda_mask(), nb_source_edges, _edge_target, nb_target_edges, target_edges_layer.source());
  (*this).reduce (mask, blocks);
}


//-----------------------------------------------------------------------------------------------------
template <class T>
void CUDA_edges<T>::merge_edges (CUDA_edges<T>& next_layer_edges, CUDA_edges<T>& new_edges, int blocks)
//-----------------------------------------------------------------------------------------------------
{
  dim3 grid_dim ((_nb_edges + blocks - 1) / blocks);
  merge<<<grid_dim,blocks>>> (_edge_source, next_layer_edges._edge_source, new_edges._edge_source, next_layer_edges._nb_edges, _nb_edges);
  merge<<<grid_dim,blocks>>> (_edge_target, next_layer_edges._edge_target, new_edges._edge_target, next_layer_edges._nb_edges, _nb_edges);
  merge<<<grid_dim,blocks>>> (_edge_weight, next_layer_edges._edge_weight, new_edges._edge_weight, next_layer_edges._nb_edges, _nb_edges);
  merge<<<grid_dim,blocks>>> (_edge_tag, next_layer_edges._edge_tag, new_edges._edge_tag, next_layer_edges._nb_edges, _nb_edges);
  _tag = new_edges._tag;
}


//----------------------------------------------------------------
template <class T>
void CUDA_edges<T>::untag_duplicate_sources (T factor, int blocks)
//----------------------------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int block_dim = (_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (block_dim, block_dim);

  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (_edge_source, _edge_weight, _edge_tag, factor, _nb_edges);
}


//----------------------------------------------------------------
template <class T>
void CUDA_edges<T>::untag_duplicate_targets (T factor, int blocks)
//----------------------------------------------------------------
{
  int blocks_2D = sqrt (2 * blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int block_dim = (_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (block_dim, block_dim);

  duplicate_vertices<<<grid_dim_2D,block_dim_2D>>> (_edge_target, _edge_weight, _edge_tag, factor, _nb_edges);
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
