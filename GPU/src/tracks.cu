/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "tracks.cuh"

//=====GPU functions for tracks==============================================

__global__ void print_tracks (int *nb_hits, int *hits, int max_tracks, int max_hits)
{
  for (int i=0; i<max_tracks; i++)
    if (nb_hits[i]) {
      printf ("track # %d:", i);
      for (int j=0; j<=nb_hits[i]; j++)
        printf (" %d,", hits[(i+1)*max_hits - nb_hits[i] - 1 + j]);
      printf ("\n");
    }
}

//----------------------------------------------------------------------------------------------------------------------
__global__ void add_hits (int *nb_hits, int *hits, int layer_size, int *source_vertex, int *target_vertex, int *tags, int max_tracks, int max_hits)
//----------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= layer_size) return;

  int tag = tags[i];
  if (tag) {
    int n = nb_hits[tag-1];
    if (!n) {
      hits[tag*max_hits-n] = source_vertex[i];
      nb_hits[tag-1]++;
    }
    hits[tag*max_hits-nb_hits[tag-1]] = target_vertex[i];
    nb_hits[tag-1]++;
  }
}

//=====CPU functions for tracks==============================================

//-------------------------------------------------------
CUDA_tracks::CUDA_tracks (int max_layers, int max_tracks)
//-------------------------------------------------------
{
  _max_hits_per_track = max_layers;
  _max_tracks = max_tracks;
  cudaMalloc (&_hits, _max_tracks * _max_hits_per_track * sizeof(int));
  cudaMemset (_hits, 0, _max_tracks * _max_hits_per_track * sizeof(int));
  cudaMalloc (&_nb_hits, _max_tracks * sizeof(int));
  cudaMemset (_nb_hits, 0, _max_tracks * sizeof(int));
}


//--------------------------
CUDA_tracks::~CUDA_tracks ()
//--------------------------
{
  cudaFree (_hits);
}

//------------------------------------------------------
template <class T>
void CUDA_tracks::add (CUDA_edges<T>& layer, int blocks)
//------------------------------------------------------
{
  dim3 grid_dim ((layer.size() + blocks - 1) / blocks);
  add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, layer.size(), layer.source(), layer.target(), layer.tags(), _max_tracks, _max_hits_per_track);
}


//------------------------------------------
void CUDA_tracks::save (int blocks)
//------------------------------------------
{
  print_tracks<<<1,1>>> (_nb_hits, _hits, _max_tracks, _max_hits_per_track);
}
