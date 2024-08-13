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
  printf ("\033[31mTRACKS %d \n", max_tracks);
  for (int i=0; i<max_tracks; i++)
    if (nb_hits[i]) {
      printf ("track # %d: nb hits: %d ", i, nb_hits[i]);
      for (int j=0; j<nb_hits[i]; j++)
        printf (" %d,", hits[i * max_hits + j]);
      printf ("\n");
    }
}

//-------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void add_hits (int *nb_hits, int *hits, int layer_size, int *source_vertex, int *target_vertex, int *tags, int max_tracks, int max_hits)
//-------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int tag = tags[i];
  if (i >= layer_size || !tag) return;

  tag--; // tag = 0 <-> deleted edge // tag = 1... tag value => stored data at tag-1
  int n = nb_hits[tag];
  if (!n) {
    hits[tag*max_hits] = source_vertex[i];
    if (tag == 42) printf ("tag = %d, source vertex %d, target vertex %d \n", tag, source_vertex[i], target_vertex[i]);
    nb_hits[tag]++;
  }
  hits[tag*max_hits+nb_hits[tag]] = target_vertex[i];
  if (tag == 42) printf ("tag = %d, nb_hits = %d, hit %d, hit %d\n", tag, nb_hits[tag], hits[tag*max_hits+nb_hits[tag]-1], hits[tag*max_hits+nb_hits[tag]]);
  nb_hits[tag]++;
}

//---------------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void reverse_add_hits (int *nb_hits, int *hits, int layer_size, int *source_vertex, int *target_vertex, int *tags, int max_tracks, int max_hits)
//---------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int tag = tags[i];
  if (i >= layer_size || !tag) return;

  int n = nb_hits[tag-1];
  if (!n) {
    hits[tag*max_hits-1] = target_vertex[i];
    nb_hits[tag-1]++;
  }
  hits[tag*max_hits-nb_hits[tag-1]-1] = source_vertex[i];
  nb_hits[tag-1]++;
}

//=====CPU functions for tracks==============================================

//-------------------------------------------------------
CUDA_tracks::CUDA_tracks (int max_tracks, int max_layers)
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
  std::cout << red << "CALL TRACKS DESTRUCTOR" << reset;
  cudaFree (_hits);
  cudaFree (_nb_hits);
}

//------------------------------------------------------
template <class T>
void CUDA_tracks::add (CUDA_edges<T>& layer, int blocks)
//------------------------------------------------------
{
  dim3 grid_dim ((layer.size() + blocks - 1) / blocks);
  add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, layer.size(), layer.source(), layer.target(), layer.tags(), _max_tracks, _max_hits_per_track);
}


//--------------------------------------------------------------
template <class T>
void CUDA_tracks::reverse_add (CUDA_edges<T>& layer, int blocks)
//--------------------------------------------------------------
{
  dim3 grid_dim ((layer.size() + blocks - 1) / blocks);
  reverse_add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, layer.size(), layer.source(), layer.target(), layer.tags(), _max_tracks, _max_hits_per_track);
}


//----------------------------------------------------------
void CUDA_tracks::save (int min_hits, std::string& filename)
//----------------------------------------------------------
{
  std::cout << "copy data GPU -> CPU" << std::endl;
  std::vector<int> nb_hits(_max_tracks), hits(_max_tracks * _max_hits_per_track);
  cudaMemcpy (nb_hits.data(), _nb_hits, _max_tracks * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (hits.data(), _hits, _max_tracks * _max_hits_per_track * sizeof(int), cudaMemcpyDeviceToHost);

  std::cout << "saving data ...." << reset;
  std::ofstream outfile;
  outfile.open(filename.c_str(), std::ios_base::app);
  for (int i=0; i<_max_tracks; i++)
    if (nb_hits[i] > min_hits) {
      for (int j=0; j<nb_hits[i]; j++) {
        outfile << hits[i*_max_hits_per_track+j] << " ";
        if (hits[i*_max_hits_per_track+j]==84328) std::cout << "hitID = " << i << std::endl;
      }
      outfile << std::endl;
    }
  outfile.close();

  std::cout << "max tracks = " << _max_tracks << std::endl;
}
