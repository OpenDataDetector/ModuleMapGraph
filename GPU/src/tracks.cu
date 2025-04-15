/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024,2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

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

__global__ void print_track_reconstruction (bool *match_reconstructed, bool *match_real,
                                            int *reconstructed_tracks, int *nb_reconstructed_tracks, int * real_tracks, int *nb_real_tracks,
                                            int max_hits, int min_hits_match, int max_tracks)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= max_tracks) return;

  printf ("\033[31mTRACK #%d RECONSTRUCTION \n", i);
  for (int k=nb_reconstructed_tracks[i]; k<nb_reconstructed_tracks[i+1]; k++) {
    if (match_reconstructed[i]) printf ("\033[0;32m%d ", reconstructed_tracks[k]);
    else printf ("\033[0;31m%d ", reconstructed_tracks[k]);
    }
}

//-------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void add_hits (int *nb_hits, int *hits, int layer_size, int *source_vertex, int *target_vertex, int *tags, int max_tracks, int max_hits)
//-------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= layer_size) return;

  int tag = tags[i];
  if (!tag) return;

  tag--; // tag = 0 <-> deleted edge // tag = 1... tag value => stored data at tag-1
  int n = nb_hits[tag];
  int pos = tag * max_hits;
  if (!n) {
    hits[pos] = source_vertex[i];
    n++;
  }

  hits[pos+n] = target_vertex[i];
  nb_hits[tag] = n+1;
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

//------------------------------------------------------------------------------------------------------------------------------
__global__ void compare_tracks (bool *match_reconstructed, bool *match_real,
                                int *reconstructed_tracks, int *nb_reconstructed_tracks, int * real_tracks, int *nb_real_tracks,
                                int max_hits, int min_hits_match, int max_tracks)
//------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= max_tracks) return;

  int start = i * max_hits;
  for (int k=start; k<start+nb_reconstructed_tracks[i]-1; k++)
    for (int l=nb_real_tracks[i]; l<nb_real_tracks[i+1]-1; l++)
      if (reconstructed_tracks[k] == real_tracks[l]  &&  reconstructed_tracks[k+1] == real_tracks[l+1])
        match_reconstructed[k] = match_real[l] = true;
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

//-------------------------------------------
CUDA_tracks::CUDA_tracks (tracks& cpu_tracks)
//-------------------------------------------
{
  _max_tracks = cpu_tracks.nb_tracks();

  // cp nb hits by track to gpu
  cudaMalloc (&_nb_hits, (_max_tracks+1) * sizeof(int));
  cudaMemcpy (_nb_hits, cpu_tracks.hits_by_track_sum().data(), (_max_tracks+1)*sizeof(int), cudaMemcpyHostToDevice);

  // cp hits to GPU
  cudaMalloc (&_hits, _max_tracks * _max_hits_per_track * sizeof(int));
  cudaMemset (_hits, 0, _max_tracks * _max_hits_per_track * sizeof(int));

  int sum = 0;
  for (int i=0; i<_max_tracks; i++) {
    cudaMemcpy (_hits+sum, cpu_tracks[i].data(), cpu_tracks[i].size() * sizeof(int), cudaMemcpyHostToDevice);
    sum += cpu_tracks[i].size();
  }

  for (int i=0; i<3; i++)
    for (int j=0; j<cpu_tracks[i].size(); j++)
      std::cout << green << cpu_tracks[i][j] << " ";
  std::cout << reset;
  print_vector<<<1,1>>> (_hits, cpu_tracks.hits_by_track_sum()[1]);
  print_vector<<<1,1>>> (_hits, cpu_tracks.hits_by_track_sum()[1], cpu_tracks.hits_by_track_sum()[2]);
  print_vector<<<1,1>>> (_hits, cpu_tracks.hits_by_track_sum()[2], cpu_tracks.hits_by_track_sum()[3]);
  print_vector<<<1,1>>> (_nb_hits, 4);
  cudaDeviceSynchronize();
}

//--------------------------
CUDA_tracks::~CUDA_tracks ()
//--------------------------
{
  cudaFree (_hits);
  cudaFree (_nb_hits);
}

//------------------------------------------------------
template <class T>
void CUDA_tracks::add (CUDA_edges<T>& layer, int blocks)
//------------------------------------------------------
{
  dim3 grid_dim ((layer.nb_edges() + blocks - 1) / blocks);
  add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, layer.nb_edges(), layer.source(), layer.target(), layer.tags(), _max_tracks, _max_hits_per_track);
}


//--------------------------------------------------------------
template <class T>
void CUDA_tracks::reverse_add (CUDA_edges<T>& layer, int blocks)
//--------------------------------------------------------------
{
  dim3 grid_dim ((layer.nb_edges() + blocks - 1) / blocks);
  reverse_add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, layer.nb_edges(), layer.source(), layer.target(), layer.tags(), _max_tracks, _max_hits_per_track);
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
      }
      outfile << std::endl;
    }
  outfile.close();

  std::cout << "max tracks = " << _max_tracks << std::endl;
}
