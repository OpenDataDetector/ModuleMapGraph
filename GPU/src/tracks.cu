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

__global__ void print_track (int *nb_hits, int *hits, int track_nb, int max_hits)
{
  printf ("\033[31mTRACKS # %d, nb hits = %d \n", track_nb, nb_hits[track_nb]);
  if (nb_hits[track_nb]) {
    for (int j=0; j<nb_hits[track_nb]; j++)
      printf ("%d ", hits[track_nb * max_hits + j]);
    printf ("\n");
  }
}

__global__ void print_track_reconstruction (int i, bool *match_reconstructed, bool *match_real, int *positions, bool *perfect,
                                            int *reconstructed_tracks, int *nb_reconstructed_tracks, int *real_tracks, int *nb_real_tracks,
                                            int max_hits_per_track, int min_hits_match, int max_tracks)
{
//  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= max_tracks) return;
  if (perfect[i]) return; // filter on perfect tracks

  if (!i) {
    printf ("track 0 \n");
    for (int k=0; k<nb_reconstructed_tracks[0]; k++)
      printf ("%d ", reconstructed_tracks[k]);
    printf ("\n");
  }
  if (!i) printf ("associated particle position = %d \n", positions[i]);

  if (positions[i] == -1) {
//    printf ("\033[0;35mNO MATCH \033[30m \n");
    return; // no match
  }

  int p = positions[i];
  int start = i * max_hits_per_track;
  if (real_tracks[nb_real_tracks[p]] != 112463 && reconstructed_tracks[start] != 112463) return; // print track segments for 

  for (int k=start; k<start+nb_reconstructed_tracks[i]; k++) {
    if (match_reconstructed[k]) printf ("\033[0;32m%d ", reconstructed_tracks[k]);
    else printf ("\033[0;31m%d ", reconstructed_tracks[k]);
  }
  printf ("\033[30m \n");

  for (int k=nb_real_tracks[p]; k<nb_real_tracks[p+1]; k++) {
    if (match_real[k]) printf ("\033[0;36m%d ", real_tracks[k]);
    else printf ("\033[0;35m%d ", real_tracks[k]);
  }
  printf ("\033[30m \n");
}

__global__ void print_statistics (int i, int *true_positive, int *false_positive, int *missed, int *positions, int *nb_reconstructed_tracks, int *nb_real_tracks, int max_tracks)
{
  if (i >= max_tracks) return;
  if (positions[i] == -1) return; // filter for tracks who are not matching at least n hits (walkthrough-min-hits) of a real track

  int p = positions[i];
  float TP = (float) true_positive[i] / (float) (nb_real_tracks[p+1] - nb_real_tracks[p]) * 100;
  printf ("True Positive = %.2f%%\n", TP);
  float FP = (float) false_positive[i] / (float) (nb_real_tracks[p+1] - nb_real_tracks[p]) * 100;
  printf ("False Positive = %.2f%%\n", FP);
  float FN = (float) missed[i] / (float) (nb_real_tracks[p+1] - nb_real_tracks[p]) * 100;
  printf ("False Positive = %.2f%%\n", FN);
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void add_hits (int *nb_hits, int *hits, T *weights,
                          int *last_vertex, int layer_size,
                          int *source_vertex, int *target_vertex, T *layer_weights, int *tags,
                          int max_tracks, int max_hits)
//---------------------------------------------------------------------------------------------------------------------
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
    weights[tag] = layer_weights[i];
    n++;
  }

  hits[pos+n] = last_vertex[tag] = target_vertex[i];
  nb_hits[tag] = n+1;
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void add_hits (int *nb_hits, int *hits, T *weights,
                          int *last_vertex, int layer_size,
                          int *source_vertex, int *target_vertex, T *layer_weights, int *tags,
                          const bool* mask, int max_tracks, int max_hits)
//---------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= layer_size) return;

  int tag = tags[i];
  if (!tag) return;
  if (!mask[tag]) return;

  tag--; // tag = 0 <-> deleted edge // tag = 1... tag value => stored data at tag-1
  int n = nb_hits[tag];
  int pos = tag * max_hits;
  if (!n) {
    hits[pos] = source_vertex[i];
    weights[tag] = layer_weights[i];
    n++;
  }

  hits[pos+n] = last_vertex[tag] = target_vertex[i];
  nb_hits[tag] = n+1;
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void reverse_add_hits (int *nb_hits, int *hits,
                                  int layer_size, int *source_vertex, int *target_vertex, int *tags,
                                  int max_tracks, int max_hits)
//---------------------------------------------------------------------------------------------------------------------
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

//------------------------------------------------------------------------------------------------
__global__ void filter_tracks (bool *mask, int *nb_hits_per_track, int nb_min_hits, int nb_tracks)
//------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_tracks) return;

  mask[i] = (nb_hits_per_track[i] >= nb_min_hits);
}

//--------------------------------------------------------------------------------------------
template <class T>
__global__ void filter_tracks (bool *mask, int *last_vertex, int *nb_hits_per_track, T *weights, int nb_tracks)
//--------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= nb_tracks || j >= nb_tracks || j<=i) return;
  if (!mask[i] || !mask[j]) return;
  if (last_vertex[i] != last_vertex[j]) return;

  int D_nb_hits = nb_hits_per_track[i] - nb_hits_per_track[j];
  T D_weight = pow (0.5, D_nb_hits);

  int k = nb_hits_per_track[i] * weights[i] < nb_hits_per_track[j] * weights[j] * D_weight ? i : j;
//  mask[k] = 0;
}

//---------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void associate_reconstructed_real_tracks (int *positions,
                                                     int *reconstructed_tracks, int *nb_reconstructed_tracks, int * real_tracks, int *nb_real_tracks,
                                                     int max_hits_per_track, int min_hits_match, int max_tracks, int max_real_tracks)
//---------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= max_tracks) return;
  if (j >= max_real_tracks) return;

  int start = i * max_hits_per_track;
  int match = 0;
  if (i<3 && !j) printf ("max tracks = %d max real tracks = %d max hits per track = %d start = %d \n", max_tracks, max_real_tracks, max_hits_per_track, start);

  for (int k=start; k<start+nb_reconstructed_tracks[i]-1; k++)
    for (int l=nb_real_tracks[j]; l<nb_real_tracks[j+1]-1; l++)
      if (reconstructed_tracks[k] == real_tracks[l]  &&  reconstructed_tracks[k+1] == real_tracks[l+1])
        match++;


//  if (positions[i]) printf ("track already exists !!!!!!! \n");
  if (match >= min_hits_match) positions[i] = j;

/*
  if (match >= min_hits_match)
    if (i==2 || i==7) {
      printf ("i = %d, j = %d, positions[i] = %d \n", i, j, positions[i]);
      printf ("match for i = %d j = %d, start = %d, reconstructed_track = %d \n", i, j, start, reconstructed_tracks[start]);
      for (int k=start; k<start+nb_reconstructed_tracks[i]-1; k++)
        for (int l=nb_real_tracks[j]; l<nb_real_tracks[j+1]-1; l++)
          if (reconstructed_tracks[k] == real_tracks[l]  &&  reconstructed_tracks[k+1] == real_tracks[l+1])
            printf ("i = %d, j = %d, nb_real_tracks[j] = %d, l = %d, reconstructed = %d vs real = %d \n", i, j, nb_real_tracks[j], l, reconstructed_tracks[k], real_tracks[l]);
    }
*/
}

//------------------------------------------------------------------------------------------------------------------------------
__global__ void compare_tracks (bool *match_reconstructed, bool *match_real, int *positions,
                                int *reconstructed_tracks, int *nb_reconstructed_tracks, int * real_tracks, int *nb_real_tracks,
                                int max_hits_per_track, int min_hits_match, int max_tracks, int max_real_tracks)
//------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= max_tracks) return;

  int start = i * max_hits_per_track;
  int p = positions[i];
  if (p == -1) return; // no correlation between real and reconstructed tracks

  for (int k=start; k<start+nb_reconstructed_tracks[i]-1; k++)
    for (int l=nb_real_tracks[p]; l<nb_real_tracks[p+1]-1; l++)
      if (reconstructed_tracks[k] == real_tracks[l]  &&  reconstructed_tracks[k+1] == real_tracks[l+1]) {
        match_reconstructed[k] = match_real[l] = true;
        match_reconstructed[k+1] = match_real[l+1] = true;
      }

/*
  if (real_tracks[nb_real_tracks[p]] == 112463) {
    printf ("i = %d, p = %d, nb_real_tracks = %d, real_tracks = %d\n", i, p, nb_real_tracks[p], real_tracks[nb_real_tracks[p]]);
    printf ("start = %d, positions = %d \n", start, positions[i]);
    printf ("\033[0;31mreconstructed vs real track \033[0;30m for track ID = %d \n", i+1);
    for (int k=start; k<start+nb_reconstructed_tracks[i]; k++)
      printf ("\033[0;30m%d \033[0;33m%d \033[0;32m%d ", i+1, k-start, reconstructed_tracks[k]);
    printf ("\n");
//    for (int k=start; k<start+nb_reconstructed_tracks[i]; k++)
//      printf ("\033[0;32m%d ", match_reconstructed[k]);
//    printf ("\n");
//    printf ("nb elements = %d \n", nb_real_tracks[p+1] - nb_real_tracks[p]);
    for (int l=nb_real_tracks[p]; l<nb_real_tracks[p+1]; l++)
      printf ("\033[0;30m%d \033[0;33m%d \033[0;34m%d ", i+1, l-nb_real_tracks[p], real_tracks[l]);
    printf ("\n");
  }
*/
}

//----------------------------------------------------------------------------------------------------------------------------------------------
__global__ void evaluate_track_reconstruction (int *true_positive, int *false_positive, int *missed, bool *perfect, bool *partial,
                                               bool *match_reconstructed, bool *match_real, int *positions,
                                               int *reconstructed_tracks, int *nb_reconstructed_tracks, int *real_tracks, int *nb_real_tracks,
                                               int max_hits_per_track, int max_tracks)
//----------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= max_tracks) return;

  // no match
  if (positions[i] == -1) {
    true_positive[i] = 0;
    false_positive[i] = nb_reconstructed_tracks[i];
    missed[i] = 0;
    return;
  }

  int p = positions[i];
  int start = i * max_hits_per_track;
  int TP = 0;
  int TN = nb_real_tracks[p+1] - nb_real_tracks[p];

  for (int k=start; k<start+nb_reconstructed_tracks[i]; k++)
    TP += match_reconstructed[k];

  for (int k=nb_real_tracks[p]; k<nb_real_tracks[p+1]; k++)
    TN -= match_real[k];

  true_positive[i] = TP;
  false_positive[i] = nb_reconstructed_tracks[i] - TP;
  missed[i] = TN;

  perfect[i] = (nb_reconstructed_tracks[i] == nb_real_tracks[p+1] - nb_real_tracks[p]);
  partial[i] = !perfect[i] && (nb_reconstructed_tracks[i] >= 0.5 * (nb_real_tracks[p+1] - nb_real_tracks[p]));
  if (real_tracks[nb_real_tracks[p+1]-1] == 290060) {
    printf ("i = %d, nb reals tracks = %d \n", i, nb_real_tracks[p+1] - nb_real_tracks[p]);
    printf ("i = %d, nb reconstructed = %d \n", i, nb_reconstructed_tracks[i]);
    printf ("i = %d, TP = %d, TN = %d \n", i, TP, TN);
  }
}

/*
//------------------------------------------------------------------------------------------------------------------------------
__global__ void compare_tracks (bool *match_reconstructed, bool *match_real, int *positions,
                                int *reconstructed_tracks, int *nb_reconstructed_tracks, int * real_tracks, int *nb_real_tracks,
                                int max_hits_per_track, int min_hits_match, int max_tracks, int max_real_tracks)
//------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (!i && !j) printf ("max tracks = %d / max_real_tracks = %d \n", max_tracks, max_real_tracks);
  if (!i && j==12221) printf ("compare edges\n");
  if (i >= max_tracks) return;
  if (j >= max_real_tracks) return;

  int start = i * max_hits_per_track;
  int match = 0;

  for (int k=start; k<start+nb_reconstructed_tracks[i]-1; k++)
    for (int l=nb_real_tracks[j]; l<nb_real_tracks[j+1]-1; l++)
      if (reconstructed_tracks[k] == real_tracks[l]  &&  reconstructed_tracks[k+1] == real_tracks[l+1]) {
        match_reconstructed[k] = match_real[l] = true;
        match_reconstructed[k+1] = match_real[l+1] = true;
        match++;
      }
  if (!i && j==12221) {
    printf ("track 0 & 12222 FOUND \n");
    for (int k=0; k<nb_reconstructed_tracks[0]; k++)
      printf ("%d ", reconstructed_tracks[k]);
    printf ("\n");
  }
  if (!i && j==12221) printf ("edges matched = %d \n", match);
  if (match >= min_hits_match) positions[i] = j;
}
*/


//=====CPU functions for tracks==============================================

//----------------------------------------------------------
template <class T>
CUDA_tracks<T>::CUDA_tracks (int max_tracks, int max_layers)
//----------------------------------------------------------
{
  _max_hits_per_track = max_layers+1; // nb hits = nb layers (source -> target) + 1
  _max_tracks = max_tracks;
  _size = _max_tracks * _max_hits_per_track;
  cudaMalloc (&_hits,  _size * sizeof(int));
  cudaMemset (_hits, 0, _size * sizeof(int));
  cudaMalloc (&_nb_hits, _max_tracks * sizeof(int));
  cudaMemset (_nb_hits, 0, _max_tracks * sizeof(int));
  cudaMalloc (&_weights, _max_tracks * sizeof (T));
  cudaMemset (_weights, 0, _max_tracks * sizeof(T));
  cudaMalloc (&_last_vertex, _max_tracks * sizeof(int));
}

//----------------------------------------------
template <class T>
CUDA_tracks<T>::CUDA_tracks (tracks& cpu_tracks)
//----------------------------------------------
{
  _max_tracks = cpu_tracks.nb_tracks();
  _size = cpu_tracks.hits_by_track_sum()[_max_tracks];
  cudaMalloc (&_weights, _max_tracks * sizeof (T));
  cudaMalloc (&_last_vertex, _max_tracks * sizeof(int));

  // cp nb hits by track to gpu
  cudaMalloc (&_nb_hits, _max_tracks * sizeof(int));
  cudaMemcpy (_nb_hits, cpu_tracks.nb_hits_by_track().data(), _max_tracks*sizeof(int), cudaMemcpyHostToDevice);

  // cp hits to GPU
  cudaMalloc (&_hits, _size * sizeof(int));
  cudaMemset (_hits, 0, _size * sizeof(int));

  for (int i=0; i<_max_tracks; i++)
    cudaMemcpy (_hits+cpu_tracks.hits_by_track_sum()[i], cpu_tracks[i].data(), cpu_tracks[i].size() * sizeof(int), cudaMemcpyHostToDevice);

  for (int i=0; i<3; i++)
    for (int j=0; j<cpu_tracks[i].size(); j++)
      std::cout << green << cpu_tracks[i][j] << " ";
  std::cout << reset;
  print_vector<<<1,1>>> (_hits, cpu_tracks.hits_by_track_sum()[1]);
  print_vector<<<1,1>>> (_hits, cpu_tracks.hits_by_track_sum()[1], cpu_tracks.hits_by_track_sum()[2]);
  print_vector<<<1,1>>> (_hits, cpu_tracks.hits_by_track_sum()[2], cpu_tracks.hits_by_track_sum()[3]);
  print_vector<<<1,1>>> (_nb_hits, 4);
}

//-----------------------------
template <class T>
CUDA_tracks<T>::~CUDA_tracks ()
//-----------------------------
{
  cudaFree (_last_vertex);
  cudaFree (_weights);
  cudaFree (_hits);
  cudaFree (_nb_hits);
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_tracks<T>::add (CUDA_edges<T>& layer, int blocks){
//---------------------------------------------------------------------------------------------------------------------
  dim3 grid_dim ((layer.nb_edges() + blocks - 1) / blocks);
  add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, _weights, _last_vertex,
                                layer.nb_edges(), layer.source(), layer.target(), layer.weight(), layer.tags(),
                                _max_tracks, _max_hits_per_track);
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_tracks<T>::add (CUDA_edges<T>& layer, CUDA_mask& mask, int blocks){
//---------------------------------------------------------------------------------------------------------------------
  dim3 grid_dim ((layer.nb_edges() + blocks - 1) / blocks);
  add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits, _weights, _last_vertex,
                                layer.nb_edges(), layer.source(), layer.target(), layer.weight(), layer.tags(),
                                mask.cuda_mask(), _max_tracks, _max_hits_per_track);
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_tracks<T>::reverse_add (CUDA_edges<T>& layer, int blocks){
//---------------------------------------------------------------------------------------------------------------------
  dim3 grid_dim ((layer.nb_edges() + blocks - 1) / blocks);
  reverse_add_hits<<<grid_dim,blocks>>> (_nb_hits, _hits,
                                         layer.nb_edges(), layer.source(), layer.target(), layer.tags(),
                                         _max_tracks, _max_hits_per_track);
}

//----------------------------------------------------
template <class T>
void CUDA_tracks<T>::filter (int min_hits, int blocks)
//----------------------------------------------------
{
  dim3 grid_dim ((_max_tracks + blocks - 1) / blocks);
  CUDA_mask tracks_filter (_max_tracks);
  filter_tracks<<<grid_dim,blocks>>> (tracks_filter.cuda_mask(), _nb_hits, min_hits, _max_tracks);

//  int blocks_2D = sqrt (2 * blocks);
//  dim3 block_dim_2D (blocks_2D, blocks_2D);
//  int track_size = (_max_tracks + blocks_2D - 1) / blocks_2D;
//  dim3 grid_dim_2D (track_size, track_size);
//  filter_tracks<<<grid_dim_2D,block_dim_2D>>> (tracks_filter.cuda_mask(), _last_vertex, _nb_hits, _weights, _max_tracks);

  int *initial_positions;
  cudaMalloc (&initial_positions, _max_tracks * sizeof(int));
  init_vector<<<grid_dim,blocks>>> (initial_positions, _max_tracks);

  int full_max_tracks = _max_tracks;
  _max_tracks = tracks_filter.scan (blocks);
  _size = _max_tracks * _max_hits_per_track;

  int *reduced_nb_hits;
  int *reduced_hits;
  int *reduced_initial_positions;
  int *reduced_last_vertex; // delete after debug
  T *reduced_weights; // delete after debug
  cudaMalloc (&reduced_initial_positions, _max_tracks * sizeof(int));
  cudaMalloc (&reduced_nb_hits, _max_tracks * sizeof(int));
  cudaMalloc (&reduced_hits, _size * sizeof(int));
  cudaMalloc (&reduced_last_vertex, _max_tracks * sizeof(int)); // delete after debug
  cudaMalloc (&reduced_weights, _max_tracks * sizeof(T)); // delete after debug

  grid_dim = ((full_max_tracks + blocks - 1) / blocks);
  compact_stream<<<grid_dim,blocks>>> (reduced_initial_positions, initial_positions, tracks_filter.cuda_mask(), tracks_filter.cuda_mask_sum(), full_max_tracks);
  compact_stream<<<grid_dim,blocks>>> (reduced_nb_hits, _nb_hits, tracks_filter.cuda_mask(), tracks_filter.cuda_mask_sum(), full_max_tracks);
  compact_stream<<<grid_dim,blocks>>> (reduced_last_vertex, _last_vertex, tracks_filter.cuda_mask(), tracks_filter.cuda_mask_sum(), full_max_tracks); // delete after debug
  compact_stream<<<grid_dim,blocks>>> (reduced_weights, _weights, tracks_filter.cuda_mask(), tracks_filter.cuda_mask_sum(), full_max_tracks); // delete after debug

  grid_dim = ((_max_tracks + blocks - 1) / blocks);
  compact_stream<<<grid_dim,blocks>>> (reduced_hits, _hits, _max_hits_per_track, reduced_initial_positions, _max_tracks);

  cudaFree (reduced_initial_positions);
  cudaFree (_nb_hits);
  cudaFree (_hits);
  cudaFree (_last_vertex); // delete after debug
  cudaFree (_weights); // delete after debug
//  cudaDeviceSynchronize();
  _nb_hits = reduced_nb_hits;
  _hits = reduced_hits;
  _last_vertex = reduced_last_vertex; // delete after debug
  _weights = reduced_weights; // delete after debug

  reduced_nb_hits=nullptr;
  reduced_hits=nullptr;
  reduced_last_vertex=nullptr;
  reduced_weights=nullptr;

  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_tracks<T>::save (int min_hits, const std::string& filename)
//---------------------------------------------------------------------------------------------------------------------
{
  std::cout << "copy data GPU -> CPU" << std::endl;
  std::vector<int> nb_hits(_max_tracks), hits(_size);
  std::vector<T> weights (_max_tracks); // delete after debug
  std::vector<int> last_vertex (_max_tracks); // delete after debug

  cudaMemcpy (nb_hits.data(), _nb_hits, _max_tracks * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (hits.data(), _hits, _size * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (weights.data(), _weights, _max_tracks * sizeof(T), cudaMemcpyDeviceToHost); // delete after debug
  cudaMemcpy (last_vertex.data(), _last_vertex, _max_tracks * sizeof(int), cudaMemcpyDeviceToHost); // delete after debug

  std::cout << "removing file " << filename << std::endl;
  std::string cmd = "rm " + filename;
  std::cout << "cmd = " << cmd;
  system (cmd.c_str());

  std::cout << "saving data ...." << reset;
  std::ofstream outfile;
  outfile.open(filename.c_str(), std::ios_base::app);
  for (int i=0; i<_max_tracks; i++)
    if (nb_hits[i] >= min_hits) {
      for (int j=0; j<nb_hits[i]; j++) {
        int hitID = hits[i*_max_hits_per_track+j];
        outfile << hitID << " ";
      }
//      outfile << " | " << nb_hits[i]*weights[i] << " | " << last_vertex[i]; // delete after debug
      outfile << std::endl;
    }
  outfile.close();

  std::cout << "max tracks = " << _max_tracks << std::endl;
}

//----------------------------------------------------------------------------------------------
template <class T>
void CUDA_tracks<T>::save (int min_hits, const std::vector<int>& hitsID,  std::string& filename)
//----------------------------------------------------------------------------------------------
{
  std::cout << "copy data GPU -> CPU" << std::endl;
  std::vector<int> nb_hits(_max_tracks), hits(_size);
  std::vector<T> weights (_max_tracks); // delete after debug
  std::vector<int> last_vertex (_max_tracks); // delete after debug
  cudaMemcpy (nb_hits.data(), _nb_hits, _max_tracks * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (hits.data(), _hits, _size * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (weights.data(), _weights, _max_tracks * sizeof(T), cudaMemcpyDeviceToHost); // delete after debug
  cudaMemcpy (last_vertex.data(), _last_vertex, _max_tracks * sizeof(int), cudaMemcpyDeviceToHost); // delete after debug

  std::cout << "removing file " << filename << std::endl;
  std::string cmd = "rm " + filename;
  system (cmd.c_str());

  std::cout << "saving data ...." << reset;
  int maxID = hitsID.size();
  std::ofstream outfile;
  outfile.open(filename.c_str(), std::ios_base::app);
  for (int i=0; i<_max_tracks; i++)
    if (nb_hits[i] >= min_hits) {
      for (int j=0; j<nb_hits[i]; j++) {
        int indice = hits[i*_max_hits_per_track+j];
        assert (indice < maxID);
        outfile << hitsID[indice] << " ";
      }
      outfile << " | " << nb_hits[i]*weights[i] << " | " << last_vertex[i]; // delete after debug
      outfile << std::endl;
    }
  outfile.close();

  std::cout << "max tracks = " << _max_tracks << std::endl;
}

//--------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_tracks<T>::save (int min_hits, CUDA_mask& mask, std::string& filename)
//--------------------------------------------------------------------------------------------------------------
{
  std::cout << "copy data GPU -> CPU" << std::endl;
  std::vector<int> nb_hits(_max_tracks), hits(_size);
  bool *track_mask;
  assert (mask.size());
  track_mask = new bool [mask.size()];
  cudaMemcpy (nb_hits.data(), _nb_hits, _max_tracks * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (hits.data(), _hits, _size * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (track_mask, mask.cuda_mask(), _max_tracks * sizeof(bool), cudaMemcpyDeviceToHost);

  std::cout << "removing file " << filename << std::endl;
  std::string cmd = "rm " + filename;
  system (cmd.c_str());

  std::cout << "saving data ...." << reset;
  std::ofstream outfile;
  outfile.open(filename.c_str(), std::ios_base::app);
  for (int i=0; i<_max_tracks; i++)
    if (nb_hits[i] >= min_hits && track_mask[i]) {
      for (int j=0; j<nb_hits[i]; j++) {
        int hitID = hits[i*_max_hits_per_track+j];
        outfile << hitID << " ";
      }
      outfile << std::endl;
    }
  outfile.close();
  delete [] track_mask;

  std::cout << "max tracks = " << _max_tracks << std::endl;
}
