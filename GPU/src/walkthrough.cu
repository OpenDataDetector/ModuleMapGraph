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

#include "walkthrough.cuh"


template <class T>
__global__ void print (T* vector, int* mask, int size)
{
  for (int i=0; i<size; i++)
    printf ("%d ", vector[mask[i]]);
    printf ("\n");
}

template <class T>
__global__ void print (int *v1, int *v2, T *v3, int *pos, bool *mask, int size)
{
  for (int i=0; i<size; i++)
    if (mask[i])
      printf ("i = %d / source = %d target = %d weight = %f \n", i, v1[pos[i]], v2[pos[i]], v3[pos[i]]);
}

template <class T>
__global__ void print (T* vector, int size, char* txt="")
{
  printf ("print vector from walkthrough.cu \n");
  for (int i=0; i<size; i++)
    printf ("\033[31m%d ", vector[i]);
    printf ("\n");
}

__global__ void print_layer (int *connected_edges, int size_ce, int *new_edges, int size_ne)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;

  for (int i=0; i<size_ce; i++)
    printf ("\033[32m%d ", connected_edges[i]);
  for (int i=0; i<size_ne; i++)
    printf ("\033[31m%d ", new_edges[i]);

  printf ("\033[0;30m\n");
}


//=====GPU functions for walk through========================================


//-------------------------------------------------------
template <class T>
__global__ void init_value (T* vector, T value, int size)
//-------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < size)
    vector[i] = value;
}

//------------------------------------------------------------------
template <class T>
__global__ void edge_cuts (bool* edges, int size, T* weights, T cut)
//------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size) return;

  edges[i] = (weights[i] > cut);
}

//-------------------------------------------------------------------------------------
__global__ void first_vertex (bool* first_vertex, int* ivertex, int* overtex, int size)
//-------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= size || j >= size) return;

  if (ivertex[i] == overtex[j])
    first_vertex[i] = false;
}

//------------------------------------------------------------------------------------------------------
__global__ void end_vertex (bool* first_vertex, bool* last_vertex, int* ivertex, int* overtex, int size)
//------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= size || j >= size) return;

  if (ivertex[i] == overtex[j]) {
    first_vertex[i] = false;
    last_vertex[j] = false;
  }
}

//-----------------------------------------------------------------------------------------------
__global__ void next_vertex (bool *next_vertex, int* ivertex, int* overtex, int isize, int osize)
//-----------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= isize || j >= osize) return;

  if (ivertex[i] == overtex[j])
    next_vertex[j] = true;
}

//-----------------------------------------------------------------------------
//template <class T>
__global__ void cuda_layers_duplicate_edges (bool *duplicates, bool *L1_mask, bool *L2_mask, int L1_nedges, int *L1_source, int* L1_target, int L2_nedges, int *L2_source, int *L2_target)
//-----------------------------------------------------------------------------
{
  *duplicates = false;
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= L1_nedges || j >= L2_nedges) return;

  if (L1_source[i] == L2_source[j]  &&  L1_target[i] == L2_target[j]) {
    L1_mask[i] = L2_mask[j] = false;
    *duplicates = true;
    printf ("DUPLICATE EDGE FOUND ON 2 DIFFERENT LAYERS \n");
  }
}



//=====CPU functions for walk through========================================


//----------------------------------------------------------------------------------
template <class T>
CUDA_walkthrough<T>::CUDA_walkthrough (boost::program_options::variables_map &po_vm)
//----------------------------------------------------------------------------------
{
  clock_t start, end;
  _blocks = po_vm["gpu-nb-blocks"].as<int>();
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _event_filename_pattern = po_vm["input-filename-pattern"].as<std::string> ();
  _output_dir = po_vm["output-dir"].as<std::string>();
  _module_map_dir = po_vm["input-module-map"].template as<std::string>();
  _weights_cut = po_vm["walkthrough-weights-cut"].as<T>();
  _min_hits = po_vm["walkthrough-min-hits"].as<int>();
  int device = po_vm["gpu-core"].as<int>();

  size_t f, t;
  cudaDeviceReset();
  cudaSetDevice(device);
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: free memory " << f/pow(1024,3) << " Go / " << t/pow(1024,3) << "Go" << std::endl;

  // log all vertices events filenames
  std::string log_vertices_filenames = "events-vertices.txt";
  std::string cmd_vertices = "ls " + _events_dir + " |grep hit |grep " + _event_filename_pattern + " > " + log_vertices_filenames;
  std::cout << "cmd = " << cmd_vertices << std::endl;
  system(cmd_vertices.c_str());

  // log all edges events filenames
  std::string log_edges_filenames = "events-edges.txt";
  std::string cmd_edges = "ls " + _events_dir + " |grep edge |grep " + _event_filename_pattern + " > " + log_edges_filenames;
  std::cout << "cmd = " << cmd_edges << std::endl;
  system(cmd_edges.c_str());

  // log all tracks events filenames
  std::string log_tracks_filenames = "events-tracks.txt";
  std::string cmd_tracks = "ls " + _events_dir + " |grep track |grep " + _event_filename_pattern + " > " + log_tracks_filenames;
  std::cout << "cmd = " << cmd_tracks << std::endl;
  system(cmd_edges.c_str());

  // open files containing events filenames
  std::ifstream v_file (log_vertices_filenames);
  if (v_file.fail())
    throw std::invalid_argument("Cannot open file " + log_vertices_filenames);

  std::ifstream e_file (log_edges_filenames);
  if (e_file.fail())
    throw std::invalid_argument("Cannot open file " + log_edges_filenames);

  std::ifstream t_file (log_tracks_filenames);
  if (t_file.fail())
    throw std::invalid_argument("Cannot open file " + log_tracks_filenames);

  std::string vertices_filename, edges_filename, tracks_filename;
  v_file >> vertices_filename;
  e_file >> edges_filename;
  t_file >> tracks_filename;

  for (; !e_file.eof() && !v_file.eof() && !t_file.eof();) {
    std::cout << "vertices filename = " << vertices_filename << std::endl;
    std::cout << "edges filename = " << edges_filename << std::endl;
    std::cout << "tracks filename = " << tracks_filename << std::endl;
    _G = new CUDA_graph<T> (_events_dir, vertices_filename, edges_filename);

    start = clock();
    // --------------------
    // cut low edge weights
    //---------------------
    weight_cuts (_weights_cut);
    std::cout << "nb of edges after first cut at 0.01 = " << (*_edges).nb_edges() << std::endl;

    CUDA_edges<T> *edge_layers;
    edge_layers = new CUDA_edges<T> [30]; // up to 30 layers of hits

    // ----------------------
    // get 1st layer of edges
    // ----------------------
    std::cout << red << "calling 1st edges" << reset;
    first_edges (edge_layers[0]); // (from the center of the detector)
//    last_edges (edge_layers[0]); // (to the center of the detector)
    std::cout << red << "end calling 1st edges" << reset;

    //------------------
    // build edge layers (output last edge vertex -> input next edge)
    //------------------
    int nb_layers = layers (edge_layers);
    std::cout << "nb layers = " << nb_layers << std::endl;
    std::cout << "nb filtered edges = " << (*_edges).nb_edges() << std::endl;

    //-----------------------------
    // tag edges from 0 to nb edges
    //-----------------------------
    edge_layers[nb_layers-1].tag_edges (_blocks);

    // delete the following lines------------------------------
    int sum = 0;
    for (int i=0; i<nb_layers; i++)
      sum += edge_layers[i].nb_edges();
    std::cout << "nb of edges in layers = " << sum << std::endl;
    print_colored_vector<<<1,1>>> (edge_layers[nb_layers-1].target(), edge_layers[nb_layers-1].nb_edges(), edge_layers[nb_layers-1].nb_edges());
    print_colored_vector<<<1,1>>> (edge_layers[nb_layers-1].source(), edge_layers[nb_layers-1].nb_edges(), edge_layers[nb_layers-1].nb_edges());
    print_colored_vector<<<1,1>>> (edge_layers[nb_layers-1].tags(), edge_layers[nb_layers-1].nb_edges(), edge_layers[nb_layers-1].nb_edges());
    // end of delete-------------------------------------------

    _factor = 1;
    for (int i=nb_layers-2; i>=0; i--) {
      if (i+1 < _min_hits) edge_layers[i].cut_new_edges (edge_layers[i+1], _blocks);
      std::cout << "layer nb edges = " << edge_layers[i].nb_edges() << reset;
      sort (edge_layers[i], edge_layers[i+1]);
      cudaDeviceSynchronize();
    }

    int nb_reconstructed_tracks = edge_layers[0].layer_tag(); // edge_layers[0].layer_tag() starts at 1 (0->n = n elements) / tag = 0 not a track or deleted edge
    _tracks = new CUDA_tracks (nb_reconstructed_tracks, nb_layers);

    std::cout << cyan << "nb tracks = " << edge_layers[0].layer_tag() << reset;
    GPU_ERROR_CHECK (cudaGetLastError());
    for (int i=0; i<nb_layers; i++) {
      edge_layers[i].untag_duplicate_targets (_factor, _blocks);
      (*_tracks).add (edge_layers[i], _blocks);
    }

    end = clock ();
    std::cout << red << "walkthrough cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << reset;
    std::cout << "-----------------------------------------------------------------------------------" << std::endl;
//    CUDA_graph<T> G(_events_dir, vertices_filename, edges_filename);
//    incoming_vertex(G);
    std::cout << "end step" << std::endl;
    std::cout << "nb layers = " << nb_layers << std::endl;

    for (int i=0; i<nb_layers; i++)
      std::cout << "final dim of layer #" << i << " = " << edge_layers[i].nb_edges() << std::endl;
    std::string filename = _output_dir + "/tracks-" + edges_filename; // pass as parameter when calling executable
    std::cout << "filename = " << filename << std::endl;

    // load real tracks
    tracks real_tracks;
    real_tracks.read_vertices_csv (_events_dir, vertices_filename);
    real_tracks.read_edges_csv (_events_dir, tracks_filename);

    (*_tracks).save (_min_hits, real_tracks.hitID(), filename);
    GPU_ERROR_CHECK (cudaGetLastError());

    // rebuild tracks
    real_tracks.build();

    // send tracks to GPU
    CUDA_tracks cuda_real_tracks (real_tracks);
    CUDA_mask tracks_match ((*_tracks).size());
    int * tracks_positions;
    cudaMalloc (&tracks_positions, nb_reconstructed_tracks * sizeof(int));
    dim3 grid = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    init_vector<<<grid,_blocks>>> (tracks_positions, -1, nb_reconstructed_tracks);

    // compare build tracks with real tracks
    GPU_ERROR_CHECK (cudaGetLastError());
    int max_hits_per_tracks = nb_layers + 1; // n layers = n edges = n+1 hits
    CUDA_mask real_tracks_match (cuda_real_tracks.size());
    int blocks_2d = sqrt (2 * _blocks);
    dim3 blocks_dim_2d (blocks_2d,blocks_2d);
    dim3 grid_dim_2d ((nb_reconstructed_tracks + blocks_2d - 1) / blocks_2d, (real_tracks.nb_tracks() + blocks_2d - 1) / blocks_2d);

    associate_reconstructed_real_tracks<<<grid_dim_2d,blocks_dim_2d>>> (tracks_positions, (*_tracks).hits(), (*_tracks).nb_hits(), cuda_real_tracks.hits(), cuda_real_tracks.nb_hits(), max_hits_per_tracks, _min_hits, nb_reconstructed_tracks, real_tracks.nb_tracks());

    dim3 grid_dim = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    compare_tracks <<<grid_dim,_blocks>>> (tracks_match.cuda_mask(), real_tracks_match.cuda_mask(), tracks_positions,
                                          (*_tracks).hits(), (*_tracks).nb_hits(), cuda_real_tracks.hits(), cuda_real_tracks.nb_hits(), max_hits_per_tracks, _min_hits, nb_reconstructed_tracks, real_tracks.nb_tracks());

    CUDA_mask perfect (nb_reconstructed_tracks);
    int *true_positive, *false_positive, *false_negative;
    cudaMalloc (&true_positive, nb_reconstructed_tracks * sizeof(int));
    cudaMalloc (&false_positive, nb_reconstructed_tracks * sizeof(int));
    cudaMalloc (&false_negative, nb_reconstructed_tracks * sizeof(int));
    evaluate_track_reconstruction<<<grid_dim,_blocks>>> (true_positive, false_positive, false_negative, perfect.cuda_mask(),
                                                         tracks_match.cuda_mask(), real_tracks_match.cuda_mask(), tracks_positions,
                                                        (*_tracks).hits(), (*_tracks).nb_hits(), cuda_real_tracks.hits(), cuda_real_tracks.nb_hits(),
                                                         max_hits_per_tracks, nb_reconstructed_tracks);

    for (int i=0; i<=nb_reconstructed_tracks; i++) {
      print_track_reconstruction <<<1,1>>> (i, tracks_match.cuda_mask(), real_tracks_match.cuda_mask(), tracks_positions, perfect.cuda_mask(),
                                           (*_tracks).hits(), (*_tracks).nb_hits(), cuda_real_tracks.hits(), cuda_real_tracks.nb_hits(), max_hits_per_tracks, _min_hits, nb_reconstructed_tracks);
//      print_statistics<<<1,1>>> (i, true_positive, false_positive, false_negative, tracks_positions, (*_tracks).nb_hits(), cuda_real_tracks.nb_hits(), nb_reconstructed_tracks);
    }

    int nb_perfects = perfect.scan (_blocks);
    std::cout << "nb reconstructed tracks = " << nb_reconstructed_tracks << std::endl;
    std::cout << green << "nb perfects = " << nb_perfects << reset;
    std::cout << blue << "% of perfects = " << (float) nb_perfects / (float) nb_reconstructed_tracks * 100  << reset;
    cudaDeviceSynchronize();
    cudaFree (tracks_positions);
    cudaDeviceSynchronize();
    GPU_ERROR_CHECK (cudaGetLastError());
//    exit(0);
//    delete _tracks;

    e_file >> edges_filename;
    v_file >> vertices_filename;
    t_file >> tracks_filename;
  }

  v_file.close();
  e_file.close();
  t_file.close();

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);
  std::cout << blue << "CUDA infos: used memory " << (total_memory - free_memory)/pow(1024,3) << " Go / " << total_memory/pow(1024,3) << "Go" << reset;
  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());

//  module_map_triplet<T> module_map_triplet;
//  module_map_triplet.read_TTree(_module_map_dir.c_str());
//  if (!module_map_triplet)
//    throw std::runtime_error("Cannot retrieve ModuleMap from " + _module_map_dir);

//  _cuda_module_map_doublet = CUDA_module_map_doublet<T> (module_map_triplet);
//  _cuda_module_map_doublet.HostToDevice();
//  _cuda_module_map_triplet = CUDA_module_map_triplet<T> (module_map_triplet);
//  _cuda_module_map_triplet.HostToDevice();

//  std::cout << "# of modules = " << module_map_triplet.module_map().size() << std::endl;
}


//---------------------------------------
template <class T>
CUDA_walkthrough<T>::~CUDA_walkthrough ()
//---------------------------------------
{
  delete _G;
  delete _edges;
}


//--------------------------------------------------------------
// cuts on edge weight (weights are issued by the GNN algorithm)
template <class T>
void CUDA_walkthrough<T>::weight_cuts (T cut_value)
//--------------------------------------------------------------
{
  dim3 grid_dim = (((*_G).size() + _blocks - 1) / _blocks);

  CUDA_mask mask((*_G).size());
  edge_cuts<<<grid_dim,_blocks>>> (mask.cuda_mask(), (*_G).size(), (*_G).weights(), cut_value);

  _edges = new CUDA_edges<T> ((*_G).edges(), mask, _blocks);
}


//---------------------------------------------------------------------
// extract first vertices
template <class T>
void CUDA_walkthrough<T>::first_edges (CUDA_edges<T>& cuda_first_edges)
//---------------------------------------------------------------------
{
  int nb_edges = (*_edges).nb_edges();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;
  CUDA_mask cuda_first_vertex_mask(nb_edges);
  init_value<<<grid_dim,_blocks>>> (cuda_first_vertex_mask.cuda_mask(), true, nb_edges);
  std::cout << "nb total edges before selection = " << nb_edges << std::endl;

  int blocks_2d = sqrt (2 * _blocks);
  int size_2d = (nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  first_vertex<<<grid_dim_2d,block_dim_2d>>> (cuda_first_vertex_mask.cuda_mask(), (*_edges).source(), (*_edges).target(), nb_edges);

  //------------------
  // build first edges
  //------------------

  cuda_first_edges.build (_edges, cuda_first_vertex_mask, _blocks);

  //-------------
  // reduce edges
  //-------------

  cuda_first_vertex_mask.reverse (_blocks);
//  CUDA_mask cuda_other_vertex_mask (nb_edges);
//  reverse_mask<<<grid_dim,_blocks>>> (cuda_other_vertex_mask.cuda_mask(), cuda_first_vertex_mask.cuda_mask(), nb_edges);
//  CUDA_edges<T> cuda_other_vertex (_edges, cuda_other_vertex_mask, _blocks);
//  CUDA_edges<T> cuda_other_vertex (_edges, cuda_first_vertex_mask, _blocks);
//  int nb_other_vertices = cuda_other_vertex.nb_edges();

//  std::cout << blue << "nb 1st vertices = " << cuda_first_edges.nb_edges() << reset;
//  std::cout << "# other vertices = " << nb_other_vertices << std::endl;

////  (*_edges).reduce (cuda_other_vertex_mask, _blocks);
  (*_edges).reduce (cuda_first_vertex_mask, _blocks);

  std::cout << "nb edges = " << (*_edges).nb_edges() << std::endl;
  std::cout << "end 1st edges" << std::endl;
}


//--------------------------------------------------------------------
// extract last vertices
template <class T>
void CUDA_walkthrough<T>::last_edges (CUDA_edges<T>& cuda_first_edges)
//--------------------------------------------------------------------
{
  int nb_edges = (*_edges).nb_edges();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;
  CUDA_mask cuda_last_vertex_mask(nb_edges);
  init_value<<<grid_dim,_blocks>>> (cuda_last_vertex_mask.cuda_mask(), true, nb_edges);
  std::cout << "nb total edges before selection = " << nb_edges << std::endl;

  int blocks_2d = sqrt (2 * _blocks);
  int size_2d = (nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  first_vertex<<<grid_dim_2d,block_dim_2d>>> (cuda_last_vertex_mask.cuda_mask(), (*_edges).target(), (*_edges).source(), nb_edges);

  //-------------
  // reduce edges
  //-------------

  CUDA_mask cuda_other_vertex_mask (nb_edges);
  reverse_mask<<<grid_dim,_blocks>>> (cuda_other_vertex_mask.cuda_mask(), cuda_last_vertex_mask.cuda_mask(), nb_edges);
  CUDA_edges<T> cuda_other_vertex (_edges, cuda_other_vertex_mask, _blocks);
  int nb_other_vertices = cuda_other_vertex.nb_edges();

  //------------------
  // build first edges
  //------------------

  cuda_first_edges.build (_edges, cuda_last_vertex_mask, _blocks);

  std::cout << blue << "nb 1st vertices = " << cuda_first_edges.nb_edges() << reset;
  std::cout << "# other vertices = " << nb_other_vertices << std::endl;

  (*_edges).reduce (cuda_other_vertex_mask, _blocks);

  std::cout << "nb edges = " << (*_edges).nb_edges() << std::endl;
  std::cout << "end 1st edges" << std::endl;
}


//---------------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_walkthrough<T>::end_edges (CUDA_edges<T>& cuda_first_edges, CUDA_edges<T>& cuda_last_edges)
//---------------------------------------------------------------------------------------------------
{
  int nb_edges = (*_edges).nb_edges();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;
  CUDA_mask cuda_first_vertex_mask (nb_edges), cuda_last_vertex_mask (nb_edges);
  init_value<<<grid_dim,_blocks>>> (cuda_first_vertex_mask.cuda_mask(), true, nb_edges);
  init_value<<<grid_dim,_blocks>>> (cuda_last_vertex_mask.cuda_mask(), true, nb_edges);

  int blocks_2d = sqrt (2 * _blocks);
  int size_2d = (nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  end_vertex<<<grid_dim_2d,block_dim_2d>>> (cuda_first_vertex_mask.cuda_mask(), cuda_last_vertex_mask.cuda_mask(), (*_edges).source(), (*_edges).target(), nb_edges);

  //----------------------------------
  // merge first and last vertex masks
  //----------------------------------

  CUDA_mask cuda_end_vertex_mask(nb_edges);
  merge_masks<<<grid_dim,_blocks>>> (cuda_end_vertex_mask.cuda_mask(), cuda_first_vertex_mask.cuda_mask(), cuda_last_vertex_mask.cuda_mask(), nb_edges);

  // reduce edges (vertices in and out)
  int nb_end_vertices = cuda_end_vertex_mask.scan(_blocks);
  CUDA_mask cuda_other_vertex_mask (nb_edges);
  reverse_mask<<<grid_dim,_blocks>>> (cuda_other_vertex_mask.cuda_mask(), cuda_end_vertex_mask.cuda_mask(), nb_edges);
  CUDA_edges<T> cuda_other_vertex (_edges, cuda_other_vertex_mask, _blocks);
  int nb_other_vertices = cuda_other_vertex.nb_edges();

  //-------------------
  // reduce hit_id list
  //-------------------
/*  include this in edges class
  CUDA_mask cuda_hitID_in_mask ((*_G).vertices());
  cudaMemset (cuda_hitID_in_mask.cuda_mask(), false, (*_G).vertices() * sizeof(bool));
  dim3 grid_dim_hits = (nb_other_vertices + _blocks - 1) / _blocks;
  tag_mask<<<grid_dim_hits,_blocks>>> (cuda_hitID_in_mask.cuda_mask(), cuda_other_vertex.source(), nb_other_vertices);
  int nb_hitsID_in = cuda_hitID_in_mask.scan (_blocks);
*/
//  int *cuda_other_hits_ID;
//  cudaMalloc (&cuda_other_hits_ID, nb_hitsID_in * sizeof(int));
//  grid_dim_hits = ((*_G).vertices() + _blocks - 1) / _blocks;
//  compact_stream<<<grid_dim_hits,_blocks>>> (cuda_other_hits_ID, (*_G).hit_id(), cuda_hitID_in_mask.cuda_mask(), cuda_hitID_in_mask.cuda_mask_sum(), (*_G).vertices());

  //----------------
  // build end edges
  //----------------

  cuda_first_edges.build (_edges, cuda_first_vertex_mask, _blocks);
  cuda_last_edges.build (_edges, cuda_last_vertex_mask, _blocks);

  std::cout << blue << "nb 1st vertices = " << cuda_first_edges.nb_edges() << reset;
  std::cout << "# other vertices = " << nb_other_vertices << std::endl;
//  std::cout << "# hits in = " << nb_hitsID_in << std::endl;
  std::cout << "# last vertices = " << cuda_last_edges.nb_edges() << std::endl;
  std::cout << "# end vertices = " << nb_end_vertices << std::endl;

  (*_edges).reduce (cuda_other_vertex_mask, _blocks);

  std::cout << "nb edges = " << (*_edges).nb_edges() << std::endl;
  std::cout << "nb of elements = " << cuda_first_edges.nb_edges() << std::endl;
}


//-------------------------------------------------------------------------------------------------------
// extract next edge
template <class T>
void CUDA_walkthrough<T>::next_edges (CUDA_edges<T>& cuda_next_edges, CUDA_edges<T>& cuda_previous_edges)
//-------------------------------------------------------------------------------------------------------
{
  int blocks_2d = sqrt (2 * _blocks);
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  int nb_vertices = (*_edges).nb_edges();
  int nb_previous_vertices = cuda_previous_edges.nb_edges();
  int size_vtxo = (nb_vertices + blocks_2d - 1) / blocks_2d;
  int size_vtx1 = (nb_previous_vertices + blocks_2d - 1) / blocks_2d;
  dim3 grid_dim_2d_vtx2 (size_vtx1, size_vtxo);
  CUDA_mask cuda_next_vertex_mask (nb_vertices);
  next_vertex<<<grid_dim_2d_vtx2,block_dim_2d>>> (cuda_next_vertex_mask.cuda_mask(), cuda_previous_edges.target(), (*_edges).source(), nb_previous_vertices, nb_vertices);

  cuda_next_edges.build (_edges, cuda_next_vertex_mask, _blocks);
}


//-------------------------------------------------------------------------------------------------------
// extract previous edge
template <class T>
void CUDA_walkthrough<T>::previous_edges (CUDA_edges<T>& cuda_next_edges, CUDA_edges<T>& cuda_prev_edges)
//-------------------------------------------------------------------------------------------------------
{
  int blocks_2d = sqrt (2 * _blocks);
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  int nb_vertices = (*_edges).nb_edges();
  int nb_prev_vertices = cuda_prev_edges.nb_edges();
  int size_vtxo = (nb_vertices + blocks_2d - 1) / blocks_2d;
  int size_vtx1 = (nb_prev_vertices + blocks_2d - 1) / blocks_2d;
  dim3 grid_dim_2d_vtx2 (size_vtx1, size_vtxo);
  CUDA_mask cuda_next_vertex_mask (nb_vertices);
  next_vertex<<<grid_dim_2d_vtx2,block_dim_2d>>> (cuda_next_vertex_mask.cuda_mask(), cuda_prev_edges.source(), (*_edges).target(), nb_prev_vertices, nb_vertices);

  cuda_next_edges.build (_edges, cuda_next_vertex_mask, _blocks);
}


//--------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
int CUDA_walkthrough<T>::layers (CUDA_edges<T> *edge_layers, int step)
//--------------------------------------------------------------------
{
  step++;
  std::cout << "calling next edges" << std::endl;
  next_edges (edge_layers[step], edge_layers[step-1]);
//  previous_edges (edge_layers[step], edge_layers[step-1]);
  std::cout << cyan << " layer # " << step-1 << " size = " << edge_layers[step-1].nb_edges() << reset;
  std::cout << yellow << edge_layers[step-1].nb_edges() << " -> " << edge_layers[step].nb_edges() << reset;
  if (edge_layers[step].nb_edges()) step = layers (edge_layers, step);

  return step;
}


//------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_walkthrough<T>::layers_duplicate_edges (CUDA_edges<T> *edge_layers, int nb_layers)
//------------------------------------------------------------------------------------------
{
  int blocks_2d = sqrt (2 * _blocks);
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  bool *duplicates;
  cudaMalloc (&duplicates, sizeof(bool));

  for (int i=1; i<nb_layers-1; i++) {  // first layer cannot contain other layer edges (they would be in the first layer - layer with no antecedent)
    int L1_nb_edges = edge_layers[i].nb_edges();
    int size1 = (L1_nb_edges + blocks_2d - 1) / blocks_2d;
    CUDA_mask L1_mask (L1_nb_edges);
    dim3 grid_dim = ((L1_nb_edges + _blocks - 1) / _blocks);
    init_vector<<<grid_dim,_blocks>>> (L1_mask.cuda_mask(), false, L1_nb_edges);

    for (int j=i+1; j<nb_layers; j++) {
      int L2_nb_edges = edge_layers[j].nb_edges();
      int size2 = (L2_nb_edges + blocks_2d - 1) / blocks_2d;
      CUDA_mask L2_mask (L2_nb_edges);
      grid_dim = ((L2_nb_edges + _blocks - 1) / _blocks);
      init_vector<<<grid_dim,_blocks>>> (L2_mask.cuda_mask(), true, L2_nb_edges);

      dim3 grid_dim_2d (size1, size2);
      cuda_layers_duplicate_edges<<<grid_dim_2d,_blocks>>> (duplicates, L1_mask.cuda_mask(), L2_mask.cuda_mask(), L1_nb_edges, edge_layers[i].source(), edge_layers[i].target(), L2_nb_edges, edge_layers[j].source(), edge_layers[j].target());
    }
  }
  cudaFree (duplicates);
}


//------------------------------------------------------------------------------
template <class T>
void CUDA_walkthrough<T>::sort (CUDA_edges<T>& layer, CUDA_edges<T>& next_layer)
//------------------------------------------------------------------------------
{
  int layer_nb_edges = layer.nb_edges();
  dim3 grid_dim ((layer_nb_edges + _blocks - 1) / _blocks);
  CUDA_mask edges_mask (layer_nb_edges);

  int blocks_2D = sqrt (2 * _blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int next_layer_nb_edges = next_layer.nb_edges();
  int size_source = (layer_nb_edges + blocks_2D - 1) / blocks_2D;
  int size_target = (next_layer_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (size_source, size_target);

  connect_edges<<<grid_dim_2D,block_dim_2D>>> (edges_mask.cuda_mask(), layer_nb_edges, layer.target(), next_layer_nb_edges, next_layer.source());

  // get next layer edges in layer (segregate next layer edges and new edges)
  CUDA_edges<T> next_layer_edges (&layer, edges_mask, _blocks); // next_layer_edges <-> (layer target edges == next layer source edges)

//  if (next_layer_edges.nb_edges() == layer.nb_edges()) {  // copy tag of existing edges
//    layer.connect_edges (next_layer, _factor, _blocks);
//    }
//  else {  // new tag number for new edges on layer

  next_layer_edges.connect_edges (next_layer, _factor, _blocks); // get edges layer tag from next_layer edges
  thrust::device_vector<int> sorted_vector (next_layer_edges.nb_edges()); // (next_layer_edges.nb_edges());
  thrust_sort (sorted_vector, next_layer_edges.tags(), next_layer_edges.nb_edges(), _blocks);

  // get new edges on layer
  edges_mask.reverse (_blocks);
  CUDA_edges<T> new_edges (&layer, edges_mask, _blocks);
  new_edges.tag_edges (_blocks, next_layer_edges.layer_tag());
//    layer.merge_edges (next_layer_edges, new_edges, _blocks);
  layer.merge_edges (next_layer_edges, new_edges, thrust::raw_pointer_cast (&sorted_vector[0]), _blocks);

  /*
  // print old (green) and new (red) edges with tags
  print_colored_vector<<<1,1>>> (layer.target(), layer.nb_edges(), next_layer_edges.nb_edges());
  print_colored_vector<<<1,1>>> (layer.source(), layer.nb_edges(), next_layer_edges.nb_edges());
  print_colored_double_vector<<<1,1>>> (layer.weight(), layer.nb_edges(), next_layer_edges.nb_edges());
  print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());
  */

  layer.untag_duplicate_sources (_factor, _blocks);
}
