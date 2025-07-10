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

#include "edge_layer_connector.cuh"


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
  printf ("print vector from edge_layer_connector.cu \n");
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

__global__ void print_hits_in_tracks (bool *hits, int nb_hits)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i) return;

  for (int k=0; k<nb_hits; k++)
    if (hits[k]) printf ("\033[0;34m%d ", k);

  printf ("\033[0;30m \n");
}


//=====GPU functions for edge layer connector========================================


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
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= L1_nedges || j >= L2_nedges) return;

  if (L1_source[i] == L2_source[j]  &&  L1_target[i] == L2_target[j]) {
    L1_mask[i] = L2_mask[j] = false;
    *duplicates = true;
    printf ("DUPLICATE EDGE FOUND ON 2 DIFFERENT LAYERS \n");
  }
}

//------------------------------------------------------------------------------------
__global__ void tag_hits (bool *hits_in_tracks, int *source, int* target, int nb_hits)
//------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_hits) return;

  hits_in_tracks[source[i]] = true;
  hits_in_tracks[target[i]] = true;
}

//----------------------------------------------------------------------------------------------
__global__ void tag_hits (bool *hits_in_tracks, int *source, int* target, int *tag, int nb_hits)
//----------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_hits || !tag[i]) return;

  hits_in_tracks[source[i]] = true;
  hits_in_tracks[target[i]] = true;
}

//---------------------------------------------------------------------------------------------------------
__global__ void filter_existing_hits (bool *mask, int *hits, bool *hits_in_tracks, int nb_edges, int shift)
//---------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges) return;

  if (hits_in_tracks[hits[shift+i]]) mask[shift+i] = false; // if targets is from an edge of an existing track, mask[i] is already set to 0 (reverse mask)
}


//=====CPU functions for edge layer connector========================================


//----------------------------------------------------------------------------------------------------
template <class T>
CUDA_edge_layer_connector<T>::CUDA_edge_layer_connector (boost::program_options::variables_map &po_vm)
//----------------------------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_cuts, end_cuts;
  clock_t start_1st_edges, end_1st_edges;
  clock_t start_rebuild, end_rebuild;
  _blocks = po_vm["gpu-nb-blocks"].as<int>();
  _events_dir = po_vm["input-dir"].as<std::string>() + "/";
  _event_filename_pattern = po_vm["input-filename-pattern"].as<std::string> ();
  _output_dir = po_vm["output-dir"].as<std::string>();
  _module_map_dir = po_vm["input-module-map"].template as<std::string>();
  _weights_cut = po_vm["edge-layer-connector-weights-cut"].as<T>();
  _min_hits = po_vm["edge-layer-connector-min-hits"].as<int>();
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
  system(cmd_tracks.c_str());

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

    std::cout << "start time" << std::endl;
    start = start_cuts = clock();

    // --------------------
    // cut low edge weights
    //---------------------
    weight_cuts ();
//print_vector<<<1,1>>> (_edges->source(), 20);
//print_vector<<<1,1>>> (_edges->source(), (*_edges).nb_edges()-20, (*_edges).nb_edges());

    cudaDeviceSynchronize();
    start_1st_edges = end_cuts = clock();
//    std::cout << "nb of edges after first cut at 0.01 = " << (*_edges).nb_edges() << std::endl;

    _edge_layers = new CUDA_edges<T> [30]; // up to 30 layers of hits

    // ----------------------
    // get 1st layer of edges
    // ----------------------
    first_edges (_edge_layers[0]); // (from the center of the detector)
//print_vector<<<1,1>>> (_edge_layers[0].source(), 0, _edge_layers[0].nb_edges());

//    last_edges (_edge_layers[0]); // (to the center of the detector)
    cudaDeviceSynchronize();
    start_rebuild = end_1st_edges = clock();

    int nb_edges = (*_edges).nb_edges();

    //// define edges as not included in a track (false = not included in a track, true = already part of a track)
    // define hit indices as not included in a rebuilt track
    int nb_hits = (*_G).vertices();
//    cudaMalloc (&_hits_in_tracks, nb_hits * sizeof(bool));
//    cudaMemset (_hits_in_tracks, false, nb_hits * sizeof(bool));

    //------------------
    // build edge layers (output last edge vertex -> input next edge)
    //------------------
    int nb_layers = layers ();
    std::cout << "nb layers = " << nb_layers + 1 << std::endl; // last edges = 2 layers - next edges = 1 layer
    std::cout << "nb filtered edges = " << (*_edges).nb_edges() << std::endl;
    std::cout << "nb hits = " << (*_G).vertices() << std::endl;

    //-----------------------------------------
    // tag first layer edges from 0 to nb edges (close to the outer part of the detector)
    //-----------------------------------------

    _edge_layers[nb_layers-1].tag_edges (_blocks);

    // tag used hits in the largest tracks
    int nb_edges_last_layer = _edge_layers[nb_layers-1].nb_edges();
    dim3 grid = (nb_edges_last_layer + _blocks - 1) / _blocks;
    std::cout << "last layer nb edges = " << _edge_layers[nb_layers-1].nb_edges() << std::endl;
//    tag_hits<<<grid,_blocks>>> (_hits_in_tracks, _edge_layers[nb_layers-1].source(), _edge_layers[nb_layers-1].target(), nb_edges_last_layer);
//    print_hits_in_tracks<<<1,1>>> (_hits_in_tracks, nb_hits);

    _factor = 1;
    print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].target(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());
    print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].source(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());
    print_colored_double_vector<<<1,1>>> (_edge_layers[nb_layers-1].weight(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());
    print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].tags(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());

    cudaDeviceSynchronize();

    //--------------------------
    // for each layer sort edges (as edge of an existing track vs new edges) and tag them
    //--------------------------
    for (int i=nb_layers-2; i>=0; i--) {
      if (i+1 < _min_hits) _edge_layers[i].cut_new_edges (_edge_layers[i+1], _blocks);
      std::cout << "layer nb edges = " << _edge_layers[i].nb_edges() << reset;
      sort (_edge_layers[i], _edge_layers[i+1]);
//      print_edges<<<1,1>>> (_edge_layers[i].source(), _edge_layers[i].target(), _edge_layers[i].global_edges_position (), (*_edges).tags(), _edge_layers[i].nb_edges());
      cudaDeviceSynchronize();
//if (i < nb_layers-4) exit(0);
  
    // untag duplicate valid vertices in previous layers
    }

    int nb_reconstructed_tracks = _edge_layers[0].layer_tag(); // _edge_layers[0].layer_tag() starts at 1 (0->n = n elements) / tag = 0 not a track or deleted edge
    _tracks = new CUDA_tracks (nb_reconstructed_tracks, nb_layers);

    // copy layers to tracks (columns with same tag -> track as a line)
    for (int i=0; i<nb_layers; i++) {
      _edge_layers[i].untag_duplicate_targets (_factor, _blocks);
      (*_tracks).add (_edge_layers[i], _blocks);
    }

    cudaDeviceSynchronize();
    end = end_rebuild = clock ();

    // get memory info
    size_t free_memory, total_memory;
    cudaMemGetInfo (&free_memory, &total_memory);

    std::cout << red << "edge layer connector cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << reset;
    std::cout << "-----------------------------------------------------------------------------------" << std::endl;
//    CUDA_graph<T> G(_events_dir, vertices_filename, edges_filename);
//    incoming_vertex(G);
    std::cout << "end step" << std::endl;
    std::cout << "nb layers = " << nb_layers << std::endl;

    for (int i=0; i<nb_layers; i++)
      std::cout << "final dim of layer #" << i << " = " << _edge_layers[i].nb_edges() << std::endl;
    std::string filename = _output_dir + "/tracks-" + edges_filename; // pass as parameter when calling executable
    std::cout << "filename = " << filename << std::endl;

    std::ofstream outfile;
    outfile.open("excel-edge-layer-connector-data.txt", std::ios_base::app);

    outfile << (*_edges).nb_edges() << ","
            << _edge_layers[0].layer_tag() << ","
            << nb_layers << ","
            << (long double)(end - start) / CLOCKS_PER_SEC << ","
            << (long double)(end_cuts - start_cuts) / CLOCKS_PER_SEC << ","
            << (long double)(end_1st_edges - start_1st_edges) / CLOCKS_PER_SEC << ","
            << (long double)(end_rebuild - start_rebuild) / CLOCKS_PER_SEC << ","
              << (total_memory - free_memory)/pow(1024,3)
              << std::endl;
    outfile.close();

    // load real tracks
    tracks real_tracks;
    real_tracks.read_vertices_csv (_events_dir, vertices_filename);
    real_tracks.read_edges_csv (_events_dir, tracks_filename);
std::cout << "real edges event dir = " << _events_dir << std::endl;
std::cout << "real edges filename = " << vertices_filename << std::endl;
std::cout << "real tracks filename = " << tracks_filename << std::endl;

    std::cout << "save tracks in " << filename << std::endl;
    (*_tracks).save (_min_hits, real_tracks.hitID(), filename);

    // rebuild tracks
    real_tracks.build (_min_hits);

    // send tracks to GPU
    CUDA_tracks cuda_real_tracks (real_tracks);
    CUDA_mask tracks_match ((*_tracks).size());
    int *tracks_positions;
    std::cout << "nb reconst. tracks = " << nb_reconstructed_tracks << " vs " << (*_tracks).nb_tracks() << std::endl;
    cudaMalloc (&tracks_positions, nb_reconstructed_tracks * sizeof(int));
//    dim3 grid = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    grid = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    init_vector<<<grid,_blocks>>> (tracks_positions, -1, nb_reconstructed_tracks);

    // compare build tracks with real tracks
    int max_hits_per_tracks = nb_layers + 1; // n layers = n edges = n+1 hits
    CUDA_mask real_tracks_match (cuda_real_tracks.size());
    int blocks_2d = sqrt (2 * _blocks);
    dim3 blocks_dim_2d (blocks_2d,blocks_2d);
    dim3 grid_dim_2d ((nb_reconstructed_tracks + blocks_2d - 1) / blocks_2d, (real_tracks.nb_tracks() + blocks_2d - 1) / blocks_2d);

    print_track<<<1,1>>> ((*_tracks).nb_hits(), (*_tracks).hits(), 2, (*_tracks).max_hits_per_track ());
    print_track<<<1,1>>> ((*_tracks).nb_hits(), (*_tracks).hits(), 7, (*_tracks).max_hits_per_track ());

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
    std::cout << blue << "% of perfects in reconstructed = " << (float) nb_perfects / (float) nb_reconstructed_tracks * 100  << reset;
    std::cout << blue << "% of perfects in true tracks = " << (float) nb_perfects / (float) real_tracks.nb_tracks() * 100  << reset;
    std::cout << green << "total GPU time for reco = " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
    std::cout << blue << "cuts = " << (long double)(end_cuts - start_cuts) / CLOCKS_PER_SEC << reset;
    std::cout << blue << "1st edges = " << (long double)(end_1st_edges - start_1st_edges) / CLOCKS_PER_SEC << reset;
    std::cout << blue << "rebuild = " << (long double)(end_rebuild - start_rebuild) / CLOCKS_PER_SEC << reset;
    std::cout << green << "memory = " << (total_memory - free_memory)/pow(1024,3) << reset;
cudaDeviceSynchronize();
    cudaFree (false_negative);
    cudaFree (false_positive);
    cudaFree (true_positive);
    cudaFree (tracks_positions);
    cudaDeviceSynchronize();
    GPU_ERROR_CHECK (cudaGetLastError());

    e_file >> edges_filename;
    v_file >> vertices_filename;
    t_file >> tracks_filename;
    delete _G;
    delete _edges;
    delete [] _edge_layers;
    delete _tracks;
//    cudaFree (_hits_in_tracks);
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


//-------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
CUDA_edge_layer_connector<T>::CUDA_edge_layer_connector (CUDA_graph<T>* G, const T& weights_cut, const int& min_hits, int blocks, int max_hits_per_track)
//-------------------------------------------------------------------------------------------------------------------------------------------------------
{
  _blocks = blocks;
  _G = G;
  _weights_cut = weights_cut;
  _min_hits = min_hits;
  _edge_layers = new CUDA_edges<T> [max_hits_per_track]; // nb of hits layers
}

//---------------------------------------------------------
template <class T>
CUDA_edge_layer_connector<T>::~CUDA_edge_layer_connector ()
//---------------------------------------------------------
{
  delete _edges;
}

//------------------------------------------------
template <class T>
void CUDA_edge_layer_connector<T>::build_tracks ()
//------------------------------------------------
{
  // --------------------
  // cut low edge weights
  //---------------------
  weight_cuts ();

  // ----------------------
  // get 1st layer of edges
  // ----------------------
  first_edges (_edge_layers[0]); // (from the center of the detector)

  int nb_edges = (*_edges).nb_edges();

  //------------------
  // build edge layers (output last edge vertex -> input next edge)
  //------------------
  int nb_layers = layers ();
//  std::cout << "nb layers = " << nb_layers << std::endl;
//  std::cout << "nb filtered edges = " << (*_edges).nb_edges() << std::endl;

  //-----------------------------------------
  // tag first layer edges from 0 to nb edges (close to the outer part of the detector)
  //-----------------------------------------

  _edge_layers[nb_layers-1].tag_edges (_blocks);

  _factor = 1;
//  print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].target(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());
//  print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].source(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());
//  print_colored_double_vector<<<1,1>>> (_edge_layers[nb_layers-1].weight(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());
//  print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].tags(), _edge_layers[nb_layers-1].nb_edges(), _edge_layers[nb_layers-1].nb_edges());

  //--------------------------
  // for each layer sort edges (as edge of an existing track vs new edges) and tag them
  //--------------------------

  for (int i=nb_layers-2; i>=0; i--) {
    if (i+1 < _min_hits) _edge_layers[i].cut_new_edges (_edge_layers[i+1], _blocks);
    sort (_edge_layers[i], _edge_layers[i+1]);
  }

    int nb_reconstructed_tracks = _edge_layers[0].layer_tag(); // _edge_layers[0].layer_tag() starts at 1 (0->n = n elements) / tag = 0 not a track or deleted edge
    _tracks = new CUDA_tracks (nb_reconstructed_tracks, nb_layers);

    // copy layers to tracks (columns with same tag -> track as a line)
    for (int i=0; i<nb_layers; i++) {
      _edge_layers[i].untag_duplicate_targets (_factor, _blocks);
      (*_tracks).add (_edge_layers[i], _blocks);
    }
}

//--------------------------------------------------------------
// cuts on edge weight (weights are issued by the GNN algorithm)
template <class T>
void CUDA_edge_layer_connector<T>::weight_cuts ()
//--------------------------------------------------------------
{
  dim3 grid_dim = (((*_G).size() + _blocks - 1) / _blocks);

  CUDA_mask mask((*_G).size());
  edge_cuts<<<grid_dim,_blocks>>> (mask.cuda_mask(), (*_G).size(), (*_G).weights(), _weights_cut);

  _edges = new CUDA_edges<T> ((*_G).edges(), mask, _blocks);
}


//------------------------------------------------------------------------------
// extract first vertices
template <class T>
void CUDA_edge_layer_connector<T>::first_edges (CUDA_edges<T>& cuda_first_edges)
//------------------------------------------------------------------------------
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
//  std::cout << "end 1st edges" << std::endl;
}


//-----------------------------------------------------------------------------
// extract last vertices
template <class T>
void CUDA_edge_layer_connector<T>::last_edges (CUDA_edges<T>& cuda_first_edges)
//-----------------------------------------------------------------------------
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


//------------------------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_edge_layer_connector<T>::end_edges (CUDA_edges<T>& cuda_first_edges, CUDA_edges<T>& cuda_last_edges)
//------------------------------------------------------------------------------------------------------------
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


//----------------------------------------------------------------------------------------------------------------
// extract next edge
template <class T>
void CUDA_edge_layer_connector<T>::next_edges (CUDA_edges<T>& cuda_next_edges, CUDA_edges<T>& cuda_previous_edges)
//----------------------------------------------------------------------------------------------------------------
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

  cuda_next_edges.build (_edges, cuda_next_vertex_mask, _blocks); // build the new layer of edges with a link to the global edges position
}


//----------------------------------------------------------------------------------------------------------------
// extract previous edge
template <class T>
void CUDA_edge_layer_connector<T>::previous_edges (CUDA_edges<T>& cuda_next_edges, CUDA_edges<T>& cuda_prev_edges)
//----------------------------------------------------------------------------------------------------------------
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


//-------------------------------------------------
// build layers of edges based on layer edge target -> edge source of next layer
template <class T>
int CUDA_edge_layer_connector<T>::layers (int step)
//-------------------------------------------------
{
  step++;
  // build layers from the inside to the outside of the detector
  next_edges (_edge_layers[step], _edge_layers[step-1]);
  if (_edge_layers[step].nb_edges()) step = layers (step);

  return step;
}


//---------------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_edge_layer_connector<T>::layers_duplicate_edges (CUDA_edges<T> *edge_layers, int nb_layers)
//---------------------------------------------------------------------------------------------------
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


//---------------------------------------------------------------------------------------
template <class T>
void CUDA_edge_layer_connector<T>::sort (CUDA_edges<T>& layer, CUDA_edges<T>& next_layer)
//---------------------------------------------------------------------------------------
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

//  print_vector<<<1,1>>> (next_layer.tags(), next_layer.nb_edges());
//  print_vector<<<1,1>>> (layer.tags(), layer.nb_edges());

  // create edges mask with 0 if layer.target is not in next_layer.source (new egde) ans 1 if layer.target is in next_layer.source (existing edge)
  connect_edges<<<grid_dim_2D,block_dim_2D>>> (edges_mask.cuda_mask(), layer_nb_edges, layer.target(), next_layer_nb_edges, next_layer.source());

  // get next layer edges in layer (separate next layer (existing) edges and new edges)
  CUDA_edges<T> next_layer_edges (&layer, edges_mask, _blocks); // next_layer_edges <-> (layer target edges == next layer source edges)

//  if (next_layer_edges.nb_edges() == layer.nb_edges()) {  // copy tag of existing edges
//    layer.connect_edges (next_layer, _factor, _blocks);
//    }
//  else {  // new tag number for new edges on layer

  // get edges layer tag from next_layer edges tag
  next_layer_edges.connect_edges (next_layer, _factor, _blocks);

  // sort edges by tag (=> edges are ordered by track)
  thrust::device_vector<int> sorted_vector (next_layer_edges.nb_edges()); // (next_layer_edges.nb_edges());
  thrust_sort (sorted_vector, next_layer_edges.tags(), next_layer_edges.nb_edges(), _blocks);

  // get new edges on layer
  edges_mask.reverse (_blocks);

  // kill new edges hit target part of another track
  int nb_new_edges = layer.nb_edges() - next_layer_edges.nb_edges();
  dim3 grid = (nb_new_edges + _blocks - 1) / _blocks;
  print_vector<<<1,1>>> (edges_mask.cuda_mask(), edges_mask.size());
  // kill new edges when source or target hit is already part of a track
//  filter_existing_hits<<<grid,_blocks>>> (edges_mask.cuda_mask(), layer.target(), _hits_in_tracks, nb_new_edges, next_layer_edges.nb_edges());
//  filter_existing_hits<<<grid,_blocks>>> (edges_mask.cuda_mask(), layer.source(), _hits_in_tracks, nb_new_edges, next_layer_edges.nb_edges());
  print_vector<<<1,1>>> (edges_mask.cuda_mask(), edges_mask.size());

  // create new edges
  CUDA_edges<T> new_edges (&layer, edges_mask, _blocks);
std::cout << "new edges size " << new_edges.nb_edges() << std::endl;;
  new_edges.tag_edges (_blocks, next_layer_edges.layer_tag());

//  new_edges.tag_edges (next_layer_edges.layer_tag(), _edges_tag, _blocks);
//    layer.merge_edges (next_layer_edges, new_edges, _blocks);
GPU_ERROR_CHECK (cudaGetLastError());
  layer.merge_edges (next_layer_edges, new_edges, thrust::raw_pointer_cast (&sorted_vector[0]), _blocks); // pb with sorted_vector size ?
GPU_ERROR_CHECK (cudaGetLastError());

  // print hits in tracks (blue)
  cudaDeviceSynchronize();
//  print_hits_in_tracks<<<1,1>>> (_hits_in_tracks, (*_G).vertices());

  // print old (green) and new (red) edges with tags
  print_colored_vector<<<1,1>>> (layer.target(), layer.nb_edges(), next_layer_edges.nb_edges());
  print_colored_vector<<<1,1>>> (layer.source(), layer.nb_edges(), next_layer_edges.nb_edges());
  print_colored_double_vector<<<1,1>>> (layer.weight(), layer.nb_edges(), next_layer_edges.nb_edges());
  print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());

//  print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());
  layer.untag_duplicate_sources (_factor, _blocks);
//  grid = (layer.nb_edges() + _blocks - 1) / _blocks;
//  tag_hits<<<grid,_blocks>>> (_hits_in_tracks, layer.source(), layer.target(), layer.tags(), layer.nb_edges());
//  print_hits_in_tracks<<<1,1>>> (_hits_in_tracks, (*_G).vertices());
  print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());
}
