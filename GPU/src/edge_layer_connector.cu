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
__global__ void print (T* vector, int* mask, int size) {
  for (int i = 0; i < size; i++)
    printf ("%d ", vector[mask[i]]);
  printf ("\n");
}

template <class T>
__global__ void print (int* v1, int* v2, T* v3, int* pos, bool* mask, int size) {
  for (int i = 0; i < size; i++)
    if (mask[i])
      printf ("i = %d / source = %d target = %d weight = %f \n", i, v1[pos[i]], v2[pos[i]], v3[pos[i]]);
}

template <class T>
__global__ void print (T* vector, int size, char* txt = "") {
  printf ("print vector from edge_layer_connector.cu \n");
  for (int i = 0; i < size; i++)
    printf ("\033[31m%d ", vector[i]);
  printf ("\n");
}

__global__ void print_layer (int* connected_edges, int size_ce, int* new_edges, int size_ne) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i)
    return;

  for (int i = 0; i < size_ce; i++)
    printf ("\033[32m%d ", connected_edges[i]);
  for (int i = 0; i < size_ne; i++)
    printf ("\033[31m%d ", new_edges[i]);

  printf ("\033[0;30m\n");
}

__global__ void print_hits_in_tracks (bool* hits, int nb_hits) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i)
    return;

  for (int k = 0; k < nb_hits; k++)
    if (hits[k])
      printf ("\033[0;34m%d ", k);

  printf ("\033[0;30m \n");
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void print_last_edges (int* pos, bool* mask, int* source, int* target, int size) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i)
    return;

  for (int k = 0; k < size; k++) {
    int p = pos[k];
    printf ("edge: %d - %d tag = %d \n", source[p], target[p], mask[p]);
  }

  printf ("\n");
}

__global__ void null_kernel () {}

//=====GPU functions for edge layer connector==========================================================================


//---------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void edges_cut (bool* mask, T* weights, T cut, int size) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size)
    return;

  mask[i] = (weights[i] > cut);
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void first_vertex (bool* first_vertex, int* ivertex, int* overtex, int size) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= size || j >= size)
    return;

  if (ivertex[i] == overtex[j])
    first_vertex[i] = false;
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void end_vertex (bool* first_vertex, bool* last_vertex, int* ivertex, int* overtex, int size) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= size || j >= size)
    return;

  if (ivertex[i] == overtex[j])
    first_vertex[i] = false;
  last_vertex[j] = false;
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void next_vertex (bool* next_vertex, int* layer_overtex, int* edges_ivertex, int* edges_overtex, int isize,
                             int osize) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;

  if (i >= isize || j >= osize)
    return;

  int ivertex = edges_ivertex[j];
  if (layer_overtex[i] == ivertex)
    next_vertex[j] = true;
}

//-----------------------------------------------------------------------------
// template <class T>
__global__ void cuda_layers_duplicate_edges (bool* duplicates, bool* L1_mask, bool* L2_mask, int L1_nedges,
                                             int* L1_source, int* L1_target, int L2_nedges, int* L2_source,
                                             int* L2_target)
//-----------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= L1_nedges || j >= L2_nedges)
    return;

  if (L1_source[i] == L2_source[j] && L1_target[i] == L2_target[j]) {
    L1_mask[i] = L2_mask[j] = false;
    *duplicates = true;
    printf ("DUPLICATE EDGE FOUND ON 2 DIFFERENT LAYERS \n");
  }
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void tag_hits (bool* hits_in_tracks, int* source, int* target, int nb_hits) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_hits)
    return;

  hits_in_tracks[source[i]] = true;
  hits_in_tracks[target[i]] = true;
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void tag_hits (bool* hits_in_tracks, int* source, int* target, int* tag, int nb_hits) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_hits || !tag[i])
    return;

  hits_in_tracks[source[i]] = true;
  hits_in_tracks[target[i]] = true;
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void filter_last_edges (bool* mask, int* positions, bool* last_edges_mask, int nb_edges) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges)
    return;

  mask[i] = mask[i] && last_edges_mask[positions[i]];
  // if (mask[i] && last_edges_mask[i]) printf ("i=%d last edge \n", i);
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void filter_existing_hits (bool* mask, int* hits, bool* hits_in_tracks, int nb_edges, int shift) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges)
    return;

  if (hits_in_tracks[hits[shift + i]])
    mask[shift + i] =
        false; // if targets is from an edge of an existing track, mask[i] is already set to 0 (reverse mask)
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void untag_last_edges (bool* last_edges_mask, int* positions, int* tags, int nb_edges) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_edges)
    return;
  if (!tags[i])
    return;

  last_edges_mask[positions[i]] = false;
}

//---------------------------------------------------------------------------------------------------------------------
__global__ void indices2hitID (int* indices, int* hitID, int nb_vertices, int size) {
  //---------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= size)
    return;

  int p = indices[i];
  if (p >= nb_vertices)
    return;
  indices[i] = hitID[p];
}


//=====CPU functions for edge layer connector========================================


//----------------------------------------------------------------------------------------------------
template <class T>
CUDA_edge_layer_connector<T>::CUDA_edge_layer_connector (boost::program_options::variables_map& po_vm)
//----------------------------------------------------------------------------------------------------
{
  _nb_layers = 0;

  clock_t start, end;
  _blocks = po_vm["gpu-nb-blocks"].as<int> ();
  _events_dir = po_vm["input-dir"].as<std::string> () + "/";
  _event_filename_pattern = po_vm["input-filename-pattern"].as<std::string> ();
  _output_dir = po_vm["output-dir"].as<std::string> ();
  _module_map_dir = po_vm["input-module-map"].template as<std::string> ();
  _weights_cut = po_vm["edge-layer-connector-weights-cut"].as<T> ();
  _min_hits = po_vm["edge-layer-connector-min-hits"].as<int> ();
  _max_layers = po_vm["max-hits-per-track"]
                    .as<int> (); // up to 30 layers of hits (default value that can be changed -> use a parameter option
  int device = po_vm["gpu-core"].as<int> ();

  size_t f, t;
  cudaDeviceReset ();
  cudaSetDevice (device);
  cudaMemGetInfo (&f, &t);
  std::cout << "CUDA infos: free memory " << f / pow (1024, 3) << " Go / " << t / pow (1024, 3) << "Go" << std::endl;

  // log all vertices events filenames
  std::string log_vertices_filenames = "events-vertices.txt";
  std::string cmd_vertices =
      "ls " + _events_dir + " |grep hit |grep " + _event_filename_pattern + " > " + log_vertices_filenames;
  std::cout << "cmd = " << cmd_vertices << std::endl;
  system (cmd_vertices.c_str ());

  // log all edges events filenames
  std::string log_edges_filenames = "events-edges.txt";
  std::string cmd_edges =
      "ls " + _events_dir + " |grep edge |grep " + _event_filename_pattern + " > " + log_edges_filenames;
  std::cout << "cmd = " << cmd_edges << std::endl;
  system (cmd_edges.c_str ());

  // log all tracks events filenames
  std::string log_tracks_filenames = "events-tracks.txt";
  std::string cmd_tracks =
      "ls " + _events_dir + " |grep track |grep " + _event_filename_pattern + " > " + log_tracks_filenames;
  system (cmd_tracks.c_str ());

  // open files containing events filenames
  std::ifstream v_file (log_vertices_filenames);
  if (v_file.fail ())
    throw std::invalid_argument ("Cannot open file " + log_vertices_filenames);

  std::ifstream e_file (log_edges_filenames);
  if (e_file.fail ())
    throw std::invalid_argument ("Cannot open file " + log_edges_filenames);

  std::ifstream t_file (log_tracks_filenames);
  if (t_file.fail ())
    throw std::invalid_argument ("Cannot open file " + log_tracks_filenames);

  std::string vertices_filename, edges_filename, tracks_filename;
  v_file >> vertices_filename;
  e_file >> edges_filename;
  t_file >> tracks_filename;

  // warm up GPU card
  clock_t start_null = clock ();
  null_kernel<<<1, 1>>> ();
  cudaDeviceSynchronize ();
  clock_t end_null = clock ();
  std::cout << red << "init card cpu time : " << (long double)(end_null - start_null) / CLOCKS_PER_SEC << reset;

  for (; !e_file.eof () && !v_file.eof () && !t_file.eof ();) {
    std::cout << "vertices filename = " << vertices_filename << std::endl;
    std::cout << "edges filename = " << edges_filename << std::endl;
    std::cout << "tracks filename = " << tracks_filename << std::endl;
    _G = new CUDA_graph<T> (_events_dir, vertices_filename, edges_filename);

    std::cout << "start time" << std::endl;
    cudaDeviceSynchronize ();
    start = clock ();

    _edge_layers = new CUDA_edges<T>[_max_layers];
    build_tracks ();
    int nb_reconstructed_tracks = _edge_layers[0].layer_tag (); // _edge_layers[0].layer_tag() starts at 1 (0->n = n
                                                                // elements) / tag = 0 not a track or deleted edge

    cudaDeviceSynchronize ();
    end = clock ();

    // get memory info
    size_t free_memory, total_memory;
    cudaMemGetInfo (&free_memory, &total_memory);

    std::cout << red << "edge layer connector cpu time : " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
    std::cout << "-----------------------------------------------------------------------------------" << std::endl;
    //    CUDA_graph<T> G(_events_dir, vertices_filename, edges_filename);
    //    incoming_vertex(G);
    ///    std::cout << "end step" << std::endl;
    ///    std::cout << "nb layers = " << nb_layers << std::endl;

    for (int i = 0; i < _nb_layers; i++)
      std::cout << "final dim of layer #" << i << " = " << _edge_layers[i].nb_edges () << std::endl;
    std::string filename = _output_dir + "/tracks-" + edges_filename; // pass as parameter when calling executable
    std::string filename_real =
        _output_dir + "/real-tracks-" + edges_filename; // pass as parameter when calling executable
    std::cout << "save tracks in " << filename << std::endl;
    save (filename);

    std::ofstream outfile;
    outfile.open ("excel-edge-layer-connector-data.txt", std::ios_base::app);

    outfile << (*_edges).nb_edges () << "," << _edge_layers[0].layer_tag () << "," << _nb_layers << ","
            << (long double)(end - start) / CLOCKS_PER_SEC << "," << (total_memory - free_memory) / pow (1024, 3)
            << std::endl;
    outfile.close ();

    // load real tracks
    tracks real_tracks;
    real_tracks.read_vertices_csv (_events_dir, vertices_filename);
    real_tracks.read_edges_csv (_events_dir, tracks_filename);
    std::cout << "real edges event dir = " << _events_dir << std::endl;
    std::cout << "real edges filename = " << vertices_filename << std::endl;
    std::cout << "real tracks filename = " << tracks_filename << std::endl;

    // rebuild tracks
    real_tracks.build (_min_hits);

    // send tracks to GPU
    CUDA_tracks<T> cuda_real_tracks (real_tracks);
    real_tracks.save (_min_hits, filename_real);

    // convert indices to hitID
    int tracks_size = cuda_real_tracks.size ();
    dim3 grid = (tracks_size + _blocks - 1) / _blocks;
    indices2hitID<<<grid, _blocks>>> (cuda_real_tracks.hits (), _G->hit_id (), _G->vertices (), tracks_size);

    int* nb_hits_sum;
    cudaMalloc (&nb_hits_sum, (real_tracks.nb_tracks () + 1) * sizeof (int));
    cudaMemcpy (nb_hits_sum, real_tracks.hits_by_track_sum ().data (), (real_tracks.nb_tracks () + 1) * sizeof (int),
                cudaMemcpyHostToDevice);

    for (int i = 1; i <= 10; i++)
      std::cout << "last_tracks size = " << real_tracks.nb_hits_by_track ()[real_tracks.nb_tracks () - i] << std::endl;

    CUDA_mask tracks_match ((*_tracks).size ());
    int* tracks_positions;
    std::cout << "nb reconst. tracks = " << nb_reconstructed_tracks << " vs " << (*_tracks).nb_tracks () << std::endl;
    std::cout << "nb real tracks = " << real_tracks.nb_tracks () << std::endl;
    cudaMalloc (&tracks_positions, nb_reconstructed_tracks * sizeof (int));
    //    dim3 grid = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    grid = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    init_vector<<<grid, _blocks>>> (tracks_positions, -1, nb_reconstructed_tracks);

    // compare build tracks with real tracks
    int max_hits_per_tracks = _nb_layers + 1; // n layers = n edges = n+1 hits
    CUDA_mask real_tracks_match (cuda_real_tracks.size ());

    int blocks_2d = sqrt (_blocks);
    dim3 blocks_dim_2d (blocks_2d, blocks_2d);
    dim3 grid_dim_2d ((nb_reconstructed_tracks + blocks_2d - 1) / blocks_2d,
                      (real_tracks.nb_tracks () + blocks_2d - 1) / blocks_2d);

    print_track<<<1, 1>>> ((*_tracks).nb_hits (), (*_tracks).hits (), 2, (*_tracks).max_hits_per_track ());
    print_track<<<1, 1>>> ((*_tracks).nb_hits (), (*_tracks).hits (), 7, (*_tracks).max_hits_per_track ());

    associate_reconstructed_real_tracks<<<grid_dim_2d, blocks_dim_2d>>> (
        tracks_positions, (*_tracks).hits (), (*_tracks).nb_hits (), cuda_real_tracks.hits (), nb_hits_sum,
        max_hits_per_tracks, _min_hits, nb_reconstructed_tracks, real_tracks.nb_tracks ());

    dim3 grid_dim = (nb_reconstructed_tracks + _blocks - 1) / _blocks;
    compare_tracks<<<grid_dim, _blocks>>> (tracks_match.cuda_mask (), real_tracks_match.cuda_mask (), tracks_positions,
                                           (*_tracks).hits (), (*_tracks).nb_hits (), cuda_real_tracks.hits (),
                                           nb_hits_sum, max_hits_per_tracks, _min_hits, nb_reconstructed_tracks,
                                           real_tracks.nb_tracks ());

    CUDA_mask perfect (nb_reconstructed_tracks);
    CUDA_mask partial (nb_reconstructed_tracks);
    int *true_positive, *false_positive, *false_negative;
    cudaMalloc (&true_positive, nb_reconstructed_tracks * sizeof (int));
    cudaMalloc (&false_positive, nb_reconstructed_tracks * sizeof (int));
    cudaMalloc (&false_negative, nb_reconstructed_tracks * sizeof (int));
    evaluate_track_reconstruction<<<grid_dim, _blocks>>> (
        true_positive, false_positive, false_negative, perfect.cuda_mask (), partial.cuda_mask (),
        tracks_match.cuda_mask (), real_tracks_match.cuda_mask (), tracks_positions, (*_tracks).hits (),
        (*_tracks).nb_hits (), cuda_real_tracks.hits (), nb_hits_sum, max_hits_per_tracks, nb_reconstructed_tracks);

    filename_real = _output_dir + "/tracks-perfects.csv";
    std::cout << "saving perfects to " << filename_real << std::endl;
    int nb_perfects = perfect.scan (_blocks);
    (*_tracks).save (_min_hits, perfect, filename_real);

    for (int i = 0; i <= nb_reconstructed_tracks; i++) {
      print_track_reconstruction<<<1, 1>>> (i, tracks_match.cuda_mask (), real_tracks_match.cuda_mask (),
                                            tracks_positions, perfect.cuda_mask (), (*_tracks).hits (),
                                            (*_tracks).nb_hits (), cuda_real_tracks.hits (), nb_hits_sum,
                                            max_hits_per_tracks, _min_hits, nb_reconstructed_tracks);
      //      print_statistics<<<1,1>>> (i, true_positive, false_positive, false_negative, tracks_positions,
      //      (*_tracks).nb_hits(), cuda_real_tracks.nb_hits(), nb_reconstructed_tracks);
    }

    int nb_partials = partial.scan (_blocks);
    std::cout << "nb first edges = " << _edge_layers[0].nb_edges () << std::endl;
    std::cout << "nb reconstructed tracks = " << nb_reconstructed_tracks << std::endl;
    std::cout << green << "nb perfects = " << nb_perfects << reset;
    std::cout << blue
              << "% of perfects in reconstructed = " << (float)nb_perfects / (float)nb_reconstructed_tracks * 100
              << reset;
    std::cout << blue << "% of perfects in true tracks = " << (float)nb_perfects / (float)real_tracks.nb_tracks () * 100
              << reset;
    std::cout << magenta
              << "% of partials in reconstructed = " << (float)nb_partials / (float)nb_reconstructed_tracks * 100
              << reset;
    std::cout << magenta
              << "% of partials in true tracks = " << (float)nb_partials / (float)real_tracks.nb_tracks () * 100
              << reset;
    std::cout << red << "total GPU time for reco = " << (long double)(end - start) / CLOCKS_PER_SEC << reset;
    std::cout << green << "memory = " << (total_memory - free_memory) / pow (1024, 3) << reset;
    cudaDeviceSynchronize ();
    cudaFree (nb_hits_sum);
    cudaFree (false_negative);
    cudaFree (false_positive);
    cudaFree (true_positive);
    cudaFree (tracks_positions);
    //    cudaFree (_edges_position);
    cudaDeviceSynchronize ();
    GPU_ERROR_CHECK (cudaGetLastError ());

    e_file >> edges_filename;
    v_file >> vertices_filename;
    t_file >> tracks_filename;
    delete _G;
    delete _edges;
    delete[] _edge_layers;
    delete _tracks;
    cudaFree (_hits_in_tracks);
    _nb_layers = 0;
  }

  v_file.close ();
  e_file.close ();
  t_file.close ();

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);
  std::cout << blue << "CUDA infos: used memory " << (total_memory - free_memory) / pow (1024, 3) << " Go / "
            << total_memory / pow (1024, 3) << "Go" << reset;
  cudaDeviceSynchronize ();
  GPU_ERROR_CHECK (cudaGetLastError ());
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
CUDA_edge_layer_connector<T>::CUDA_edge_layer_connector (CUDA_graph<T>* G, const T& weights_cut, const int& min_hits,
                                                         int blocks, int max_hits_per_track)
//-------------------------------------------------------------------------------------------------------------------------------------------------------
{
  _blocks = blocks;
  _G = G;
  _weights_cut = weights_cut;
  _min_hits = min_hits;
  _max_layers = max_hits_per_track;
  _edge_layers = new CUDA_edges<T>[_max_layers]; // nb of hits layers
  _nb_layers = 0;
}

//---------------------------------------------------------
template <class T>
CUDA_edge_layer_connector<T>::~CUDA_edge_layer_connector ()
//---------------------------------------------------------
{
  if (_nb_layers) {
    cudaDeviceSynchronize ();
    delete _edges;
    delete[] _edge_layers;
    delete _tracks;
  }
}

//------------------------------------------------
template <class T>
void CUDA_edge_layer_connector<T>::build_tracks ()
//------------------------------------------------
{
  // cut low edge weights
  //---------------------
  weight_cuts ();

  // define hit indices as not included in a layer
  int nb_hits = (*_G).vertices ();

  // ---------------------------------
  // get 1st and last layer of edges
  // (from the center of the detector)
  // ---------------------------------

  CUDA_mask last_edges_mask;
  end_edges (last_edges_mask);

  // define hit indices as not included in a rebuilt track

  cudaMalloc (&_hits_in_tracks, nb_hits * sizeof (bool));
  cudaMemsetAsync (_hits_in_tracks, false, nb_hits * sizeof (bool));

  //------------------
  // build edge layers (output last edge vertex -> input next edge)
  //------------------
  _nb_layers = layers (last_edges_mask);

  //-----------------------------------------
  // tag first layer edges from 0 to nb edges (close to the outer part of the detector)
  //-----------------------------------------
  _edge_layers[_nb_layers - 1].tag_edges (_blocks);

  int nb_edges_last_layer = _edge_layers[_nb_layers - 1].nb_edges ();
  dim3 grid = (nb_edges_last_layer + _blocks - 1) / _blocks;
  tag_hits<<<grid, _blocks>>> (_hits_in_tracks, _edge_layers[_nb_layers - 1].source (),
                               _edge_layers[_nb_layers - 1].target (), nb_edges_last_layer);

  _factor = 1;
  //--------------------------
  // for each layer sort edges (as edge of an existing track vs new edges) and tag them
  //--------------------------
  for (int i = _nb_layers - 2; i >= 0; i--) {
    if (i + 1 + 1 < _min_hits)
      _edge_layers[i].cut_new_edges (_edge_layers[i + 1], _blocks);
    sort (_edge_layers[i], _edge_layers[i + 1], last_edges_mask, i);
  }

  int nb_reconstructed_tracks = _edge_layers[0].layer_tag (); // _edge_layers[0].layer_tag() starts at 1 (0->n = n
                                                              // elements) / tag = 0 not a track or deleted edge
  _tracks = new CUDA_tracks<T> (nb_reconstructed_tracks, _nb_layers);

  // copy layers to tracks (columns with same tag -> track as a line)
  for (int i = 0; i < _nb_layers; i++) {
    _edge_layers[i].untag_duplicate_targets (_factor, _blocks);
    (*_tracks).add (_edge_layers[i], _blocks);
  }

  // convert indices to hitID
  int tracks_size = _tracks->size ();
  grid = (tracks_size + _blocks - 1) / _blocks;
  indices2hitID<<<grid, _blocks>>> (_tracks->hits (), _G->hit_id (), _G->vertices (), tracks_size);

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);

  cudaFree (_hits_in_tracks);

  //--------------------------
  // for each layer sort edges (as edge of an existing track vs new edges) and tag them
  //--------------------------
  //  for (int i=nb_layers-2; i>=0; i--) {
  //    if (i+1 < _min_hits) _edge_layers[i].cut_new_edges (_edge_layers[i+1], _blocks);
  //    sort (_edge_layers[i], _edge_layers[i+1], last_edges_mask, i);
  //  }

  //  // ----------------------
  //  // get 1st layer of edges
  //  // ----------------------
  //  first_edges (_edge_layers[0]); // (from the center of the detector)

  /*
    // ---------------------------------
    // get 1st and last layer of edges
    // (from the center of the detector)
    // ---------------------------------

    int nb_edges = (*_edges).nb_edges();
    CUDA_edges<T> last_edges;
    end_edges (_edge_layers[0], last_edges);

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
  //  print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].target(), _edge_layers[nb_layers-1].nb_edges(),
  _edge_layers[nb_layers-1].nb_edges());
  //  print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].source(), _edge_layers[nb_layers-1].nb_edges(),
  _edge_layers[nb_layers-1].nb_edges());
  //  print_colored_double_vector<<<1,1>>> (_edge_layers[nb_layers-1].weight(), _edge_layers[nb_layers-1].nb_edges(),
  _edge_layers[nb_layers-1].nb_edges());
  //  print_colored_vector<<<1,1>>> (_edge_layers[nb_layers-1].tags(), _edge_layers[nb_layers-1].nb_edges(),
  _edge_layers[nb_layers-1].nb_edges());

    //--------------------------
    // for each layer sort edges (as edge of an existing track vs new edges) and tag them
    //--------------------------

    for (int i=nb_layers-2; i>=0; i--) {
      if (i+1 < _min_hits) _edge_layers[i].cut_new_edges (_edge_layers[i+1], _blocks);
      sort (_edge_layers[i], _edge_layers[i+1], last_edges);
    }

      int nb_reconstructed_tracks = _edge_layers[0].layer_tag(); // _edge_layers[0].layer_tag() starts at 1 (0->n = n
  elements) / tag = 0 not a track or deleted edge _tracks = new CUDA_tracks (nb_reconstructed_tracks, nb_layers);

      // copy layers to tracks (columns with same tag -> track as a line)
      for (int i=0; i<nb_layers; i++) {
        _edge_layers[i].untag_duplicate_targets (_factor, _blocks);
        (*_tracks).add (_edge_layers[i], _blocks);
      }
  */
}

//--------------------------------------------------------------
// cuts on edge weight (weights are issued by the GNN algorithm)
template <class T>
void CUDA_edge_layer_connector<T>::weight_cuts ()
//--------------------------------------------------------------
{
  int nb_edges = (*_G).size ();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;

  CUDA_mask mask (nb_edges);
  edges_cut<<<grid_dim, _blocks>>> (mask.cuda_mask (), (*_G).weights (), _weights_cut, nb_edges);
  _edges = new CUDA_edges<T> ((*_G).edges (), mask, _blocks);
  _nb_edges = (*_edges).nb_edges ();
}

//------------------------------------------------------------------------------
// extract first vertices
template <class T>
void CUDA_edge_layer_connector<T>::first_edges (CUDA_edges<T>& cuda_first_edges)
//------------------------------------------------------------------------------
{
  int nb_edges = (*_edges).nb_edges ();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;
  CUDA_mask cuda_first_vertex_mask;
  cuda_first_vertex_mask.init (nb_edges, true, _blocks);
  std::cout << "nb total edges before selection = " << nb_edges << std::endl;

  int blocks_2d = sqrt (2 * _blocks);
  int size_2d = (nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  first_vertex<<<grid_dim_2d, block_dim_2d>>> (cuda_first_vertex_mask.cuda_mask (), (*_edges).source (),
                                               (*_edges).target (), nb_edges);

  //------------------
  // build first edges
  //------------------

  cuda_first_edges.build (_edges, cuda_first_vertex_mask, _blocks);

  //-------------
  // reduce edges
  //-------------

  cuda_first_vertex_mask.reverse (_blocks);
  //  CUDA_mask cuda_other_vertex_mask (nb_edges);
  //  reverse_mask<<<grid_dim,_blocks>>> (cuda_other_vertex_mask.cuda_mask(), cuda_first_vertex_mask.cuda_mask(),
  //  nb_edges); CUDA_edges<T> cuda_other_vertex (_edges, cuda_other_vertex_mask, _blocks); CUDA_edges<T>
  //  cuda_other_vertex (_edges, cuda_first_vertex_mask, _blocks); int nb_other_vertices = cuda_other_vertex.nb_edges();

  //  std::cout << blue << "nb 1st vertices = " << cuda_first_edges.nb_edges() << reset;
  //  std::cout << "# other vertices = " << nb_other_vertices << std::endl;

  ////  (*_edges).reduce (cuda_other_vertex_mask, _blocks);
  (*_edges).reduce (cuda_first_vertex_mask, _blocks);

  std::cout << "nb edges = " << (*_edges).nb_edges () << std::endl;
  //  std::cout << "end 1st edges" << std::endl;
}


//-----------------------------------------------------------------------------
// extract last vertices
template <class T>
void CUDA_edge_layer_connector<T>::last_edges (CUDA_edges<T>& cuda_first_edges)
//-----------------------------------------------------------------------------
{
  int nb_edges = (*_edges).nb_edges ();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;
  CUDA_mask cuda_last_vertex_mask;
  cuda_last_vertex_mask.init (nb_edges, true, _blocks);
  std::cout << "nb total edges before selection = " << nb_edges << std::endl;

  int blocks_2d = sqrt (2 * _blocks);
  int size_2d = (nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  first_vertex<<<grid_dim_2d, block_dim_2d>>> (cuda_last_vertex_mask.cuda_mask (), (*_edges).target (),
                                               (*_edges).source (), nb_edges);

  //-------------
  // reduce edges
  //-------------

  CUDA_mask cuda_other_vertex_mask (nb_edges);
  reverse_mask<<<grid_dim, _blocks>>> (cuda_other_vertex_mask.cuda_mask (), cuda_last_vertex_mask.cuda_mask (),
                                       nb_edges);
  CUDA_edges<T> cuda_other_vertex (_edges, cuda_other_vertex_mask, _blocks);
  int nb_other_vertices = cuda_other_vertex.nb_edges ();

  //------------------
  // build first edges
  //------------------

  cuda_first_edges.build (_edges, cuda_last_vertex_mask, _blocks);

  std::cout << blue << "nb 1st vertices = " << cuda_first_edges.nb_edges () << reset;
  std::cout << "# other vertices = " << nb_other_vertices << std::endl;

  (*_edges).reduce (cuda_other_vertex_mask, _blocks);

  std::cout << "nb edges = " << (*_edges).nb_edges () << std::endl;
  std::cout << "end 1st edges" << std::endl;
}


//---------------------------------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_edge_layer_connector<T>::end_edges (CUDA_edges<T>& cuda_first_edges, CUDA_edges<T>& cuda_last_edges)
//---------------------------------------------------------------------------------------------------------------------
{
  int nb_edges = (*_edges).nb_edges ();
  dim3 grid_dim = (nb_edges + _blocks - 1) / _blocks;
  CUDA_mask cuda_first_vertex_mask (nb_edges), cuda_last_vertex_mask (nb_edges);
  cuda_first_vertex_mask.init (nb_edges, true, _blocks);
  cuda_last_vertex_mask.init (nb_edges, true, _blocks);

  int blocks_2d = sqrt (2 * _blocks);
  int size_2d = (nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  end_vertex<<<grid_dim_2d, block_dim_2d>>> (cuda_first_vertex_mask.cuda_mask (), cuda_last_vertex_mask.cuda_mask (),
                                             (*_edges).source (), (*_edges).target (), nb_edges);

  //----------------
  // build 1st edges
  //----------------

  cuda_first_edges.build (_edges, cuda_first_vertex_mask, _blocks);
  cuda_last_edges.build (_edges, cuda_last_vertex_mask, _blocks);

  //-------------
  // reduce edges
  //-------------

  cuda_first_vertex_mask.reverse (_blocks);
  (*_edges).reduce (cuda_first_vertex_mask, _blocks);
}


//---------------------------------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_edge_layer_connector<T>::end_edges (CUDA_mask& cuda_last_edges_mask)
//---------------------------------------------------------------------------------------------------------------------
{
  dim3 grid_dim = (_nb_edges + _blocks - 1) / _blocks;
  CUDA_mask edge_masks (_nb_edges, true, _blocks);
  cuda_last_edges_mask.init (_nb_edges, true, _blocks);

  int blocks_2d = sqrt (_blocks);
  int size_2d = (_nb_edges + blocks_2d - 1) / blocks_2d;
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  dim3 grid_dim_2d (size_2d, size_2d);
  // cudaDeviceSynchronize();
  // clock_t start = clock ();
  //  accelerer cette partie (une fois un edge input a trouve un edge output arreter de rechercher sur les autres output
  //   for (int i=0; i<_nb_edges; i++)
  //     end_vertex<<<grid_dim,_blocks>>> (edge_masks.cuda_mask(), cuda_last_edges_mask.cuda_mask(), (*_edges).source(),
  //     (*_edges).target(), i, _nb_edges);
  end_vertex<<<grid_dim_2d, block_dim_2d>>> (edge_masks.cuda_mask (), cuda_last_edges_mask.cuda_mask (),
                                             (*_edges).source (), (*_edges).target (), _nb_edges);
  // cudaDeviceSynchronize();
  // clock_t end_clock = clock();
  // std::cout << red << "connect edges cpu time : " << (long double)(end_clock-start)/CLOCKS_PER_SEC << reset;

  //----------------
  // build 1st edges
  //----------------

  _edge_layers[0].build (_edges, edge_masks, _blocks);
  //  cudaMalloc (&_layer_edges_position[0], _edge_layers[0].nb_edges() * sizeof(int));
  //  compact_stream<int><<<grid_dim,_blocks>>> (_layer_edges_position[0], _edges_position, edge_masks.cuda_mask(),
  //  edge_masks.cuda_mask_sum(), _nb_edges);
}


//---------------------------------------------------------------------------------------------------------------------
// extract next edge
template <class T>
void CUDA_edge_layer_connector<T>::next_edges (CUDA_mask& last_edges_mask, int step)
//---------------------------------------------------------------------------------------------------------------------
{
  int blocks_2d = sqrt (_blocks);
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  int nb_previous_vertices = _edge_layers[step - 1].nb_edges ();
  int size_vtxo = (_nb_edges + blocks_2d - 1) / blocks_2d;
  int size_vtx1 = (nb_previous_vertices + blocks_2d - 1) / blocks_2d;
  dim3 grid_dim_2d_vtx2 (size_vtx1, size_vtxo);
  CUDA_mask cuda_next_vertex_mask (_nb_edges);

  // find next edges in _edges
  next_vertex<<<grid_dim_2d_vtx2, block_dim_2d>>> (cuda_next_vertex_mask.cuda_mask (), _edge_layers[step - 1].target (),
                                                   (*_edges).source (), (*_edges).target (), nb_previous_vertices,
                                                   _nb_edges);

  // build next edges
  _edge_layers[step].build (_edges, cuda_next_vertex_mask,
                            _blocks); // build the new layer of edges with a link to the global edges position


  // get edges positions in _*edges
  //  dim3 grid_dim = (_nb_edges + _blocks - 1) / _blocks;
  //  cudaMalloc (&_layer_edges_position[step], _edge_layers[step].nb_edges() * sizeof(int));
  //  compact_stream<int><<<grid_dim,_blocks>>> (_layer_edges_position[step], _edges_position,
  //  cuda_next_vertex_mask.cuda_mask(), cuda_next_vertex_mask.cuda_mask_sum(), _nb_edges); print_vector<<<1,1>>>
  //  (_layer_edges_position[step], _edge_layers[step].nb_edges());
}

/*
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
  next_vertex<<<grid_dim_2d_vtx2,block_dim_2d>>> (cuda_next_vertex_mask.cuda_mask(), cuda_prev_edges.source(),
(*_edges).target(), nb_prev_vertices, nb_vertices);

  cuda_next_edges.build (_edges, cuda_next_vertex_mask, _blocks);
}
*/

//---------------------------------------------------------------------------------------------------------------------
// build layers of edges based on layer edge target -> edge source of next layer
template <class T>
int CUDA_edge_layer_connector<T>::layers (CUDA_mask& last_edges_mask, int step)
//---------------------------------------------------------------------------------------------------------------------
{
  step++;
  // build layers from the inside to the outside of the detector

  if (step >= _max_layers) {
    //    cudaDeviceSynchronize();
    //    std::cout << red << "ERROR: increase max number of hits per track" << reset;
    //    std::cout << red << "Tags of potential cycles in tracks :" << reset;
    //    print_vector<<<1,1>>> (_edge_layers[_max_layers-1].tags(), _edge_layers[_max_layers-1].nb_edges());

    /*
        print_vector<<<1,1>>> (_edge_layers[_max_layers-1].target(), _edge_layers[_max_layers-1].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-1].source(), _edge_layers[_max_layers-1].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-1].tags(), _edge_layers[_max_layers-1].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-2].target(), _edge_layers[_max_layers-2].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-2].source(), _edge_layers[_max_layers-2].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-2].tags(), _edge_layers[_max_layers-2].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-3].target(), _edge_layers[_max_layers-3].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-3].source(), _edge_layers[_max_layers-3].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-3].tags(), _edge_layers[_max_layers-3].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-4].target(), _edge_layers[_max_layers-4].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-4].source(), _edge_layers[_max_layers-4].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-4].tags(), _edge_layers[_max_layers-4].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-5].target(), _edge_layers[_max_layers-5].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-5].source(), _edge_layers[_max_layers-5].nb_edges());
        print_vector<<<1,1>>> (_edge_layers[_max_layers-5].tags(), _edge_layers[_max_layers-5].nb_edges());
    */

    return --step;
  }

  next_edges (last_edges_mask, step);

  if (_edge_layers[step].nb_edges ())
    step = layers (last_edges_mask, step);

  return step;
}


//---------------------------------------------------------------------------------------------------------------------
// extract end vertices (first and last)
template <class T>
void CUDA_edge_layer_connector<T>::layers_duplicate_edges (CUDA_edges<T>* edge_layers, int nb_layers)
//---------------------------------------------------------------------------------------------------------------------
{
  int blocks_2d = sqrt (2 * _blocks);
  dim3 block_dim_2d (blocks_2d, blocks_2d);
  bool* duplicates;
  cudaMalloc (&duplicates, sizeof (bool));

  for (int i = 1; i < nb_layers - 1; i++) { // first layer cannot contain other layer edges (they would be in the first
                                            // layer - layer with no antecedent)
    int L1_nb_edges = edge_layers[i].nb_edges ();
    int size1 = (L1_nb_edges + blocks_2d - 1) / blocks_2d;
    CUDA_mask L1_mask (L1_nb_edges);
    dim3 grid_dim = ((L1_nb_edges + _blocks - 1) / _blocks);
    init_vector<<<grid_dim, _blocks>>> (L1_mask.cuda_mask (), false, L1_nb_edges);

    for (int j = i + 1; j < nb_layers; j++) {
      int L2_nb_edges = edge_layers[j].nb_edges ();
      int size2 = (L2_nb_edges + blocks_2d - 1) / blocks_2d;
      CUDA_mask L2_mask (L2_nb_edges);
      grid_dim = ((L2_nb_edges + _blocks - 1) / _blocks);
      init_vector<<<grid_dim, _blocks>>> (L2_mask.cuda_mask (), true, L2_nb_edges);

      dim3 grid_dim_2d (size1, size2);
      cuda_layers_duplicate_edges<<<grid_dim_2d, _blocks>>> (
          duplicates, L1_mask.cuda_mask (), L2_mask.cuda_mask (), L1_nb_edges, edge_layers[i].source (),
          edge_layers[i].target (), L2_nb_edges, edge_layers[j].source (), edge_layers[j].target ());
    }
  }
  cudaFree (duplicates);
}


//---------------------------------------------------------------------------------------
template <class T>
void CUDA_edge_layer_connector<T>::sort (CUDA_edges<T>& layer, CUDA_edges<T>& next_layer, CUDA_mask& last_edges,
                                         int layer_nb)
//---------------------------------------------------------------------------------------
{
  int layer_nb_edges = layer.nb_edges ();
  dim3 grid_dim ((layer_nb_edges + _blocks - 1) / _blocks);
  CUDA_mask edges_mask (layer_nb_edges);

  int blocks_2D = sqrt (_blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int next_layer_nb_edges = next_layer.nb_edges ();
  int size_source = (layer_nb_edges + blocks_2D - 1) / blocks_2D;
  int size_target = (next_layer_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (size_source, size_target);

  //  print_vector<<<1,1>>> (next_layer.tags(), next_layer.nb_edges());
  //  print_vector<<<1,1>>> (layer.tags(), layer.nb_edges());
  ////  untag_last_edges<<<grid_dim,_blocks>>> (last_edges.cuda_mask(), _layer_edges_position[layer_nb+1],
  /// next_layer.tags(), next_layer_nb_edges);
  //  print_vector<<<1,1>>> (next_layer.tags(), next_layer.nb_edges());

  //--------------------------------------------------------------------
  // sort in layer the edges connected to next_layer edges and new edges
  //--------------------------------------------------------------------

  // create edges mask with 0 if layer.target is not in next_layer.source (new egde) and 1 if layer.target is in
  // next_layer.source (existing edge)
  connect_edges<<<grid_dim_2D, block_dim_2D>>> (edges_mask.cuda_mask (), layer_nb_edges, layer.target (),
                                                next_layer_nb_edges, next_layer.source ());

  // create next_layer_edges from layer: separate layer edges (connected to next layer edges) and new edges
  CUDA_edges<T> next_layer_edges (&layer, edges_mask,
                                  _blocks); // next_layer_edges <-> (layer target edges == next layer source edges)

  // get edges layer tag from next_layer edges tag
  next_layer_edges.connect_edges (
      next_layer, _factor,
      _blocks); // MODIFY this part: _factor is not used and edge tag is aleatory (and so not deterministic)

  /*
    if (layer_nb+1 < _min_hits){
      std::cout << "layer # " << layer_nb << reset;
      print_vector<<<1,1>>> (layer.target(), 20);
      print_vector<<<1,1>>> (layer.source(), 20);
      print_vector<<<1,1>>> (layer.tags(), 20);
      layer.reduce (edges_mask, _blocks);
      layer.connect_edges (next_layer, _factor, _blocks);
  //    layer.sort();
      print_vector<<<1,1>>> (layer.target(), 20);
      print_vector<<<1,1>>> (layer.source(), 20);
      print_vector<<<1,1>>> (layer.tags(), 20);
      GPU_ERROR_CHECK (cudaGetLastError());
      cudaDeviceSynchronize();
    }
    else {
  */
  {
    // sort edges by tag (=> edges are ordered by track)
    thrust::device_vector<int> sorted_vector (next_layer_edges.nb_edges ()); // (next_layer_edges.nb_edges());
    thrust_sort (sorted_vector, next_layer_edges.tags (), next_layer_edges.nb_edges (), _blocks);

    /*
      int size = next_layer_edges.nb_edges();
      int *sorted_tags;
      cudaMalloc (&sorted_tags, size * sizeof(int));
      dim3 grid2 = (size + _blocks - 1) / _blocks;
      init_vector <<<grid2,_blocks>>> (sorted_tags, size);
      thrust::sort_by_key (thrust::device, next_layer_edges.tags(), next_layer_edges.tags()+size, sorted_tags);
      print_vector<<<1,1>>> (next_layer_edges.tags(), size);
      print_vector<<<1,1>>> (sorted_tags, size);
      cudaDeviceSynchronize();
      std::cout << "----------------------------" << next_layer_edges.nb_edges() << reset;
    */
    // get new edges on layer
    edges_mask.reverse (_blocks);

    // kill new edges that are not last edges
    //  filter_last_edges<<<grid_dim,_blocks>>> (edges_mask.cuda_mask(), _layer_edges_position[layer_nb],
    //  last_edges.cuda_mask(), layer_nb_edges);

    // kill new edges that are not end edges (in last_Layer)
    //  int nb_edges = (*_edges).nb_edges();
    //  dim3 grid ((nb_edges + _blocks - 1) / _blocks);
    //  print_vector<<<1,1>>> (edges_mask.cuda_mask(), nb_edges);
    // filter_last_edges<<<grid,_blocks>>> (edges_mask.cuda_mask(), last_edges.cuda_mask(), nb_edges);
    //  print_vector<<<1,1>>> (edges_mask.cuda_mask(), nb_edges);

    // kill new edges hit target part of another track
    int nb_new_edges = layer.nb_edges () - next_layer_edges.nb_edges ();
    dim3 grid = (nb_new_edges + _blocks - 1) / _blocks;
    //  print_vector<<<1,1>>> (edges_mask.cuda_mask(), edges_mask.size());

    ////  filter_existing_hits<<<grid,_blocks>>> (edges_mask.cuda_mask(), layer.source(),
    ///_layer_edges_position[layer_nb], _hits_in_tracks, nb_new_edges, next_layer_edges.nb_edges());

    // create new edges
    CUDA_edges<T> new_edges (&layer, edges_mask, _blocks);
    // std::cout << "new edges size " << new_edges.nb_edges() << std::endl;
    //   print_last_edges<<<1,1>>> (_layer_edges_position[layer_nb], last_edges.cuda_mask(), (*_edges).source(),
    //   (*_edges).target(), layer_nb_edges);

    new_edges.tag_edges (_blocks, next_layer_edges.layer_tag ());
    //  new_edges.tag_edges (_layer_edges_position[layer_nb], last_edges.cuda_mask(), _blocks,
    //  next_layer_edges.layer_tag());

    //  new_edges.tag_edges (next_layer_edges.layer_tag(), _edges_tag, _blocks);
    //    layer.merge_edges (next_layer_edges, new_edges, _blocks);
    // SET TO 0 LAST EDGES INCLUDED IN new_edges IN last_edges_mask (so they are not end edges anymore since they are a
    // last edge of a track)!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    layer.merge_edges (next_layer_edges, new_edges, thrust::raw_pointer_cast (&sorted_vector[0]),
                       _blocks); // pb with sorted_vector size ?
    GPU_ERROR_CHECK (cudaGetLastError ());
    cudaDeviceSynchronize ();
  }

  // print hits in tracks (blue)
  //  cudaDeviceSynchronize();
  //  print_hits_in_tracks<<<1,1>>> (_hits_in_tracks, (*_G).vertices());

  // print old (green) and new (red) edges with tags
  //  print_colored_vector<<<1,1>>> (layer.target(), layer.nb_edges(), next_layer_edges.nb_edges());
  //  print_colored_vector<<<1,1>>> (layer.source(), layer.nb_edges(), next_layer_edges.nb_edges());
  //  print_colored_double_vector<<<1,1>>> (layer.weight(), layer.nb_edges(), next_layer_edges.nb_edges());
  //  print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());

  //  print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());
  layer.untag_duplicate_sources (_factor, _blocks);
  //  untag_last_edges<<<grid_dim,_blocks>>> (last_edges.cuda_mask(), _layer_edges_position[layer_nb], layer.tags(),
  //  layer_nb_edges); grid = (layer.nb_edges() + _blocks - 1) / _blocks; tag_hits<<<grid,_blocks>>> (_hits_in_tracks,
  //  layer.source(), layer.target(), layer.tags(), layer_nb_edges); print_hits_in_tracks<<<1,1>>> (_hits_in_tracks,
  //  (*_G).vertices()); print_colored_vector<<<1,1>>> (layer.tags(), layer.nb_edges(), next_layer_edges.nb_edges());
  //  print_last_edges<<<1,1>>> (_layer_edges_position[layer_nb], last_edges.cuda_mask(), (*_edges).source(),
  //  (*_edges).target(), layer_nb_edges);
}

//---------------------------------------------------------------------------------------
template <class T>
void CUDA_edge_layer_connector<T>::sort_dev (CUDA_edges<T>& layer, CUDA_edges<T>& next_layer, CUDA_mask& last_edges,
                                             int layer_nb)
//---------------------------------------------------------------------------------------
{
  int layer_nb_edges = layer.nb_edges ();
  dim3 grid_dim ((layer_nb_edges + _blocks - 1) / _blocks);
  CUDA_mask edges_mask (layer_nb_edges);

  int blocks_2D = sqrt (_blocks);
  dim3 block_dim_2D (blocks_2D, blocks_2D);
  int next_layer_nb_edges = next_layer.nb_edges ();
  int size_source = (layer_nb_edges + blocks_2D - 1) / blocks_2D;
  int size_target = (next_layer_nb_edges + blocks_2D - 1) / blocks_2D;
  dim3 grid_dim_2D (size_source, size_target);

  //  print_vector<<<1,1>>> (next_layer.tags(), next_layer.nb_edges());
  //  print_vector<<<1,1>>> (layer.tags(), layer.nb_edges());
  ////  untag_last_edges<<<grid_dim,_blocks>>> (last_edges.cuda_mask(), _layer_edges_position[layer_nb+1],
  /// next_layer.tags(), next_layer_nb_edges);
  //  print_vector<<<1,1>>> (next_layer.tags(), next_layer.nb_edges());

  //--------------------------------------------------------------------
  // sort in layer the edges connected to next_layer edges and new edges
  //--------------------------------------------------------------------

  // create edges mask with 0 if layer.target is not in next_layer.source (new egde) and 1 if layer.target is in
  // next_layer.source (existing edge)
  connect_edges<<<grid_dim_2D, block_dim_2D>>> (edges_mask.cuda_mask (), layer_nb_edges, layer.target (),
                                                next_layer_nb_edges, next_layer.source ());

  // create next_layer_edges from layer: separate layer edges (connected to next layer edges) and new edges
  CUDA_edges<T> next_layer_edges (&layer, edges_mask,
                                  _blocks); // next_layer_edges <-> (layer target edges == next layer source edges)

  // get edges layer tag from next_layer edges tag
  next_layer_edges.connect_edges (
      next_layer, _factor,
      _blocks); // MODIFY this part: _factor is not used and edge tag is aleatory (and so not deterministic)

  // sort edges by tag (=> edges are ordered by track)
  thrust::device_vector<int> sorted_vector (next_layer_edges.nb_edges ()); // (next_layer_edges.nb_edges());
  thrust_sort (sorted_vector, next_layer_edges.tags (), next_layer_edges.nb_edges (), _blocks);

  //  if (layer_nb+1 < _min_hits){
  //    CUDA_edges<T> new_edges; // empty
  //    layer.merge_edges (next_layer_edges, new_edges, thrust::raw_pointer_cast (&sorted_vector[0]), _blocks); // pb
  //    with sorted_vector size ? GPU_ERROR_CHECK (cudaGetLastError()); cudaDeviceSynchronize();
  //  }
  //  else {
  // get new edges on layer
  edges_mask.reverse (_blocks);

  int nb_new_edges = layer.nb_edges () - next_layer_edges.nb_edges ();
  dim3 grid = (nb_new_edges + _blocks - 1) / _blocks;
  CUDA_edges<T> new_edges (&layer, edges_mask, _blocks);

  new_edges.tag_edges (_blocks, next_layer_edges.layer_tag ());

  // SET TO 0 LAST EDGES INCLUDED IN new_edges IN last_edges_mask (so they are not end edges anymore since they are a
  // last edge of a track)!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  layer.merge_edges (next_layer_edges, new_edges, thrust::raw_pointer_cast (&sorted_vector[0]),
                     _blocks); // pb with sorted_vector size ?
  GPU_ERROR_CHECK (cudaGetLastError ());
  cudaDeviceSynchronize ();
  //  }

  layer.untag_duplicate_sources (_factor, _blocks);
}

//---------------------------------------------------------------------------------------------------------------------
template <class T>
void CUDA_edge_layer_connector<T>::save (const std::string& filename) {
  //---------------------------------------------------------------------------------------------------------------------
  assert (_nb_layers);

  std::cout << cyan << "saving tracks in file " << filename << reset;
  (*_tracks).save (_min_hits, filename);
}
