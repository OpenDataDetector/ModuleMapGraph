/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include <utility>
#include <cstdio>
#include <time.h>
#include <iostream>
#include <string>
//#include <Python.h>
//#include <torch/torch.h>
#include <boost/program_options.hpp>
#include <MMG/common_options>
#include <MMG/parameters>
#include <MMG/colors>
#include <MMG/CUDA_graph>
#include <MMG/CUDA_edge_layer_connector>

#include <typeinfo>

extern "C" {
  bool _graph = false;
  bool _new_event = false;
  int _blocks;
  int _nb_events = 0;
  CUDA_edge_layer_connector<data_type1> *_WT(nullptr);
  CUDA_graph<data_type1> *_G(nullptr);
  data_type1 _weights_cut;
  int _min_hits;
  int _max_hits_per_track;
  std::vector<int> _nb_hits, _hits;
  std::string _output_dir, _tracks_filename;

//---------------------------------------------------------------------------------------------------------------------
void EdgeLayerConnector (int argc, char* argv[]){
//---------------------------------------------------------------------------------------------------------------------
  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_hardware_options (desc);
  my_common_options.add_sequencer_options (desc);
  // Options::addGeometryOptions (desc);
  //Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
  //  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc);
  my_common_options.add_graph_options<data_type1> (desc);
  my_common_options.add_edge_layer_connector_options<data_type1> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  //if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  std::cout << red << "---------------------------" << reset;
  std::cout << red << "Edge Layer Connector on GPU" << reset;
  std::cout << red << "---------------------------" << reset;

  int device = vm["gpu-core"].as<int>();
  _weights_cut = vm["edge-layer-connector-weights-cut"].as<data_type1>();
  _min_hits = vm["edge-layer-connector-min-hits"].as<int>();
  _max_hits_per_track = vm["max-hits-per-track"].as<int>();
  _blocks = vm["gpu-nb-blocks"].as<int>();
  _output_dir = vm["output-dir"].as<std::string>();

  cudaDeviceReset();
  cudaSetDevice(device);

  // warm up GPU card
  cudaDeviceSynchronize();
  clock_t start_null = clock();
  cudaDeviceSynchronize();
  null_kernel<<<1,1>>> ();
  cudaDeviceSynchronize();
  clock_t end_null = clock();
  std::cout << red << "init card cpu time : " << (long double)(end_null-start_null)/CLOCKS_PER_SEC << reset;
}

//---------------------------------------------------------------------------------------------------------------------
void read_graph (char *files[]){
//---------------------------------------------------------------------------------------------------------------------
  assert (!_graph);
//  std::cout << "event dir = " << events_dir << std::endl;
  std::string events_dir = files[0];
  std::cout << "event dir = " << events_dir << std::endl;
  std::string vertices_filename = files[1];
  std::cout << "vertices filename = " << vertices_filename << std::endl;
  std::string edges_filename = files[2];
  std::cout << "edges filename = " << edges_filename << std::endl;
  _tracks_filename = _output_dir + "/tracks-" + edges_filename;
  _G = new CUDA_graph<data_type1> (events_dir, vertices_filename, edges_filename);
  _graph = true;
}

//---------------------------------------------------------------------------------------------------------------------
void build_graph (int *vertices, int nb_vertices,
                  int *edges_source, int *edges_target, data_type1 *edges_weight, int nb_edges){
//---------------------------------------------------------------------------------------------------------------------
  assert (!_graph);
  _G = new CUDA_graph<data_type1> (vertices, nb_vertices, edges_source, edges_target, edges_weight, nb_edges);
  _graph = true;
}

//---------------------------------------------------------------------------------------------------------------------
void build_tracks (){
//---------------------------------------------------------------------------------------------------------------------
  assert (!_new_event);
  _new_event = true;

  cudaDeviceSynchronize();
  std::chrono::system_clock::time_point start_time = std::chrono::system_clock::now();
  cudaDeviceSynchronize();

  _WT = new CUDA_edge_layer_connector<data_type1> (_G, _weights_cut, _min_hits, _blocks, _max_hits_per_track);
  (*_WT).build_tracks ();

  cudaDeviceSynchronize();
  std::chrono::system_clock::time_point end_time = std::chrono::system_clock::now();
  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());

  // get memory info
  size_t free_memory, total_memory;
  cudaMemGetInfo (&free_memory, &total_memory);

  std::ofstream outfile;
  outfile.open("excel-edge-layer-connector-data.txt", std::ios_base::app);

  outfile << std::chrono::duration_cast<std::chrono::microseconds>(end_time - start_time).count()*0.001 << ","
          << (total_memory - free_memory)/pow(1024,2) << ","
          << _WT->cuda_tracks()->nb_tracks()
          << std::endl;
  outfile.close();

  cudaDeviceSynchronize();
}

//---------------------------------------------------------------------------------------------------------------------
void filter (){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  _WT->filter ();
}

//---------------------------------------------------------------------------------------------------------------------
void Destructor (){
//---------------------------------------------------------------------------------------------------------------------
  cudaDeviceSynchronize();
  if (_graph){
    delete _G;
    _graph = false;
    _G = nullptr;
  }
  if (_new_event){
    (*_WT).free();
//    delete _WT;
    _new_event = false;
    _WT = nullptr;
  }
  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());
}

//---------------------------------------------------------------------------------------------------------------------
int nb_tracks (){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  return _WT->cuda_tracks()->nb_tracks();
}

//---------------------------------------------------------------------------------------------------------------------
int max_hits_per_track (){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  return _WT->cuda_tracks()->max_hits_per_track();
}

//---------------------------------------------------------------------------------------------------------------------
void send_tracks_to_CPU (){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  int nb_tracks = _WT->cuda_tracks()->nb_tracks();
  int max_hits_per_track = _WT->cuda_tracks()->max_hits_per_track();
  int tracks_size = _WT->cuda_tracks()->size();

  _nb_hits.reserve (nb_tracks);
  _hits.reserve (tracks_size);
  cudaMemcpyAsync (_nb_hits.data(), _WT->cuda_tracks()->nb_hits(), nb_tracks * sizeof(int), cudaMemcpyDeviceToHost);
}

//---------------------------------------------------------------------------------------------------------------------
void nb_hits_per_track (int* n_hits){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  int nb_tracks = _WT->cuda_tracks()->nb_tracks();
  cudaMemcpyAsync (n_hits, _WT->cuda_tracks()->nb_hits(), nb_tracks * sizeof(int), cudaMemcpyDeviceToHost);
}

//---------------------------------------------------------------------------------------------------------------------
void tracks (int* hits){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  int tracks_size = _WT->cuda_tracks()->size();
  cudaMemcpyAsync (hits, _WT->cuda_tracks()->hits(), tracks_size * sizeof(int), cudaMemcpyDeviceToHost);
}

//---------------------------------------------------------------------------------------------------------------------
void save (){
//---------------------------------------------------------------------------------------------------------------------
  assert (_new_event);
  (*_WT).save(_tracks_filename);
}

}
