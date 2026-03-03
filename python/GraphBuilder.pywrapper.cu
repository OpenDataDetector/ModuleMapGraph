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

#include <utility>
#include <cstdio>
#include <time.h>
#include <iostream>
#include <string>
#include <torch/torch.h>
#include <boost/program_options.hpp>
#include <MMG/common_options>
#include <MMG/parameters>
#include <MMG/nodes>
#include <MMG/edges>
#include <MMG/graph>
#include <MMG/CUDA_graph_creator>
#include <MMG/CUDA_nodes>
#include <MMG/CUDA_edges>
#include <MMG/colors>
#include <cuda_profiler_api.h>
#include <MMG/CUDA_error_check>
#include <cuda.h>
#include <cuda_runtime_api.h>
#include <torch/extension.h>

extern "C" {

  int _nb_events = 0;
  int _constructor_type = 0;
  CUDA_graph_creator<data_type1> *_graph;
  CUDA_nodes<data_type1> _cuda_nodes;
  CUDA_edges<data_type1> _cuda_edges;
  nodes<data_type1> *_nodes;
  edges<data_type1> *_edges;
  std::vector<int> *_hitID;
  std::string _output_dir;

//---------------------------------------------------------------------------------------------------------------------
int GraphBuilder (int argc, char* argv[]){
//---------------------------------------------------------------------------------------------------------------------
  _constructor_type = 1; // read files from disk to compute graph
  assert (!_nb_events);
  clock_t start, end;

  start = clock();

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

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  std::cout << red << "-------------------" << reset;
  std::cout << red << "Build Graphs on GPU" << reset;
  std::cout << red << "-------------------" << reset;

  _graph = new CUDA_graph_creator<data_type1> (vm);
  _nb_events = (*_graph).nb_events();
  _nodes = new nodes<data_type1> [_nb_events];
  _edges = new edges<data_type1> [_nb_events];
  _output_dir = vm["output-dir"].as<std::string>();

  return _nb_events;
}

//---------------------------------------------------------------------------------------------------------------------
void Graph_Builder (int argc, char* argv[], int nb_events, int device){
//---------------------------------------------------------------------------------------------------------------------
  _constructor_type = 2; // interactive transmission of the hits to function build
  assert (!_nb_events);
  clock_t start, end;

  start = clock();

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

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  assert (!vm.empty());

  /////////////////
  // build graph //
  /////////////////

  std::cout << red << "-------------------" << reset;
  std::cout << red << "Build Graphs on GPU" << reset;
  std::cout << red << "-------------------" << reset;

  _nb_events = nb_events;
  _graph = new CUDA_graph_creator<data_type1> (vm, _nb_events);
  _nodes = new nodes<data_type1> [_nb_events];
  _edges = new edges<data_type1> [_nb_events];
}

//---------------------------------------------------------------------------------------------------------------------
void Destructor (){
//---------------------------------------------------------------------------------------------------------------------
  if (_nb_events) {
    std::cout << red << "call wrapper destructor" << reset;
    delete _graph;
    delete [] _nodes;
    delete [] _edges;
    delete [] _hitID;
  }
}

//---------------------------------------------------------------------------------------------------------------------
int nb_nodes (){
//---------------------------------------------------------------------------------------------------------------------
  return _cuda_nodes.nb_nodes();
}

//---------------------------------------------------------------------------------------------------------------------
int nb_nodes_cpu (int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  return _nodes[event].nb_nodes();
}

//---------------------------------------------------------------------------------------------------------------------
int nb_edges (){
//---------------------------------------------------------------------------------------------------------------------
  return _cuda_edges.nb_edges();
}

//---------------------------------------------------------------------------------------------------------------------
int nb_edges_cpu (int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  return _edges[event].nb_edges();
}

//---------------------------------------------------------------------------------------------------------------------
void build (char* event_ID, int event, uint64_t* hitID, uint64_t* moduleID, float *x, float *y, float *z, int size){
//---------------------------------------------------------------------------------------------------------------------
  if (_constructor_type != 2) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[], int nb_events, int device) first";
    exit(0);
  }
  std::string eventID {event_ID};
  _cuda_nodes.kill();
  _cuda_edges.kill();
  (*_graph).build (_cuda_nodes, _cuda_edges, eventID, hitID, moduleID, x, y, z, size);
  _cuda_nodes.DeviceToHost (_nodes[event]);
  _cuda_edges.DeviceToHost (_edges[event]);
}

//---------------------------------------------------------------------------------------------------------------------
void build_event (int event){
//---------------------------------------------------------------------------------------------------------------------
  if (_constructor_type != 1) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[]) first";
    exit(0);
  }
  std::cout << "Building event # " << event << std::endl;
  assert (event >=0 && event < _nb_events);
  _cuda_nodes.kill();
  _cuda_edges.kill();
  (*_graph).build (_cuda_nodes, _cuda_edges, event);
  _cuda_nodes.DeviceToHost (_nodes[event]);
  _cuda_edges.DeviceToHost (_edges[event]);
}

//---------------------------------------------------------------------------------------------------------------------
void build_all_events (){
//---------------------------------------------------------------------------------------------------------------------
  if (_constructor_type != 1) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[]) first";
    exit(0);
  }
  for (int i=0; i<(*_graph).nb_events(); i++) {
    _cuda_nodes.kill();
    _cuda_edges.kill();
    (*_graph).build (_cuda_nodes, _cuda_edges, i);
    _cuda_nodes.DeviceToHost (_nodes[i]);
    _cuda_edges.DeviceToHost (_edges[i]);
  }
}

//---------------------------------------------------------------------------------------------------------------------
data_type1* R (){
//---------------------------------------------------------------------------------------------------------------------
  std::cout << "print vector" << std::endl;
  return _cuda_nodes.cuda_R();
}

//---------------------------------------------------------------------------------------------------------------------
void R_gpu (data_type1 *v){
//---------------------------------------------------------------------------------------------------------------------
  std::cout << "print vector " << std::endl;
  v = _cuda_nodes.cuda_R();
}

//---------------------------------------------------------------------------------------------------------------------
void gpu_print (data_type1* v, int size){
//---------------------------------------------------------------------------------------------------------------------
  print_vector<<<1,1>>> (v, size);
}


/*
//-----------------------
at::Tensor R (int event)
//-----------------------
{
  assert (event >=0 && event < _nb_events);

  auto dims = torch::IntArrayRef{_nodes[event].nb_nodes()};
  auto gpu_tensor = torch::from_blob (_nodes[event].cuda_R(), dims, torch::TensorOptions().device(torch::kCUDA));

  return gpu_tensor;
}
*/

// copy R GPU->CPU and sent it to python wrapper (temporary function / directly copy the pointer to GPU card)

//---------------------------------------------------------------------------------------------------------------------
void hitID_cpu (uint64_t* hitID, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  hitID = _nodes[event].hitID().data();
}

//---------------------------------------------------------------------------------------------------------------------
void R_cpu (data_type1* R, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  R = _nodes[event].R().data();
}

//---------------------------------------------------------------------------------------------------------------------
void z_cpu (data_type1* z, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  z = _nodes[event].z().data();
}

//---------------------------------------------------------------------------------------------------------------------
void eta_cpu (data_type1* eta, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  eta = _nodes[event].eta().data();
}

//---------------------------------------------------------------------------------------------------------------------
void phi_cpu (data_type1* phi, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  phi = _nodes[event].phi().data();
}

//---------------------------------------------------------------------------------------------------------------------
void edge_source_cpu (int* source, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  source = _edges[event].edge_source().data();
}

//---------------------------------------------------------------------------------------------------------------------
void edge_target_cpu (int* target, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  target = _edges[event].edge_target().data();
}

//---------------------------------------------------------------------------------------------------------------------
void dR_cpu (data_type1* dR, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  dR = _edges[event].dR().data();
}

//---------------------------------------------------------------------------------------------------------------------
void dz_cpu (data_type1* dz, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  dz = _edges[event].dz().data();
}

//---------------------------------------------------------------------------------------------------------------------
void deta_cpu (data_type1* deta, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  deta = _edges[event].deta().data();
}

//---------------------------------------------------------------------------------------------------------------------
void dphi_cpu (data_type1* dphi, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  dphi = _edges[event].dphi().data();
}

//---------------------------------------------------------------------------------------------------------------------
void phi_slope_cpu (data_type1* phi_slope, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  phi_slope = _edges[event].phi_slope().data();
}

//---------------------------------------------------------------------------------------------------------------------
void r_phi_slope_cpu (data_type1* r_phi_slope, int event){
//---------------------------------------------------------------------------------------------------------------------
  assert (event>=0 && event<_nb_events);
  r_phi_slope = _edges[event].r_phi_slope().data();
}

//---------------------------------------------------------------------------------------------------------------------
void save_csv (){
//---------------------------------------------------------------------------------------------------------------------
  for (int i=0; i<_nb_events; i++) {
    std::cout << "saving event ID " << (*_graph).eventID()[i] << std::endl;
    graph<data_type1> G (_nodes[i], _edges[i]);
    G.save_csv ((*_graph).eventID()[i], _output_dir, false);
  }
}

}