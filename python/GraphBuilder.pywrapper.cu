/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include <utility>
#include <cstdio>
#include <time.h>
#include <iostream>
#include <string>
#include <torch/torch.h>
#include <boost/program_options.hpp>
#include <common_options>
#include <parameters>
#include <CUDA_graph_creator>
#include <CUDA_nodes>
#include <CUDA_edges>
#include <colors>
#include <cuda_profiler_api.h>
#include <CUDA_error_check>
#include <cuda.h>
#include <cuda_runtime_api.h>
#include <torch/extension.h>

extern "C" {

  int _nb_events = 0;
  int _constructor_type = 0;
  CUDA_graph_creator<data_type1> *_graph;
  CUDA_nodes<data_type1> *_nodes;
  CUDA_edges<data_type1> *_edges;


//---------------------------------------
int GraphBuilder (int argc, char* argv[])
//---------------------------------------
{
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
  _nodes = new CUDA_nodes<data_type1> [_nb_events];
  _edges = new CUDA_edges<data_type1> [_nb_events];

  return _nb_events;
}


//--------------------------------------------------------------------
void Graph_Builder (int argc, char* argv[], int nb_events, int device)
//--------------------------------------------------------------------
{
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
  _graph = new CUDA_graph_creator<data_type1> (vm, _nb_events, device);
  _nodes = new CUDA_nodes<data_type1> [_nb_events];
  _edges = new CUDA_edges<data_type1> [_nb_events];
}


//----------------
void Destructor ()
//----------------
{
  if (_nb_events) {
    std::cout << "call destructor" << std::endl;
    delete _graph;
    delete [] _nodes;
    delete [] _edges;
  }
}


//----------------------
int nb_nodes (int event)
//----------------------
{
  return _nodes[event].nb_nodes();
}


//----------------------
int nb_edges (int event)
//----------------------
{
  return _edges[event].nb_edges();
}


//-----------------------------------------------------------------------------------------------------------------------
void build_torch (char* event_ID, int event, uint64_t* hitID, uint64_t* moduleID, float *x, float *y, float *z, int size)
//-----------------------------------------------------------------------------------------------------------------------
{
  if (_constructor_type != 2) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[], int nb_events, int device) first";
    exit(0);
  }
  std::string eventID {event_ID};
  (*_graph).build (_nodes, _edges, eventID, event, hitID, moduleID, x, y, z, size, 512);

//std::string eventID {event_ID};
//std::cout << "event ID = " << eventID << std::endl;
//std::cout << "event number = " << event << std::endl;
//for (int i=0; i<10; i++)
//  std::cout << hitID[i] << " ";
//std::cout << std::endl;
}


//----------------------------------------------------------------------------------------------------------------------
void build (std::string eventID, int event, uint64_t* hitID, uint64_t* moduleID, float *x, float *y, float *z, int size)
//----------------------------------------------------------------------------------------------------------------------
{
  if (_constructor_type != 2) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[], int nb_events, int device) first";
    exit(0);
  }
  (*_graph).build (_nodes, _edges, eventID, event, hitID, moduleID, x, y, z, size, 512);
}


//--------------------------
void build_event (int event)
//--------------------------
{
  if (_constructor_type != 1) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[]) first";
    exit(0);
  }
  std::cout << "Building event # " << event << std::endl;
  assert (event >=0 && event < _nb_events);
  (*_graph).build (_nodes[event], _edges[event], event);
}


//----------------------
void build_all_events ()
//----------------------
{
  if (_constructor_type != 1) {
    std::cout << "Error : you must call Graph_Builder (int argc, char* argv[]) first";
    exit(0);
  }
  for (int i=0; i<(*_graph).nb_events(); i++)
    (*_graph).build (_nodes[i], _edges[i], i);
}


//-----------------------
data_type1* R (int event)
//-----------------------
{
  assert (event>=0 && event<_nb_events);

  return _nodes[event].cuda_R();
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
//-----------------------------------------
void hitID_cpu (uint64_t* hitID, int event)
//-----------------------------------------
{
  assert (event>=0 && event<_nb_events);
 
  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (hitID, _nodes[event].cuda_hitID(), nb_nodes * sizeof(uint64_t), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-----------------------------------
void R_cpu (data_type1* R, int event)
//-----------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (R, _nodes[event].cuda_R(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-----------------------------------
void z_cpu (data_type1* z, int event)
//-----------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (z, _nodes[event].cuda_z(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//---------------------------------------
void eta_cpu (data_type1* eta, int event)
//---------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (eta, _nodes[event].cuda_eta(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//---------------------------------------
void phi_cpu (data_type1* phi, int event)
//---------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (phi, _nodes[event].cuda_phi(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-------------------------------------------
void edge_source_cpu (int* source, int event)
//-------------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (source, _edges[event].source(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-------------------------------------------
void edge_target_cpu (int* target, int event)
//-------------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (target, _edges[event].target(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-------------------------------------
void dR_cpu (data_type1* dR, int event)
//-------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (dR, _edges[event].dR(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-------------------------------------
void dz_cpu (data_type1* dz, int event)
//-------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (dz, _edges[event].dz(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-----------------------------------------
void deta_cpu (data_type1* deta, int event)
//-----------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (deta, _edges[event].deta(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-----------------------------------------
void dphi_cpu (data_type1* dphi, int event)
//-----------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (dphi, _edges[event].dphi(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//---------------------------------------------------
void phi_slope_cpu (data_type1* phi_slope, int event)
//---------------------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (phi_slope, _edges[event].phi_slope(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-------------------------------------------------------
void r_phi_slope_cpu (data_type1* r_phi_slope, int event)
//-------------------------------------------------------
{
  assert (event>=0 && event<_nb_events);

  int nb_edges = _edges[event].nb_edges();
  cudaMemcpy (r_phi_slope, _edges[event].r_phi_slope(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//----------
void save ()
//----------
{
  (*_graph).save (_nodes, _edges);
}

}