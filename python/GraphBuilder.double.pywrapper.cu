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
  CUDA_graph_creator<data_type1,data_type2> *_graph;
  CUDA_nodes<data_type1> _cuda_nodes;
  CUDA_edges<data_type1> _cuda_edges;
  nodes<data_type1> _nodes;
  edges<data_type1> _edges;


//----------------------------------------
void GraphBuilder (int argc, char* argv[])
//----------------------------------------
{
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

//  _graph = new CUDA_graph_creator<data_type1,data_type2> (vm);
//  _nb_events = (*_graph).nb_events();
//  std::cout << yellow << "nb events = " << _nb_events << reset;
}


//----------------
void Destructor ()
//----------------
{
  if (_nb_events) {
    std::cout << "call destructor" << std::endl;
    delete _graph;
  }
}


//-------------
int nb_nodes ()
//-------------
{
  return _cuda_nodes.nb_nodes();
}


//-------------
int nb_edges ()
//-------------
{
  return _cuda_edges.nb_edges();
}


//---------------------------------------------------------------------------------------------------------------------
void build (char* event_ID, uint64_t* hitID, uint64_t* moduleID, data_type1 *x, data_type1 *y, data_type1 *z, int size)
//---------------------------------------------------------------------------------------------------------------------
{
  std::string eventID {event_ID};
  _cuda_nodes.kill();
  _cuda_edges.kill();
  _nb_events++;
  (*_graph).build (_cuda_nodes, _cuda_edges, eventID, hitID, moduleID, x, y, z, size);
  _cuda_nodes.DeviceToHost (_nodes);
  _cuda_edges.DeviceToHost (_edges);
  std::cout << "***** nb nodes = " << _cuda_nodes.nb_nodes() << std::endl;
  std::cout << "***** nb edge = " << _cuda_edges.nb_edges() << std::endl;
}


//----------------------
void build_all_events ()
//----------------------
{
  for (int i=0; i<(*_graph).nb_events(); i++) {
    std::cout << "build event # " << i << std::endl;
    _cuda_nodes.kill();
    _cuda_edges.kill();
    (*_graph).build (_cuda_nodes, _cuda_edges, i);
    _cuda_nodes.DeviceToHost (_nodes);
    _cuda_edges.DeviceToHost (_edges);
  }
}


//--------------
data_type1* R ()
//--------------
{
  assert (_nb_events);
  return _cuda_nodes.cuda_R();
}


/*
//-----------------------
at::Tensor R (int event)
//-----------------------
{
  assert (event >=0 && event < _nb_events);

  auto dims = torch::IntArrayRef{_cuda_nodes[event].nb_nodes()};
  auto gpu_tensor = torch::from_blob (_cuda_nodes[event].cuda_R(), dims, torch::TensorOptions().device(torch::kCUDA));

  return gpu_tensor;
}
*/


// copy R GPU->CPU and sent it to python wrapper (temporary function / directly copy the pointer to GPU card)
//------------------------------
void hitID_cpu (uint64_t* hitID)
//------------------------------
{
  hitID = _nodes.hitID().data();
}


//------------------------
void R_cpu (data_type1* R)
//------------------------
{
  assert (_nb_events);
  int nb_nodes = _cuda_nodes.nb_nodes();
  cudaMemcpy (R, _cuda_nodes.cuda_R(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//------------------------
void z_cpu (data_type1* z)
//------------------------
{
  assert (_nb_events);
  int nb_nodes = _cuda_nodes.nb_nodes();
  cudaMemcpy (z, _cuda_nodes.cuda_z(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//----------------------------
void eta_cpu (data_type1* eta)
//----------------------------
{
  assert (_nb_events);
  int nb_nodes = _cuda_nodes.nb_nodes();
  cudaMemcpy (eta, _cuda_nodes.cuda_eta(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//----------------------------
void phi_cpu (data_type1* phi)
//----------------------------
{
  assert (_nb_events);
  int nb_nodes = _cuda_nodes.nb_nodes();
  cudaMemcpy (phi, _cuda_nodes.cuda_phi(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------------
void edge_source_cpu (int* source)
//--------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (source, _cuda_edges.source(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------------------
void ACORN_edge_source_cpu (int* source)
//--------------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (source, _cuda_edges.ACORN_source(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------------
void edge_target_cpu (int* target)
//--------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (target, _cuda_edges.target(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------------------
void ACORN_edge_target_cpu (int* target)
//--------------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (target, _cuda_edges.ACORN_target(), nb_edges * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------
void dR_cpu (data_type1* dR)
//--------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (dR, _cuda_edges.dR(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------
void dz_cpu (data_type1* dz)
//--------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (dz, _cuda_edges.dz(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//------------------------------
void deta_cpu (data_type1* deta)
//------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (deta, _cuda_edges.deta(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//------------------------------
void dphi_cpu (data_type1* dphi)
//------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (dphi, _cuda_edges.dphi(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//----------------------------------------
void phi_slope_cpu (data_type1* phi_slope)
//----------------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (phi_slope, _cuda_edges.phi_slope(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//--------------------------------------------
void r_phi_slope_cpu (data_type1* r_phi_slope)
//--------------------------------------------
{
  assert (_nb_events);
  int nb_edges = _cuda_edges.nb_edges();
  cudaMemcpy (r_phi_slope, _cuda_edges.r_phi_slope(), nb_edges * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//-----------------------------
void save (std::string eventID)
//-----------------------------
{
  assert (_nb_events);
  (*_graph).save (_cuda_nodes, _cuda_edges, eventID);
}

}