/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include <utility>
#include <cstdio>
#include <time.h>
#include <iostream>
#include <string>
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

extern "C" {

  int _nb_events = 0;
  CUDA_graph_creator<data_type1> *_graph;
  CUDA_nodes<data_type1> *_nodes;
  CUDA_edges<data_type1> *_edges;


//---------------------------------------
int GraphBuilder (int argc, char* argv[])
//---------------------------------------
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
  if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  start = clock();

  std::cout << red << "-------------------" << reset;
  std::cout << red << "Build Graphs on GPU" << reset;
  std::cout << red << "-------------------" << reset;

  _graph = new CUDA_graph_creator<data_type1> (vm);
  _nb_events = (*_graph).nb_events();
  _nodes = new CUDA_nodes<data_type1> [_nb_events];
  _edges = new CUDA_edges<data_type1> [_nb_events];
//  for (int i=0; i<(*_graph).nb_events(); i++)
//    (*_graph).build (_nodes[i], i);

  end = clock();
  std::cout << "graph build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
  std::cout << "end read file" << std::endl;
  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "graph build cpu time : " << min << "'" << sec << "\"" << reset;

//  return (*_graph).nb_events();
  return _nb_events;
}


//----------------------------
void GraphBuilderDestructor ()
//----------------------------
{
  if (_nb_events) {
    std::cout << "call destructor" << std::endl;
    delete _graph;
    delete [] _nodes;
    delete [] _edges;
  }
}


//------------------------------------
int GraphBuilderBuildEvent (int event)
//------------------------------------
{
  std::cout << "Building event # " << event << std::endl;
  assert (event >=0 && event < _nb_events);
  (*_graph).build (_nodes[event], _edges[event], event);

  return _nodes[event].nb_nodes();
}


//--------------------------------
void GraphBuilderBuildAllEvents ()
//--------------------------------
{
  for (int i=0; i<(*_graph).nb_events(); i++)
    (*_graph).build (_nodes[i], _edges[i], i);
}


//------------------------------------
data_type1* GraphBuilder_R (int event)
//------------------------------------
{
  assert (event >=0 && event < _nb_events);

  return _nodes[event].cuda_R();
}


// copy R GPU->CPU and sent it to python wrapper (temporary function / directly copy the pointer to GPU card)
//------------------------------------------------------
void GraphBuilder_hitID_cpu (uint64_t* hitID, int event)
//------------------------------------------------------
{
  assert (event >=0 && event < _nb_events);
 
  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (hitID, _nodes[event].cuda_hitID(), nb_nodes * sizeof(uint64_t), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//------------------------------------------------
void GraphBuilder_R_cpu (data_type1* R, int event)
//------------------------------------------------
{
  assert (event >=0 && event < _nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (R, _nodes[event].cuda_R(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//------------------------------------------------
void GraphBuilder_z_cpu (data_type1* z, int event)
//------------------------------------------------
{
  assert (event >=0 && event < _nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (z, _nodes[event].cuda_z(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//----------------------------------------------------
void GraphBuilder_eta_cpu (data_type1* eta, int event)
//----------------------------------------------------
{
  assert (event >=0 && event < _nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (eta, _nodes[event].cuda_eta(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}


//----------------------------------------------------
void GraphBuilder_phi_cpu (data_type1* phi, int event)
//----------------------------------------------------
{
  assert (event >=0 && event < _nb_events);

  int nb_nodes = _nodes[event].nb_nodes();
  cudaMemcpy (phi, _nodes[event].cuda_phi(), nb_nodes * sizeof(data_type1), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();
}

}