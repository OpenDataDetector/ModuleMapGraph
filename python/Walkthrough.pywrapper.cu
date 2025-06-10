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
#include <common_options>
#include <parameters>
#include <colors>
#include <CUDA_graph>
#include <CUDA_walkthrough>

extern "C" {
  bool _graph = false;
  bool _new_event = true;
  int _blocks;
  int _nb_events = 0;
  CUDA_walkthrough<data_type1> *_WT;
  CUDA_graph<data_type1> *_G;
  data_type1 _weights_cut;
  int _min_hits;

//---------------------------------------
void Walkthrough (int argc, char* argv[])
//---------------------------------------
{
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
  my_common_options.add_walkthrough_options<data_type1> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  //if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  std::cout << red << "-------------------" << reset;
  std::cout << red << "WalkThrough on GPU" << reset;
  std::cout << red << "-------------------" << reset;

  int device = vm["gpu-core"].as<int>();
  _weights_cut = vm["walkthrough-weights-cut"].as<data_type1>();
  _min_hits = vm["walkthrough-min-hits"].as<int>();
  _blocks = vm["gpu-nb-blocks"].as<int>();

  cudaDeviceReset();
  cudaSetDevice(device);
}

//-----------------------------
void read_graph (char *files[])
//-----------------------------
{
//  std::cout << "event dir = " << events_dir << std::endl;
  std::string events_dir = files[0];
  std::cout << "event dir = " << events_dir << std::endl;
  std::string vertices_filename = files[1];
  std::cout << "vertices filename = " << vertices_filename << std::endl;
  std::string edges_filename = files[2];
  std::cout << "edges filename = " << edges_filename << std::endl;
  _G = new CUDA_graph<data_type1> (events_dir, vertices_filename, edges_filename);
  _graph = true;
}

//-----------------------------------------------------------------------------------------------------------------------------
void build_graph (int *vertices, int nb_vertices, int *edges_source, int *edges_target, data_type1 *edges_weight, int nb_edges)
//-----------------------------------------------------------------------------------------------------------------------------
{
  _G = new CUDA_graph<data_type1> (vertices, nb_vertices, edges_source, edges_target, edges_weight, nb_edges);
  _graph = true;
}

//------------------------------------------------------------------------------------------------------------------------------
void build_tracks ()
//------------------------------------------------------------------------------------------------------------------------------
{
  assert (_new_event);
  _new_event = false;

  clock_t start = clock();

  _WT = new CUDA_walkthrough<data_type1> (_G, _weights_cut, _min_hits, _blocks);
  (*_WT).build_tracks ();

  clock_t end = clock();
  std::cout << "walk through cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;

  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "walk through cpu time : " << min << "'" << sec << "\"" << reset;

  size_t f, t;
  cudaMemGetInfo(&f, &t);
  std::cout << "CUDA infos: free memory " << f/pow(1024,3) << " Go / " << t/pow(1024,3) << "Go" << std::endl;

  GPU_ERROR_CHECK (cudaGetLastError());
}

//----------------
void Destructor ()
//----------------
{
  if (_graph) delete _G;
  if (!_new_event) delete _WT;
}

//--------------
int nb_tracks ()
//--------------
{
  return _WT->cuda_tracks()->nb_tracks();
}

}
