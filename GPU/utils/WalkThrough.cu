/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include <time.h>
#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <common_options>
#include <parameters>
#include <colors>
#include <CUDA_walkthrough>
#include <cuda_profiler_api.h>
#include <CUDA_vector_tools>
#include <CUDA_error_check>

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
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
  my_common_options.add_walkthrough_options<data_type1> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  /////////////////
  // build graph //
  /////////////////

  std::cout << red << "-------------------" << reset;
  std::cout << red << "WalkThrough on GPU" << reset;
  std::cout << red << "-------------------" << reset;

  start = clock();
  CUDA_walkthrough<data_type1> MM_graph (vm);
  end = clock();

  std::cout << "tracks reconstruction cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
  std::cout << "end read file" << std::endl;
  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "tracks reconstruction through cpu time : " << min << "'" << sec << "\"" << reset;

  // same but with arguments
  std::string event_dir, vertices_filename, edges_filename;
  event_dir = "1dump_pyg/";
  vertices_filename = "000001150-hit.csv";
  edges_filename = "000001150-edge.csv";
  CUDA_graph<data_type1> G_from_file (event_dir, vertices_filename, edges_filename);
  int nb_vertices, nb_edges;
  int *vertices, *edges_source, *edges_target;
  data_type1 *edges_weight;

  //cp data from MM_graph
 std::cout << "graph size = " << G_from_file.vertices() << reset;
 print_vector<<<1,1>>> (G_from_file.vertices_in(), 20);
  cudaDeviceSynchronize();
  nb_vertices = G_from_file.vertices();
  nb_edges = G_from_file.size();
  vertices = G_from_file.hit_id();
  edges_source = G_from_file.vertices_in();
  edges_target = G_from_file.vertices_out();
  edges_weight = G_from_file.weights();

  // create graph (from GNN scored edges)
  bool ACTS = true;
  CUDA_edges edges (nb_edges, edges_source, edges_target, edges_weight, ACTS);
  CUDA_graph G (nb_vertices, vertices, &edges);
 std::cout << "graph size = " << G.vertices() << reset;
 print_vector<<<1,1>>> (G.vertices_in(), 20);

  data_type1 weights_cut = 0.01;
  int min_hits = 4;
  int blocks = 512;

  CUDA_walkthrough WT (&G, weights_cut, min_hits, blocks);
  WT.build_tracks ();
print_vector<<<1,1>>> (WT.cuda_tracks()->hits(), 75);

  int nb_tracks = WT.cuda_tracks()->nb_tracks();
  int max_hits_per_track = WT.cuda_tracks()->max_hits_per_track();
  int tracks_size = WT.cuda_tracks()->size();
  std::vector<int> nb_hits(nb_tracks), hits(tracks_size);
  cudaMemcpy (nb_hits.data(), WT.cuda_tracks()->nb_hits(), nb_tracks * sizeof(int), cudaMemcpyDeviceToHost);
  cudaMemcpy (hits.data(), WT.cuda_tracks()->hits(), tracks_size * sizeof(int), cudaMemcpyDeviceToHost);
  cudaDeviceSynchronize();

  for (int i=0; i<75; i++)
    std::cout << hits[i] << " ";
  std::cout << std::endl;

//  print_vector<<<1,1>>> (nb_hits, 50);
//  print_vector<<<1,1>>> (hits, 200);
  for (int i=0; i<10; i++)
    if (nb_hits[i] > min_hits) {
      for (int j=0; j<nb_hits[i]; j++) {
        int indice = hits[i*max_hits_per_track+j];
        std::cout << indice << " ";
      }
      std::cout << std::endl;
    }
  cudaDeviceSynchronize();
  GPU_ERROR_CHECK (cudaGetLastError());

  return 0;
};
