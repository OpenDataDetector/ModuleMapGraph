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

#include <time.h>
#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <common_options>
#include <tracks>
#include <colors>

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  clock_t start, end;
  clock_t start_main, end_main;

  start_main = start = clock ();

  boost::program_options::options_description desc;
  common_options my_common_options (desc);

  //  my_common_options.add_hardware_options (desc);
  //  my_common_options.add_sequencer_options (desc);
  // Options::addGeometryOptions (desc);
  // Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
  //  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc);
  //  my_common_options.add_graph_options<data_type1> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty ())
    return EXIT_FAILURE;

  /////////////////
  // build track //
  /////////////////

  start = clock ();

  std::cout << red << "------------" << reset;
  std::cout << red << "Build Tracks" << reset;
  std::cout << red << "------------" << reset;

  std::string filename = "000001150-track_particle.csv";
  std::string path = "/scratch_sas/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24_BUGGED/ttbar_uncorr/"
                     "pu200/MM_uncleaned_minmax/gnn/LATENT128_LN/dump_pyg";
  tracks my_graph;
  my_graph.read_edges_csv (path, filename);
  std::cout << my_graph;
  my_graph.build ();

  end = clock ();
  std::cout << "track build cpu time : " << (long double)(end - start) / CLOCKS_PER_SEC << std::endl;
  std::cout << "end read file" << std::endl;
  int time = (long double)(end - start) / CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "graph build cpu time : " << min << "'" << sec << "\"" << reset;

  return 0;
};
