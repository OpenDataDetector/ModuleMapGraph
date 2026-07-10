/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2026 HUTH Benjamin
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
#include <MMG/common_options>
#include <MMG/hits>
#include <MMG/TTree_hits>
#include <MMG/particles>
#include <MMG/TTree_particles>
#include <MMG/TTree_colliderml>
#include <MMG/module_map_triplet>
#include <MMG/colors>
#include <MMG/parameters>

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  clock_t start, end;
  start = clock();

  boost::program_options::options_description desc;

  common_options my_common_options(desc);
  my_common_options.add_sequencer_options(desc);
  my_common_options.add_input_options(desc);
  my_common_options.add_output_options(desc);
  my_common_options.add_module_map_options(desc);
  my_common_options.add_graph_options<data_type2>(desc);

  // ColliderML-specific options
  desc.add_options()
    ("input-hits-colliderml",
     boost::program_options::value<std::string>()->default_value(""),
     "Path to a ColliderML tracker-hits Parquet shard file.")
    ("input-particles-colliderml",
     boost::program_options::value<std::string>()->default_value(""),
     "Path to a ColliderML particles Parquet shard file.")
    ("use-true-measurements",
     boost::program_options::bool_switch()->default_value(false),
     "Use true_{x,y,z} columns instead of digitized x/y/z (debug only).")
    ("dataset-split-csv",
     boost::program_options::value<std::string>()->default_value(""),
     "Path to a CSV file (columns: event_id,dataset) for dataset splitting.")
    ("dataset",
     boost::program_options::value<std::string>()->default_value("trainset"),
     "Which dataset split to use (e.g. trainset, valset, testset).")
    ("skip-long-strips",
      boost::program_options::bool_switch()->default_value(false),
      "Skip long strip layers");

  boost::program_options::variables_map vm = my_common_options.parse(desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  const std::string hits_parquet      = vm["input-hits-colliderml"].as<std::string>();
  const std::string particles_parquet = vm["input-particles-colliderml"].as<std::string>();

  if (hits_parquet.empty() || particles_parquet.empty()) {
    std::cerr << "Error: --input-hits-colliderml and --input-particles-colliderml are required.\n";
    return EXIT_FAILURE;
  }

  std::cout << "Computing a module map from ColliderML Parquet shards:" << std::endl;
  std::cout << "  hits:      " << hits_parquet      << std::endl;
  std::cout << "  particles: " << particles_parquet << std::endl;

  auto* my_module_map = new module_map_triplet<data_type2>(
      vm, hits_parquet, particles_parquet, /*colliderml_tag=*/true);

  if (vm["save-module-map-on-disk-root"].as<bool>())
    my_module_map->save_TTree(vm["output-module-map"].as<std::string>());

  if (vm["save-module-map-on-disk-txt"].as<bool>())
    my_module_map->save_txt(vm["output-module-map"].as<std::string>());

  if (vm["input-module-map"].as<std::string>() != "") {
    module_map_triplet<data_type2> ref_mm;
    ref_mm.read_TTree(vm["input-module-map"].as<std::string>());
    if (*my_module_map == ref_mm) std::cout << green << "Module Map Build OK" << reset;
    else                          std::cout << red   << "Module Map Build FAILED" << reset;
  }

  end = clock();
  int time = static_cast<int>((long double)(end - start) / CLOCKS_PER_SEC);
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "module map build cpu time: " << min << "'" << sec << "\"" << reset;

  delete my_module_map;
  return 0;
}
