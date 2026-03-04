/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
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
#include <MMG/module_map_triplet>
#include <MMG/colors>
#include <MMG/parameters>

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  clock_t start, end;
  clock_t start_main, end_main;

  start_main = start = clock();

  boost::program_options::options_description desc;

  common_options my_common_options (desc);

  my_common_options.add_sequencer_options (desc);
  my_common_options.add_input_options (desc);
  my_common_options.add_output_options (desc);
  my_common_options.add_module_map_options (desc);
  my_common_options.add_graph_options<data_type2> (desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  // Define kind of input : Directly Dump root file, or csv files from acorn data reading stage
  const bool from_root_dump = vm["input-dump"].as<std::string>() != "";

  std::string dump_file("");
  std::string log_path(""), log_particles_filenames(""), log_hits_filenames("");

  if(from_root_dump){
    dump_file = vm["input-dump"].as<std::string>();
    std::cout<<"Computing a module map from dump file "<<dump_file<<std::endl;
  }
  else{
    std::string events_path = vm["input-dir"].as<std::string>() + "/";
    std::cout<<"Computing a module map from csv files in "<<events_path<<std::endl;
    std::string event_filename_pattern = vm["input-filename-pattern"].as<std::string> ();
    log_path = vm["log"].as<std::string>() + "/";
    std::cout << "log = " << log_path << std::endl;
    if (log_path != "") {
      system (("mkdir -p " + log_path).c_str());
    }
    

    // log all particles events filenames
    log_particles_filenames = log_path + "events-particles.txt";
    std::string cmd_particles = "ls " + events_path + "|grep " + event_filename_pattern + " |grep particles.csv > " + log_particles_filenames;
    system (cmd_particles.c_str());
    // open log file
    std::ifstream p_file (log_particles_filenames);
    if (p_file.fail()) throw std::invalid_argument ("Cannot open file " + log_particles_filenames);
    p_file.close();

    // log all hits events filenames
    log_hits_filenames = log_path + "events-hits.txt";
    std::string cmd_hits = "ls " + events_path + "|grep " + event_filename_pattern + " |grep hits.csv > " + log_hits_filenames;
    system (cmd_hits.c_str());
    cmd_hits = "ls " + events_path + "|grep " + event_filename_pattern + " |grep truth.csv >> " + log_hits_filenames;
    system (cmd_hits.c_str());
    // open log file  
    std::ifstream h_file (log_hits_filenames);
    if (h_file.fail()) throw std::invalid_argument ("Cannot open file " + log_hits_filenames);
    h_file.close();

    // get nb of events
    std::string cmd_info = "wc -l " + log_particles_filenames + " " + log_hits_filenames + " > " + log_path + "log.info";
    system (cmd_info.c_str());
    std::ifstream info_file (log_path+"log.info");
    if (info_file.fail()) throw std::invalid_argument ("Cannot open log file log.info");
    int nb_hits, nb_particles;
    info_file >> nb_particles;
    std::cout << "nb of particles files: " << nb_particles << std::endl;
    std::string filename;
    info_file >> filename;
    info_file >> nb_hits;
    std::cout << "nb of hits files: " << nb_hits << std::endl;
    info_file.close ();
    assert (nb_hits == nb_particles);
  }


  //////////////////////
  // build Module Map //
  //////////////////////

  start = clock();
  module_map_triplet<data_type2>* my_module_map(nullptr); 
  
  if(from_root_dump){
    my_module_map = new module_map_triplet<data_type2>(vm);
  }
  else{
    my_module_map = new module_map_triplet<data_type2>(vm, log_hits_filenames, log_particles_filenames);
  }

  if (vm["save-module-map-on-disk-root"].as<bool> ())
    my_module_map->save_TTree (vm["output-module-map"].as<std::string>());

  if (vm["save-module-map-on-disk-txt"].as<bool> ())
    my_module_map->save_txt (vm["output-module-map"].as<std::string>());

  if( vm["input-module-map"].as<std::string>() != "" ) {
    module_map_triplet<data_type2> charline_module_map;
    charline_module_map.read_TTree (vm["input-module-map"].as<std::string>());
    if (*my_module_map == charline_module_map) std::cout << green << "Module Map Build OK" << reset;
    else std::cout << red << "Module Map Build FAILED" << reset;
  }

  end = clock();
  std::cout << "module map build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "module map build cpu time : " << min << "'" << sec << "\"" << reset;
  delete my_module_map;
  std::cout << "end of run"<< std::endl;

  return 0;
};
