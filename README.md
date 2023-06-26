#-------------------------
#to compile ModuleMapGraph
#-------------------------
* sh convertersh

#---------------------
#to run ModuleMapGraph
#---------------------
* First parameter the files run.sh
* Second run the script with the command: sh run.sh

#-----------------------------------------
#example of main.cpp file to run module map
#-----------------------------------------

/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 <br/>
 ***************************************************************/

#ifndef __time_h <br/>
#include <time.h> <br/>
#endif <br/>
<br/>
#ifndef __iostream <br/>
#include <iostream> <br/>
#endif <br/>
<br/>
#ifndef __string <br/>
#include <string> <br/>
#endif <br/>
<br/>
#ifndef __boost_program_options_hpp <br/>
#include <boost/program_options.hpp> <br/>
#endif <br/>
<br/>
#ifndef __common_options <br/>
#include <common options> <br/>
#endif <br/>
<br/>
#ifndef __graph_creator <br/>
#include <graph creator> <br/>
#endif <br/>
<br/>
#ifndef __hits <br/>
#include <hits> <br/>
#endif <br/>
<br/>
#ifndef __TTree_hits <br/>
#include <TTree hits> <br/>
#endif <br/>
<br/>
#ifndef __particles <br/>
#include <particles> <br/>
#endif <br/>
<br/>
#ifndef __TTree_particles <br/>
#include <TTree particles> <br/>
#endif <br/>
<br/>
#ifndef __colors <br/>
#include <colors> <br/>
#endif <br/>
<br/>
#ifndef __parameters <br/>
#include <parameters> <br/>
#endif <br/>
<br/>
//------------------------------- <br/>
int main (int argc, char* argv[]) <br/>
//------------------------------- <br/>
{ <br/>
  clock_t start, end; <br/>
  clock_t start_main, end_main; <br/>
<br/>
  start_main = start = clock(); <br/>
<br/>
  boost::program_options::options_description desc; <br/>
<br/>
  common_options my_common_options (desc); <br/>
<br/>
  my_common_options.add_sequencer_options (desc); <br/>
  // Options::addGeometryOptions (desc); <br/>
  //Options::addMaterialOptions (desc); <br/>
  my_common_options.add_input_options (desc); <br/>
  //  Options::addGraphCreationOptions (desc); <br/>
  my_common_options.add_output_options (desc, output_format::Root); <br/>
  my_common_options.add_graph_options<type> (desc); <br/>
<br/>
//  my_common_options.read_sequencer_config (vm) <br/>
<br/>
// detector.addOptions(desc); <br/>
<br/>
  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv); <br/>
  if (vm.empty()) return EXIT_FAILURE; <br/>
<br/>
  std::string events_path = vm["input-dir"].as<std::string>() + "/"; <br/>
<br/>
  // log all particles events filenames <br/>
  std::string log_particles_filenames = "events-particles.txt"; <br/>
  std::string cmd_particles = "ls " + events_path + "|grep event |grep particles.csv > " + log_particles_filenames; <br/>
  system (cmd_particles.c_str()); <br/>
  // open log file <br/>
  std::ifstream p_file (log_particles_filenames); <br/>
  if (p_file.fail()) throw std::invalid_argument ("Cannot open file " + log_particles_filenames); <br/>
<br/>
  // log all hits events filenames <br/>
  std::string log_hits_filenames = "events-hits.txt"; <br/>
  std::string cmd_hits = "ls " + events_path + "|grep event |grep hits.csv > " + log_hits_filenames; <br/>
  system (cmd_hits.c_str()); <br/>
  // open log file  <br/>
  std::ifstream h_file (log_hits_filenames); <br/>
  if (h_file.fail()) throw std::invalid_argument ("Cannot open file " + log_hits_filenames); <br/>
<br/>
  //---------------------------------------------------- <br/>
  // parallel computation on events OR loop on filenames <br/>
  //---------------------------------------------------- <br/>
  std::string particles_filename, hits_filename; <br/>
  p_file >> particles_filename; <br/>
  h_file >> hits_filename; <br/>
<br/>
  // do this 2 lines by master thread <br/>
  p_file.close(); <br/>
  h_file.close(); <br/>
<br/>
  ////////////////////// <br/>
  // build Module Map // <br/>
  ////////////////////// <br/>
<br/>
  start = clock(); <br/>
  std::string root_particles_filenames = "root-events-particles.txt"; <br/>
  std::string cmd_root_particles = "ls " + events_path + "|grep event |grep particles.root > " + root_particles_filenames; <br/>
  system (cmd_root_particles.c_str()); <br/>
  std::string root_hits_filenames = "root-events-hits.txt"; <br/>
  std::string cmd_root_hits = "ls " + events_path + "|grep event |grep hits.root > " + root_hits_filenames; <br/>
  system (cmd_root_hits.c_str()); <br/>
  module_map_triplet<type,type2> my_module_map (vm, events_path, root_hits_filenames, root_particles_filenames); <br/>
  my_module_map.save_TTree ("MM.root"); <br/>
  module_map_triplet<type,type2> charline_module_map; <br/>
  charline_module_map.read_TTree ("../ACTS/test/MMTriplet_3hits_ptCut300MeV_events_woutOverlapSP_particleInfo.root"); <br/>
  if (my_module_map == charline_module_map) std::cout << green << "Module Map Build OK" << reset; <br/>
  else std::cout << red << "Module Map Build FAILED" << reset; <br/>
//  module_map_creator<type,type2> my_module_map (vm); <br/>
//  my_module_map.build("events/event000000421-hits.root", "events/event000000421-particles.root"); <br/>
//  module_map_triplet<type,type2> my_module_map (vm, "events/event000000421-hits.root", "events/event000000421-particles.root"); <br/>
  end = clock(); <br/>
  std::cout << "module map build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl; <br/>
  int time = (long double)(end-start)/CLOCKS_PER_SEC; <br/>
  int min = time / 60; <br/>
  int sec = time - 60 * min; <br/>
  std::cout << green << "module map build cpu time : " << min << "'" << sec << "\"" << reset; <br/>
<br/>
  return argc; <br/>
}; <br/>
<br/>
<br/>

#----------------------------------------------------
#example of main.cpp file to run graph reconstruction
#----------------------------------------------------

/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT) <br/>
 <br/>
 ***************************************************************/
<br/>
#ifndef __time_h <br/>
#include <time.h> <br/>
#endif <br/>
<br/>
#ifndef __iostream <br/>
#include <iostream> <br/>
#endif <br/>
<br/>
#ifndef __string <br/>
#include <string> <br/>
#endif <br/>
<br/>
#ifndef __boost_program_options_hpp <br/>
#include <boost/program_options.hpp> <br/>
#endif <br/>
<br/>
#ifndef __common_options <br/>
#include <common options> <br/>
#endif <br/>
<br/>
#ifndef __graph_creator <br/>
#include <graph creator> <br/>
#endif <br/>
<br/>
#ifndef __hits <br/>
#include <hits> <br/>
#endif <br/>
<br/>
#ifndef __TTree_hits <br/>
#include <TTree hits> <br/>
#endif <br/>
<br/>
#ifndef __particles <br/>
#include <particles> <br/>
#endif <br/>
<br/>
#ifndef __TTree_particles <br/>
#include <TTree particles> <br/>
#endif <br/>
<br/>
#ifndef __colors <br/>
#include <colors> <br/>
#endif <br/>
<br/>
#ifndef __parameters <br/>
#include <parameters> <br/>
#endif <br/>
<br/>
//------------------------------- <br/>
int main (int argc, char* argv[]) <br/>
//------------------------------- <br/>
{<br/>
  clock_t start, end; <br/>
  clock_t start_main, end_main; <br/>
<br/>
  start_main = start = clock(); <br/>
<br/>
  boost::program_options::options_description desc; <br/>
<br/>
  common_options my_common_options (desc); <br/>
<br/>
  my_common_options.add_sequencer_options (desc); <br/>
  // Options::addGeometryOptions (desc); <br/>
  //Options::addMaterialOptions (desc); <br/>
  my_common_options.add_input_options (desc); <br/>
  //  Options::addGraphCreationOptions (desc); <br/>
  my_common_options.add_output_options (desc, output_format::Root); <br/>
  my_common_options.add_graph_options<type> (desc); <br/>
<br/>
//  my_common_options.read_sequencer_config (vm) <br/>
<br/>
// detector.addOptions(desc); <br/>
<br/>
  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv); <br/>
  if (vm.empty()) return EXIT_FAILURE; <br/>
<br/>
  std::string events_path = vm["input-dir"].as<std::string>() + "/"; <br/>
<br/>
  // log all particles events filenames <br/>
  std::string log_particles_filenames = "events-particles.txt"; <br/>
  std::string cmd_particles = "ls " + events_path + "|grep event |grep particles.csv > " + log_particles_filenames; <br/>
  system (cmd_particles.c_str()); <br/>
  // open log file <br/>
  std::ifstream p_file (log_particles_filenames); <br/>
  if (p_file.fail()) throw std::invalid_argument ("Cannot open file " + log_particles_filenames); <br/>
<br/>
  // log all hits events filenames <br/>
  std::string log_hits_filenames = "events-hits.txt"; <br/>
  std::string cmd_hits = "ls " + events_path + "|grep event |grep hits.csv > " + log_hits_filenames; <br/>
  system (cmd_hits.c_str()); <br/>
  // open log file  <br/>
  std::ifstream h_file (log_hits_filenames); <br/>
  if (h_file.fail()) throw std::invalid_argument ("Cannot open file " + log_hits_filenames); <br/>
<br/>
  //---------------------------------------------------- <br/>
  // parallel computation on events OR loop on filenames <br/>
  //---------------------------------------------------- <br/>
  std::string particles_filename, hits_filename; <br/>
  p_file >> particles_filename; <br/>
  h_file >> hits_filename; <br/>
<br/>
  // do this 2 lines by master thread <br/>
  p_file.close(); <br/>
  h_file.close(); <br/>
<br/>
  ///////////////// <br/>
  // build graph // <br/>
  ///////////////// <br/>
<br/>
  start = clock(); <br/>
  graph_creator<type,type2> my_graph (vm); <br/>
////  my_graph.build ("events/event000000421-hits.root", "events/event000000421-particles.root"); <br/>
  //////////////////////////////////////////////////////////// my_graph.build (events_path+hits_filename, events_path+particles_filename); <br/>
  end = clock(); <br/>
  std::cout << "graph build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl; <br/>
  std::cout << "end read file" << std::endl; <br/>
  time = (long double)(end-start)/CLOCKS_PER_SEC; <br/>
  min = time / 60; <br/>
  sec = time - 60 * min; <br/>
  std::cout << green << "graph build cpu time : " << min << "'" << sec << "\"" << reset; <br/>
<br/>
  //hits_filename = "event000000421-hits.csv"; <br/>
  //particles_filename = "event000000421-particles.csv"; <br/>
  hits_filename = "event000000018-hits.csv"; <br/>
  particles_filename = "event000000018-particles.csv"; <br/>
<br/>
  return argc; <br/>
}; <br/>

