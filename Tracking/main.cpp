#ifndef __time_h
#include <time.h>
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

#ifndef __common_options
#include <common options>
#endif

#ifndef __graph_creator
#include <graph creator>
#endif

#ifndef __hits
#include <hits>
#endif

#ifndef __TTree_hits
#include <TTree hits>
#endif

#ifndef __particles
#include <particles>
#endif

#ifndef __TTree_particles
#include <TTree particles>
#endif

#include <string>
#include <numeric>
#include <string_view>
#include <list>

#include <algorithm>

#include "colors.hpp"

#define type float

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
  // Options::addGeometryOptions (desc);
  //Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
  //  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc, output_format::Root);
  my_common_options.add_graph_options<type> (desc);

//  my_common_options.read_sequencer_config (vm)


// detector.addOptions(desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  graph_creator<type> my_graph (vm);

  std::string events_path = vm["input-dir"].as<std::string>() + "/";

  // log all particles events filenames
  std::string log_particles_filenames = "events-particles.txt";
  std::string cmd_particles = "ls " + events_path + "|grep event |grep particles.csv > " + log_particles_filenames;
  system (cmd_particles.c_str());
  // open log file
  std::ifstream p_file (log_particles_filenames);
  if (p_file.fail()) throw std::invalid_argument ("Cannot open file " + log_particles_filenames);

  // log all hits events filenames
  std::string log_hits_filenames = "events-hits.txt";
  std::string cmd_hits = "ls " + events_path + "|grep event |grep hits.csv > " + log_hits_filenames;
  system (cmd_hits.c_str());
  // open log file  
  std::ifstream h_file (log_hits_filenames);
  if (h_file.fail()) throw std::invalid_argument ("Cannot open file " + log_hits_filenames);

  //----------------------------------------------------
  // parallel computation on events OR loop on filenames
  //----------------------------------------------------
  std::string particles_filename, hits_filename;
  p_file >> particles_filename;
  h_file >> hits_filename;

  // do this 2 lines by master thread
  p_file.close();
  h_file.close();

  /////////////////
  // build graph //
  /////////////////

  start = clock();
//  my_graph.build ("events/event000000421-hits.root", "events/event000000421-particles.root");
  //////////////////////////////////////////////////////////// my_graph.build (events_path+hits_filename, events_path+particles_filename);
  end = clock();
  std::cout << "graph build cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
  std::cout << "end read file" << std::endl;
  int time = (long double)(end-start)/CLOCKS_PER_SEC;
  int min = time / 60;
  int sec = time - 60 * min;
  std::cout << green << "graph build cpu time : " << min << "'" << sec << "\"" << reset;

  //////////
  // hits //
  //////////

  //------------------
  // read line by line
  //------------------
  clock_t start_csv, end_csv;
  start_csv = clock();
  hits<type> hit_pt;
  hit_pt.read_csv (events_path + hits_filename);
  end_csv = clock();
  std::cout << green << "csv hits cpu time : " << (long double)(end_csv-start_csv)/CLOCKS_PER_SEC << reset;

  std::filesystem::path file_path = "myfile.name.cs.csv"; //hits_filename;
  std::cout << file_path.extension() << std::endl;

  //--------------------
  // read the whole file
  //--------------------
  start_csv = clock();
  hits<type> hit_pt2;
  hit_pt2.read_csv_once (events_path + hits_filename);
  end_csv = clock();
  std::cout << green << "csv hits once cpu time : " << (long double)(end_csv-start_csv)/CLOCKS_PER_SEC << reset;
  assert (hit_pt == hit_pt2);

  //------------------------
  // converts hits -> TTree
  //-----------------------
  clock_t start_cast, end_cast;
  start_cast = clock ();
  TTree_hits<type> ht_root (hit_pt);
  end_cast = clock();
  std::cout << red << "cast hits -> TTree cpu time : " << (long double)(end_cast-start_cast)/CLOCKS_PER_SEC << reset;

  //-------------------------
  // save file in root format
  //-------------------------
  clock_t start_root, end_root;
  start_root = clock();
  ht_root.save ("events/event000000421-hits.root");
  end_root = clock();
  std::cout << blue << "save root cpu time : " << (long double)(end_root-start_root)/CLOCKS_PER_SEC << reset;

// convert data to array and save as root file
//  start_root = clock();
//  auto it = hit_pt2.begin();
//  hit_pt2.save_root ("events/event000000421-hits.array.root");
//  end_root = clock();
//  std::cout << blue << "save array root cpu time : " << (long double)(end_root-start_root)/CLOCKS_PER_SEC << reset;
//  hit_pt.save_TTree ("events/event000000421-hits.root");

  //-------------------
  // cast TTree to hits
  //-------------------
  start_root = clock();
  TTree_hits<type> ht2r;
  ht2r.read ("events/event000000421-hits.root");
  end_root = clock();
  start_cast = clock ();
  hits<type> ht2 = ht2r;
  end_cast = clock();
  std::cout << red << "cast TTree -> hits cpu time : " << (long double)(end_cast-start_cast)/CLOCKS_PER_SEC << reset;
  std::cout << blue << "root cpu time : " << (long double)(end_root-start_root)/CLOCKS_PER_SEC << reset;

  assert (hit_pt == ht2);

  ht2.save_csv ("events/event000000421-hits.light.csv");

//  start_csv = clock();
//  hits<type> hit_pt3;
//  hit_pt3.read_csv_once ("events/event000000421-hits.light.csv");
//  end_csv = clock();
//  cout<< green << "csv hits fast once cpu time : " << (long double)(end_csv-start_csv)/CLOCKS_PER_SEC << reset;

  ///////////////
  // particles //
  ///////////////

  //------------------
  // read line by line
  //------------------
  std::cout << "starting read file" << std::endl;
  start_csv = clock();
  particles<type> part;
  part.read_csv (events_path + particles_filename);
  end_csv = clock();
  std::cout << "csv particles cpu time : " << (long double)(end_csv-start_csv)/CLOCKS_PER_SEC << std::endl;

  //--------------------
  // read the whole file
  //--------------------
  start_csv = clock();
  particles<type> part2;
  part2.read_csv_once (events_path + particles_filename);
  end_csv = clock();
  std::cout << "csv particles once cpu time : " << (long double)(end_csv-start_csv)/CLOCKS_PER_SEC << std::endl;
  assert (part == part2);
  part2.save_csv ("events/event000000421-particles.light.csv");

  //----------------------------
  // converts particles -> TTree
  //----------------------------
  start_cast = clock ();
  TTree_particles<type> p_root (part);
  end_cast = clock();
  std::cout << red << "cast hits -> TTree cpu time : " << (long double)(end_cast-start_cast)/CLOCKS_PER_SEC << reset;

  //-------------------------
  // save file in root format
  //-------------------------
  start_root = clock();
  p_root.save ("events/event000000421-particles.root");
  end_root = clock();
  std::cout << blue << "save root cpu time : " << (long double)(end_root-start_root)/CLOCKS_PER_SEC << reset;

  //------------------------
  // cast TTree to particles
  //------------------------
  start_root = clock();
  TTree_particles<type> p2r;
  p2r.read ("events/event000000421-particles.root");
  end_root = clock();
  start_cast = clock ();
  particles<type> p2 = p2r;
  end_cast = clock();
  std::cout << red << "cast TTree -> hits cpu time : " << (long double)(end_cast-start_cast)/CLOCKS_PER_SEC << reset;
  std::cout << blue << "root cpu time : " << (long double)(end_root-start_root)/CLOCKS_PER_SEC << reset;

  assert (part == p2);

  std::cout << "end of run"<< std::endl;

  return argc;
};

