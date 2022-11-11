#ifndef __time_h
#include <time.h>
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

#ifndef __common_options_hpp
#include "common options.hpp"
#endif

#ifndef __graph_creator_hpp
#include "graph creator.hpp"
#endif

#ifndef __hit_hpp
#include "hit.hpp"
#endif

using namespace std;
using namespace boost::program_options;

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
  my_common_options.add_graph_options (desc);

//  my_common_options.read_sequencer_config (vm)


// detector.addOptions(desc);

  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  // graph_creator my_graph (vm);
  
  hit hit_pt;
  hit_pt.read_csv ("events/event000000421-hits.csv");

  cout << "starting read file" << endl;
  clock_t start_csv, end_csv;
  start_csv = clock();
  particles part;
  part.read_csv ("events/event000000421-particles.csv");
  end_csv = clock();
  cout<<"csv cpu time : " << (long double)(end_csv-start_csv)/CLOCKS_PER_SEC << endl;
  cout << "end read file" << endl;

  part.save_TTree ("events/event000000421-particles.root");

  clock_t start_root, end_root;
  start_root = clock();
  particles p2;
  p2.read_TTree ("events/event000000421-particles.root");
  end_root = clock();
  cout<<"root cpu time : " << (long double)(end_root-start_root)/CLOCKS_PER_SEC << endl;

  part.save_csv ("events/event000000421-particles.light.csv");

// ACTS
  // Sequencer sequencer (Options::readSequencerConfig (vm));
  // Sequencer sequencer (my_common_options.read_sequencer_config (vm)); // parallel computing options
//  ROOT::EnableThreadSafety();.ajouter a root

  cout << "end of run"<< endl;

  return argc;
};

