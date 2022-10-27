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
#include "include/common options.hpp"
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
//  Options::addGraphCreationOptions (desc);


  cout << "hello"<< endl;

  exit(0);
  return argc;
};

