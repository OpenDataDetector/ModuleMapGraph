/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include <time.h>
#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <common_options>
#include <parameters>
#include <CUDA_graph_creator>
#include <colors>
#include <cuda_profiler_api.h>
typedef int mytype;


//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  std::vector<std::string> args(argv, argv+argc);
	int blocks = (args.size() == 5) ? std::stoi(args.at(4)) : 512;
  CUDA_graph_creator<float> my_graph (blocks, 0, args.at(1), 10, {0.f, std::numeric_limits<float>::max()});

  hits<float> hit_pts(false, false);
  TTree_hits<float> TThits (false, false);

    hit_pts.read_csv (args.at(2), args.at(3));
    TThits = hit_pts;

  CUDA_graph_creator<float>::graph_building_stats stats;
  my_graph.build_impl(TThits, stats, false);

  return 0;
};

