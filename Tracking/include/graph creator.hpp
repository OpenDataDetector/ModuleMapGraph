#ifndef __graph_creator_hpp
#define __graph_creator_hpp

#ifndef __string
#include <string>
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __TFile_h
#include <TFile.h>
#endif

#ifndef __TTree_h
//#include <TTree.h>
#endif

#ifndef __boost_program_options_hpp
#include <boost/program_options.hpp>
#endif

#ifndef __module_map_triplet_hpp
#include "module map triplet.hpp"
#endif

//#include "Acts/Utilities/Logger.hpp"
// #include "ModuleMapCreatorWriter.hpp"
// #include "GraphCreatorWriter.hpp"
// #include "ActsExamples/Utilities/OptionsFwd.hpp"

/// Add GraphCreation options.
///
/// @param desc The options description to add options to

using namespace std;

class graph_creator
{
  private:
    string input_dir, output_dir, module_map_dir;
    bool true_graph, save_graph;
    float min_pt;
    long unsigned int min_N_hits;
    bool phi_slice;
    float phi_slice_cut1;
    float phi_slice_cut2;
    bool eta_region;
    float eta_cut1;
    float eta_cut2;

    TFile* m_mmFile;
    module_map_triplet m_modMap; // pointer ??????


  public:
    graph_creator ( boost::program_options::variables_map&);
    ~graph_creator () {}
};


/// Read GraphCreation options to create the algorithm config.
///
/// @param variables The variables to read from
/*
ModuleMapCreatorWriter::Config readModuleMapWriterConfig(
    const Variables& variables);

GraphCreatorWriter::Config readGraphCreatorConfig(
    const Variables& variables);
*/

#endif