/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type graph creator
#endif

#include <string>
#include <iostream>
#include <filesystem>
#include <boost/program_options.hpp>
#include <boost/regex.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <module map triplet>
#include <hits>
#include <TTree hits>
#include <TTree particles>
#include <hits infos>
#include <graph>
#include <graph true>

//#include "Acts/Utilities/Logger.hpp"
// #include "ModuleMapCreatorWriter.hpp"
// #include "GraphCreatorWriter.hpp"
// #include "ActsExamples/Utilities/OptionsFwd.hpp"

/// Add GraphCreation options.
///
/// @param desc The options description to add options to

// cf GraphCreationUtil.hpp

//typedef boost::graph_traits<graphdef>::vertex_descriptor vertex;
//typedef boost::graph_traits<graphdef>::edge_descriptor edge;
typedef boost::unordered_map<uint64_t,int> mapB;

struct m_Links{
  int location;
//      edge<T>* edgeInfo;
  float deta;
  float dphi;
};


//=============================================
template <class T, class U> class graph_creator
//=============================================
{
  private:
    std::string event_id;
    std::string input_dir, output_dir, module_map_dir;
    bool true_graph, save_graph;
    T min_pt;
    long unsigned int min_N_hits;
    bool _phi_slice;
    T _phi_slice_cut1;
    T _phi_slice_cut2;
    bool _eta_region;
    T _eta_cut1;
    T _eta_cut2;

    module_map_triplet<T,U> _module_map_triplet; // pointer ??????


  public:
    graph_creator (boost::program_options::variables_map&, const std::string&, const std::string&, const std::string&);
    ~graph_creator () {}

    void build (std::string, std::string);
};
