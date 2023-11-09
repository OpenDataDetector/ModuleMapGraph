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
#include <module_map_triplet>
#include <hits>
#include <TTree_hits>
#include <TTree_particles>
#include <hits_infos>
#include <graph>
#include <graph_true>
#include <strip_hit_pair>
#include <strip_module_DB>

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
    std::string _events_dir, _output_dir, _module_map_dir;
    bool _true_graph, _save_graph_graphml, _save_graph_npz, _save_graph_pyg;
    bool _strip_hit_pair, _extra_features;
    T _min_pt;
    long unsigned int _min_N_hits;
    bool _phi_slice;
    T _phi_slice_cut1;
    T _phi_slice_cut2;
    bool _eta_region;
    T _eta_cut1;
    T _eta_cut2;
//    strip_module_DB<data_type2> _strip_module_DB;;
    strip_module_DB<T> _strip_module_DB;

    module_map_triplet<T,U> _module_map_triplet; // pointer ??????


  public:
    graph_creator (boost::program_options::variables_map&);
    ~graph_creator () {}

    void build (std::string, std::string);
};
