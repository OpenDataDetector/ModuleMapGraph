/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#pragma once

#ifndef __cplusplus
#error Must use C++ for the type graph creator
#endif

#include <colors>
#include <string>
#include <optional>
#include <iostream>
#include <filesystem>
#include <boost/program_options.hpp>
#include <boost/regex.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <module_map_triplet>
#include <hits>
#include <TTree_hits>
#include <particles>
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

//====================================
template <class T> class graph_creator
//====================================
{
  private:
    std::string _events_dir, _event_filename_pattern, _output_dir, _module_map_dir;
    bool _true_graph, _save_graph_graphml, _save_graph_npz, _save_graph_pyg, _save_graph_csv;
    bool _strip_hit_pair, _extra_features;
    T _min_pt, _max_pt;
    long unsigned int _min_N_hits;
    bool _phi_slice;
    T _phi_slice_cut1;
    T _phi_slice_cut2;
    bool _eta_region;
    T _eta_cut1;
    T _eta_cut2;
    strip_module_DB<data_type2> _strip_module_DB;

    module_map_triplet<T> _module_map_triplet;

  public:
    struct clocks_t {
      clock_t start, end;
      clock_t start_main, end_main;
      clock_t start_doublets, end_doublets;
      clock_t start_triplets, end_triplets;
    };

    graph_creator (boost::program_options::variables_map&);
    graph_creator (const std::string &module_map_dir, std::size_t _min_N_hits,
                   std::pair<T,T> pt_cut, std::optional<std::pair<T,T>> phi_slice = std::nullopt,
                   std::optional<std::pair<T,T>> eta_cut = std::nullopt, bool extra_features = false,
                   bool strip_hit_pair = false, std::string input_strip_modules = "");

    ~graph_creator () {}

    const auto &get_module_map_triplet() const { return _module_map_triplet; }

    void build (std::string, std::string);

    std::tuple<graph<T>, graph_true<T>> build_impl (TTree_hits<T> &hits,
                                                    TTree_particles<T> &particles,
                                                    const std::string &event_id,
                                                    clocks_t &clocks,
                                                    bool do_print);
};
