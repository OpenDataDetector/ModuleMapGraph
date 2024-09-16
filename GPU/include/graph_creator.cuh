/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type graph creator
#endif

#include <colors>
#include <string>
#include <iostream>
#include <TMath.h>
#include <filesystem>
#include <boost/program_options.hpp>
#include <boost/regex.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <module_map_triplet>
#include <CUDA_module_map_doublet>
#include <CUDA_module_map_triplet>
#include <hits>
#include <particles>
#include <TTree_hits>
#include <CUDA_TTree_hits>
#include <TTree_particles>
#include <hits_infos>
#include <graph>
#include <vertex>
#include <edge>
//#include <graph_true>
#include <strip_hit_pair>
#include <strip_module_DB>
#include <CUDA_quick_sort>
#include <CUDA_prescan>
#include <CUDA_mask>
#include <CUDA_stream_compaction>
#include <CUDA_geometric_cuts>

typedef boost::unordered_map<uint64_t,int> mapB;

//=========================================
template <class T> class CUDA_graph_creator
//=========================================
{
  private:
    // CPU data
    std::string _events_dir, _output_dir, _module_map_dir;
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

    const int _max_edges = 3000;

    // GPU data
    int _blocks;

    strip_module_DB<data_type2> _strip_module_DB;
    CUDA_module_map_doublet<T> _cuda_module_map_doublet;
    CUDA_module_map_triplet<T> _cuda_module_map_triplet;


  public:
    struct graph_building_stats {
      int nb_doublet_edges = 0, nb_graph_edges = 0, nb_graph_hits = 0;
      int total_memory = 0, free_memory = 0;
      clock_t start, end;
      clock_t start_main, end_main;
      clock_t start_cpy_host_host, end_cpy_host_host;
      clock_t start_cpy, end_cpy;
      clock_t start_alloc, end_alloc;
      clock_t start_deco, end_deco;
      clock_t start_doublets, end_doublets;
      clock_t start_sum, end_sum;
      clock_t start_reduction, end_reduction;
      clock_t start_geocuts, end_geocuts;
      clock_t start_triplets, end_triplets;
      clock_t start_free, end_free;
      clock_t start_memcpy, end_memcpy;
    };

    CUDA_graph_creator (boost::program_options::variables_map&);

    CUDA_graph_creator (int blocks, int device, const std::string &module_map_dir, std::size_t min_N_hits,
                        std::pair<T,T> pt_cut, std::optional<std::pair<T,T>> phi_slice = std::nullopt,
                        std::optional<std::pair<T,T>> eta_cut = std::nullopt, bool extra_features = false,
                        bool strip_hit_pair = false, std::string input_strip_modules = "");

    ~CUDA_graph_creator () {}

    void build (std::string, std::string);

    graph<T> build_impl (TTree_hits<T> &hits, graph_building_stats &stats, bool do_print);

    void save_csv (std::string = "");
};
