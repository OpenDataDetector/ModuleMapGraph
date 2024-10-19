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

    bool read_events (CUDA_TTree_hits<T>&, int, std::ifstream&);

  public:
    struct statistics_t {
      clock_t start, end;
      clock_t start_main, end_main;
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

      int nb_doublet_edges{};
    };

    struct input_hit_data_t {
      std::size_t nb_graph_hits{};
      int *cuda_hit_indices = nullptr;
      std::size_t *cuda_hit_id = nullptr;
      T *cuda_x = nullptr;
      T *cuda_y = nullptr;
      T *cuda_z = nullptr;
      T *cuda_R = nullptr;
      T *cuda_eta = nullptr;
      T *cuda_phi = nullptr;
    };

    struct output_hit_data_t {
      std::size_t nb_graph_hits{};
      std::size_t *cuda_graph_hitsID = nullptr;
      T *cuda_graph_R = nullptr;
      T *cuda_graph_z = nullptr;
      T *cuda_graph_phi = nullptr;
      T *cuda_graph_eta = nullptr;
      T *cuda_graph_phi_slope = nullptr;
      T *cuda_graph_r_phi_slope = nullptr;
    };

    struct edge_data_t {
      std::size_t nb_graph_edges{};
      int *cuda_graph_M1_hits = nullptr;
      int *cuda_graph_M2_hits = nullptr;
      T *cuda_graph_dR = nullptr;
      T *cuda_graph_dz = nullptr;
      T *cuda_graph_deta = nullptr;
      T *cuda_graph_dphi = nullptr;
      T *cuda_graph_r_phi_slope = nullptr;
      T *cuda_graph_phi_slope = nullptr;
    };

    CUDA_graph_creator (boost::program_options::variables_map&);
    ~CUDA_graph_creator () {}

    CUDA_graph_creator (int blocks, int device, const std::string &module_map_dir,
                        std::size_t min_N_hits, std::pair<T,T> pt_cut,
                        std::optional<std::pair<T,T>> phi_slice = std::nullopt,
                        std::optional<std::pair<T,T>> eta_cut = std::nullopt, bool extra_features = false, bool strip_hit_pair = false,
                        std::string input_strip_modules = "");

    void build (CUDA_TTree_hits<T>&, int);

    std::pair<edge_data_t, output_hit_data_t> build_implementation(input_hit_data_t node_data, statistics_t &stats);

    void save_csv (std::string = "");

    const CUDA_module_map_doublet<T> &get_module_map_doublet() const { return _cuda_module_map_doublet; }
    const CUDA_module_map_triplet<T> &get_module_map_triplet() const { return _cuda_module_map_triplet; }
};
