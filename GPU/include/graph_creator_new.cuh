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
#include <boost/program_options.hpp>
#include <boost/regex.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <module_map_triplet>
#include <CUDA_module_map_doublet>
#include <CUDA_module_map_triplet>
#include "event_id.cpp"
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
#include <CUDA_nodes>
#include <CUDA_error_check>

typedef boost::unordered_map<uint64_t,int> mapB;

template<typename T>
struct CUDA_hit_data {
  std::size_t size;
  T *cuda_x;
  T *cuda_y;
  T *cuda_R;
  T *cuda_phi;
  T *cuda_z;
  T *cuda_eta;
};

template<typename T>
struct CUDA_edge_data {
  std::size_t size;

  int *cuda_graph_M1_hits;
  int *cuda_graph_M2_hits;

  T *cuda_graph_dR;
  T *cuda_graph_dz;
  T *cuda_graph_deta;
  T *cuda_graph_dphi;
  T *cuda_graph_phi_slope;
  T *cuda_graph_r_phi_slope;
};

//=========================================
template <class T> class CUDA_graph_creator
//=========================================
{
  private:
    // CPU data
    std::string _events_dir, _output_dir, _module_map_dir;
    bool _true_graph, _save_graph_graphml, _save_graph_npz, _save_graph_pyg, _save_graph_csv;
    int _nb_events;
    CUDA_TTree_hits<T> *_cuda_TThits;
    bool _strip_hit_pair, _extra_features;
    T _min_pt, _max_pt;
    long unsigned int _min_N_hits;
    bool _phi_slice;
    T _phi_slice_cut1;
    T _phi_slice_cut2;
    bool _eta_region;
    T _eta_cut1;
    T _eta_cut2;

    // GPU data
    int _blocks;
    int *_cuda_nb_edges, *_cuda_edge_sum, *_cuda_module1_hits, *_cuda_module2_hits;

    // CPU and GPU data (mix objects)
    strip_module_DB<data_type2> _strip_module_DB;
    int _nb_doublets, _event_id;
    CUDA_module_map_doublet<T> _cuda_module_map_doublet;
    CUDA_module_map_triplet<T> _cuda_module_map_triplet;

    void initialize (int device);

  public:
    CUDA_graph_creator (int, int, const std::string&);
    ~CUDA_graph_creator ();

    auto &get_module_map_doublet() { return _cuda_module_map_doublet; }

    CUDA_edge_data<T> build (CUDA_hit_data<T> input_hits, int *cuda_hit_indice);
};
