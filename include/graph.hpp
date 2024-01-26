/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type graph
#endif

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/dynamic_property_map.hpp>
#include <boost/graph/graphml.hpp>
#include <boost/python/numpy.hpp>
#include <vertex>
#include <edge>
#include <Python.h>
#include <torch/torch.h>
#include <geometric_cuts>
#include <TTree_hits>
//#include <torch/script.h>

template <class T> using graph_type = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, vertex<T>, edge<T>>;
template <class T> using vertex_type = typename boost::graph_traits<graph_type<T>>::vertex_descriptor;
template <class T> using vertex_iterator = typename boost::graph_traits<graph_type<T>>::vertex_iterator;
template <class T> using edge_type = typename boost::graph_traits<graph_type<T>>::edge_descriptor;
template <class T> using edge_iterator = typename boost::graph_traits<graph_type<T>>::edge_iterator;

//============================
template <class T> class graph
//============================
{
  private:
    graph_type<T> G;
    std::vector<int>* _module1_SP, *_module2_SP;

    int _nb_vertices;
    std::vector<int> *_vertices;
    std::vector<int> *_hits_to_vertices;

    int _nb_edges;
    std::vector<bool>* _hit_pairs_to_edges;
    std::vector<T> *_dr, *_dz, *_d_eta, *_d_phi;

  public:
    graph (int, int);
    ~graph ();

    inline int nb_vertices () { return _nb_vertices;}
    void add_vertices (int, int, int);
//    void add_node_graph_true (vertex_type<T>, const hit<T>&);
//    void add_edge (const vertex_type<T>&, const vertex_type<T>&, const edge<T>&);
//    inline int nb_edges () {return boost::num_edges(G);}
    inline int vertex (int SP) const {return (*_vertices)[SP];}


    inline int nb_edges () {return _nb_edges;}
    void add_edges (int, const std::vector<int>&, const std::vector<int>&);
    void set_edge (int, int, const geometric_cuts<T>&, const T&, const T&);
    inline const std::vector<int>& get_module1_SP (int i) {return _module1_SP[i];}
    inline const std::vector<int>& get_module2_SP (int i) {return _module2_SP[i];}
//    void save (const std::string&, const std::string&, const bool&);
//    void save_npz (const std::string&, const std::string&, const bool&);
//    void save_pyg (const std::string&, const std::string&, const bool&);
};
