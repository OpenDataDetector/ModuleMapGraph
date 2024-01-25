/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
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
    std::vector<bool>* _modules_to_edges;
    std::vector<int> *_hits_to_vertices;

  public:
    graph (int, int);
    ~graph ();

    void add_vertices (int, int, int);
//    void add_node_graph_true (vertex_type<T>, const hit<T>&);
//    void add_edge (const vertex_type<T>&, const vertex_type<T>&, const edge<T>&);
//    inline int nb_edges () {return boost::num_edges(G);}
    inline int nb_vertices () { return _nb_vertices;}
//    inline std::pair<edge_type<T>, bool> get_edge (vertex_type<T>& v1, vertex_type<T>& v2) {return boost::edge (v1, v2, G);}

    inline int vertex (int SP) const {return (*_vertices)[SP];}
    void add_edges (int, const std::vector<int>&, const std::vector<int>&);
    inline const std::vector<int>& get_module1_SP (int i) {return _module1_SP[i];}
    inline const std::vector<int>& get_module2_SP (int i) {return _module2_SP[i];}
//    void save (const std::string&, const std::string&, const bool&);
//    void save_npz (const std::string&, const std::string&, const bool&);
//    void save_pyg (const std::string&, const std::string&, const bool&);
};
