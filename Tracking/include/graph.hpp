#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __graph_hpp
#define __graph_hpp

#ifndef __boost_graph_adjacency_list_hpp
#include <boost/graph/adjacency_list.hpp>
#endif

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/dynamic_property_map.hpp>
#include <boost/graph/graphml.hpp>

#ifndef __vectex
#include <vertex>
#endif

#ifndef __edge
#include <edge>
#endif

template <class T> using graph_type = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, vertex<T>, edge<T>>;
template <class T> using vertex_type = typename boost::graph_traits<graph_type<T>>::vertex_descriptor;
template <class T> using edge_type = typename boost::graph_traits<graph_type<T>>::edge_descriptor;


// class vertex ?
    struct VertexProperty {
        float r;
        float phi;
        float z;
        int hit_id;
    };

// clss edge ?
    struct EdgeProperty { 
        float dEta;
        float dPhi;
        float dr;
        float dz;
    };

//template <class T>
//using graph_type = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, vertex<T>, EdgeProperty>;

//typedef typename boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, template vertex<T>, EdgeProperty> graph_type;

//============================
template <class T> class graph
//============================
{
  protected:
    graph_type<T> G;
    edge<T> m;

  public:
    graph () {}
    ~graph () {}

    vertex_type<T> add_node (hit<T>*);
    void add_edge (const vertex_type<T>&, const vertex_type<T>&, const T&, const T&, const T&, const T&);
    inline int num_edges () {return boost::num_edges(G);}
    inline int num_vertices () { return boost::num_vertices(G);}
    inline std::pair<edge_type<T>, bool> get_edge (vertex_type<T>& v1, vertex_type<T>& v2) {return boost::edge (v1, v2, G);}
    void save (const std::string&, const std::string&);
};

#endif
