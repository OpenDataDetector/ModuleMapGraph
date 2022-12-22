#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __vertex_hpp
#define __vertex_hpp

#ifndef __boost_graph_adjacency_list_hpp
#include <boost/graph/adjacency_list.hpp>
#endif

#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/dynamic_property_map.hpp>
#include <boost/graph/graphml.hpp>

template <class T> class graph;

//=============================
template <class T> class vertex
//=============================
{
  template<class Tf> friend void graph<Tf>::save (const std::string&, const std::string&);

  protected:
    T _r;
    T _phi;
    T _z;
    int _hit_id;

  public:
    vertex () {}
    T& r () {return _r;}
    T& phi () {return _phi;}
    T& z () {return _z;}
    int& hit_id () {return _hit_id;}
};

#endif
