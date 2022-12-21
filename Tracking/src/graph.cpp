#ifndef __graph_hpp
#include "graph.hpp"
#endif

/*
//----------------
template <class T>
graph<T>::graph ()
//----------------
{
    
}
*/

//--------------------------------------------
template <class T>
vertex_type<T> graph<T>::add_node (hit<T>* ht)
//--------------------------------------------
{
  vertex_type<T> v = boost::add_vertex (G);
  G[v].r() = R (ht->x(), ht->y()) / (T)1000;
  G[v].phi() =  Phi (ht->x(), ht->y()) / TMath::Pi();
  G[v].z() = ht->z() / (T) 1000;
  G[v].hit_id() = ht->hit_id();

  return v;
}

//----------------------------------------------------------------------------------------------------------------------------
template <class T>
void graph<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, const T& deta, const T& dphi, const T& dr, const T& dz)
//----------------------------------------------------------------------------------------------------------------------------
{
    /*
    Add an edge and its 4 features (deta, dephi, dr, dz)
    */
    edge_type<T> e; 
    bool b;
    boost::tie (e, b) = boost::add_edge (v1, v2, G);
    G[e].dEta() = deta;
    G[e].dPhi() = dphi;
    G[e].dr() = dr;
    G[e].dz() = dz;
}
