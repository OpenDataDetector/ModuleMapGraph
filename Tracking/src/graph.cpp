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

//----------------------------------------------------------------------------------------------------------------------------------
template <class T>
void graph<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, const T& deta, const T& dphi, const T& dr, const T& dz)
//void graph<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, const edge_type<T>& edge) ????
//----------------------------------------------------------------------------------------------------------------------------------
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

//------------------------------------------------------------------------------
template <class T>
void graph<T>::save (const std::string& event_id, const std::string& output_dir)
//------------------------------------------------------------------------------
{
  boost::dynamic_properties dp (boost::ignore_other_properties);

  //edge
  dp.property ("dEta", boost::get (&edge<T>::_dEta, G));
  dp.property ("dPhi", boost::get (&edge<T>::_dPhi, G));
  dp.property ("dr", boost::get (&edge<T>::_dr, G));
  dp.property ("dz", boost::get (&edge<T>::_dz, G));

  //node
  dp.property ("r", boost::get (&vertex<T>::_r, G));
  dp.property ("phi", boost::get (&vertex<T>::_phi, G));
  dp.property ("z", boost::get (&vertex<T>::_z, G));
  dp.property ("hit_id", boost::get (&vertex<T>::_hit_id, G));

  std::string filename="/event" + event_id + "_INPUT.txt";
  std::string path_SaveGraphs = output_dir + filename;
  std::fstream outGraph (path_SaveGraphs.c_str(), std::ios::out);
  boost::write_graphml (outGraph, G, dp, true);
  outGraph.close();
}
