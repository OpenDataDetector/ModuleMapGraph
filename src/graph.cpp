/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph.hpp"

//-------------------------------------------------------------
template <class T>
vertex_type<T> graph<T>::add_node (const TTree_hits<T>& TThits)
//-------------------------------------------------------------
{
  vertex_type<T> v = boost::add_vertex (G);
  vertex<T> vt (TThits.R() * 0.001, TThits.Phi () / TMath::Pi(), TThits.z() * 0.001, TThits.hit_id());
  G[v] = vt;

  return v;
}

/*
//---------------------------------------------------------------------
template <class T>
void graph<T>::add_node_graph_true (vertex_type<T> v, const hit<T>& ht)
//---------------------------------------------------------------------
{
  v = boost::add_vertex (G);
  G[v].r() = R (ht.x(), ht.y());
  G[v].z() = ht.z();
  G[v].eta = Eta (ht.x(), ht.y(), ht.z());
  G[v].phi() =  Phi (ht.x(), ht.y());
  G[v].hit_id() = ht.hit_id();
}
*/


//----------------------------------------------------------------------------------------------------------------------------------
template <class T>
void graph<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, const edge<T>& edg) //const T& deta, const T& dphi, const T& dr, const T& dz)
//void graph<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, const edge_type<T>& edge) ????
//----------------------------------------------------------------------------------------------------------------------------------
{
  /*
    Add an edge and its 4 features (deta, dephi, dr, dz)
  */
  edge_type<T> e; 
  bool b;
  boost::tie (e, b) = boost::add_edge (v1, v2, G);

//  edge<T> edg (deta, dphi, dr, dz);
  G[e] = edg;
//    G[e].dEta() = deta;
//    G[e].dPhi() = dphi;
//    G[e].dr() = dr;
//    G[e].dz() = dz;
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

  index_map<T> index = boost::get (boost::vertex_index, G);
  edge_iterator<T> ei, ei_end;
  for (boost::tie(ei, ei_end) = edges(G); ei != ei_end; ++ei)
    std::cout << "(" << index[source(*ei, G)]
              << "," << index[target(*ei, G)] << ") ";
  std::cout << std::endl;

  std::string filename="/event" + event_id + "_INPUT.txt";
  std::string path_SaveGraphs = output_dir + filename;
  std::fstream outGraph (path_SaveGraphs.c_str(), std::ios::out);
  boost::write_graphml (outGraph, G, dp, true);
  outGraph.close();
}


//----------------------------------------------------------------------------------
template <class T>
void graph<T>::save_npz (const std::string& event_id, const std::string& output_dir)
//----------------------------------------------------------------------------------
{
  boost::dynamic_properties dp (boost::ignore_other_properties);

  index_map<T> index = boost::get (boost::vertex_index, G);
  edge_iterator<T> ei, ei_end;
  for (boost::tie(ei, ei_end) = edges(G); ei != ei_end; ++ei)
    std::cout << "(" << index[source(*ei, G)]
              << "," << index[target(*ei, G)] << ") ";


  Py_Initialize();
  boost::python::numpy::initialize();
  boost::python::numpy::ndarray *nodes, *receivers, *senders;
  Py_FinalizeEx();

//  boost::python::object my_python_class_module = boost::python::import("numpy");
}
