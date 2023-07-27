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

// delete folowwing (example) lines
//  index_map<T> index = boost::get (boost::vertex_index, G);
//  edge_iterator<T> ei, ei_end;
//  for (boost::tie(ei, ei_end) = edges(G); ei != ei_end; ++ei)
//    std::cout << "(" << index[source(*ei, G)]
//              << "," << index[target(*ei, G)] << ") ";
//

  Py_Initialize();
  boost::python::numpy::initialize();
//  boost::python::numpy::ndarray *nodes, *edges, *receivers, *senders;

  // node features
  int n_nodes = boost::num_vertices (G);
//  boost::python::numpy::dtype dtype = boost::python::numpy::dtype::get_builtin<T>();
  boost::python::numpy::dtype dtype = boost::python::numpy::dtype::get_builtin<T>();
  boost::tuple <T, T, T> *node_feat = new boost::tuple <T, T, T> [n_nodes];
//  std::cout << "type = " << boost::typeindex::type_id_with_cvr<decltype(node_feat)>() << std::endl;
  int ind = 0;
  vertex_iterator<T> vi, vi_end;
  for (boost::tie (vi, vi_end) = boost::vertices(G); vi != vi_end; ++vi, ind++)
    node_feat[ind] = boost::tuple <T, T, T> ( G[*vi].r(), G[*vi].phi(), G[*vi].z());

//  boost::python::numpy::ndarray a = boost::python::numpy::from_data (node_feat, dtype, p::make_tuple (nnodes,3), p::make_tuple (3*sizeof(T), sizeof(T)),p::object());
  boost::python::numpy::ndarray a = boost::python::numpy::from_data (node_feat, dtype, boost::python::make_tuple (3, n_nodes), boost::python::make_tuple (sizeof(T) + sizeof(T) + sizeof(T), sizeof(T)), boost::python::object());

  // edge features ; senders and receivers
//  int n_edges = boost::num_edges (G);
//  auto edge_feat = new float[nedges][4];
//  int* senders = new int[nedges];
//  int* receivers = new int[nedges];
//  ind=0;
//  boost::graph_traits <Graph>::edge_iterator e, eend;
//  for (boost::tie(e, eend) = edges(graph); e != eend; ++e) {
//    edge_feat[ind][0] = graph[*e].dEta;
//    edge_feat[ind][1] = graph[*e].dPhi;
//    edge_feat[ind][2] = graph[*e].dr;
//    edge_feat[ind][3] = graph[*e].dz;
    //
//    receivers[ind] = boost::target(*e,graph);
//    senders[ind] = boost::source(*e,graph);
    //
//    ind++;
//  }
//  std::cout<<nedges<<" "<<ind<<std::endl;
//  np::ndarray a2 = np::from_data(edge_feat,dtype, p::make_tuple(nedges,4),p::make_tuple(4*sizeof(float),sizeof(float)),p::object());
//  np::dtype dtype2 = np::dtype::get_builtin<int>();
//  np::ndarray a3 = np::from_data(receivers,dtype2, p::make_tuple(nedges),p::make_tuple(1*sizeof(int)),p::object());
//  np::ndarray a4 = np::from_data(senders,dtype2, p::make_tuple(nedges),p::make_tuple(1*sizeof(int)),p::object());

  // globals
//  float glob=0;
//  np::ndarray a5 = np::from_data(&glob,dtype, p::make_tuple(1),p::make_tuple(1*sizeof(float)),p::object());



//  index_map<T> index = boost::get (boost::vertex_index, G);
//  edge_iterator<T> ei, ei_end;
//  for (boost::tie(ei, ei_end) = boost::edges(G); ei != ei_end; ++ei) {
//    edges = boost::python::numpy::array (source(*ei, G));
//  }

  // Write out graph to NPZ file
  std::cout << "Writing graph to NPZ file ..." << std::endl;
  boost::python::object my_python_class_module = boost::python::import ("numpy");
  // Retrieve the main module's namespace
  boost::python::object global (my_python_class_module.attr ("__dict__"));
  boost::python::dict kw;
  kw ["nodes"] = a;
//  kw["edges"]=a2;
//  kw["receivers"]=a3;
//  kw["senders"]=a4;
//  kw["globals"]=a5;
//  kw ["n_node"] = n_nodes;
//  kw ["n_edge"] = nedges;
  std::string filename="/event" + event_id + "_INPUT.npz";
  std::string path_SaveGraphs = output_dir + filename;
  boost::python::object str_obj = boost::python::str (path_SaveGraphs.c_str());
  boost::python::tuple t = make_tuple (str_obj);
  my_python_class_module.attr ("savez_compressed") (*t, **kw);

  std::cout << "... done." << std::endl;

  delete [] node_feat;
}
