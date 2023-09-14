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
  vertex<T> vt (TThits.R() * 0.001, TThits.Phi () / TMath::Pi(), TThits.z() * 0.001, TThits.Eta(), TThits.hit_id());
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
  dp.property ("new_hit_in_position_x", boost::get (&edge<T>::_new_hit_in_x, G));
  dp.property ("new_hit_in_position_y", boost::get (&edge<T>::_new_hit_in_y, G));
  dp.property ("new_hit_in_position_z", boost::get (&edge<T>::_new_hit_in_z, G));
  dp.property ("new_hit_out_position_x", boost::get (&edge<T>::_new_hit_out_x, G));
  dp.property ("new_hit_out_position_y", boost::get (&edge<T>::_new_hit_out_y, G));
  dp.property ("new_hit_out_position_z", boost::get (&edge<T>::_new_hit_out_z, G));
  dp.property ("pass_strip_range", boost::get (&edge<T>::_pass_strip_range, G));

  //node
  dp.property ("r", boost::get (&vertex<T>::_r, G));
  dp.property ("phi", boost::get (&vertex<T>::_phi, G));
  dp.property ("z", boost::get (&vertex<T>::_z, G));
  dp.property ("eta", boost::get (&vertex<T>::_eta, G));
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
  Py_Initialize();
  boost::python::numpy::initialize();

  //--------------
  // node features
  //--------------
  int nb_nodes = boost::num_vertices (G);
  boost::python::numpy::dtype dtype = boost::python::numpy::dtype::get_builtin<T>();
  boost::tuple <T, T, T, T> *node_feat = new boost::tuple <T, T, T, T> [nb_nodes];
  int ind = 0;
  vertex_iterator<T> vi, vi_end;

  for (boost::tie (vi, vi_end) = boost::vertices(G); vi != vi_end; ++vi, ind++)
    node_feat[ind] = boost::tuple <T, T, T, T> (G[*vi].r(), G[*vi].phi(), G[*vi].z(), G[*vi].eta());

  boost::python::numpy::ndarray nd_nodes = boost::python::numpy::from_data (node_feat, dtype, boost::python::make_tuple (nb_nodes, 4), boost::python::make_tuple (sizeof(T) + sizeof(T) + sizeof(T) +sizeof(T), sizeof(T)), boost::python::object());

  // -------------------------------------
  // edge features / senders and receivers
  //--------------------------------------
  int nb_edges = boost::num_edges (G);
  boost::tuple <T, T, T, T> *edge_feat = new boost::tuple <T, T, T, T> [nb_edges];
  int* senders = new int [nb_edges];
  int* receivers = new int [nb_edges];
  ind = 0;
  edge_iterator<T> ei, ei_end;

  for (boost::tie(ei, ei_end) = boost::edges(G); ei != ei_end; ++ei, ind++) {
    edge_feat[ind] = boost::tuple <T, T, T, T> (G[*ei].dEta(), G[*ei].dPhi(), G[*ei].dr(), G[*ei].dz());
    receivers[ind] = boost::target (*ei, G);
    senders[ind] = boost::source (*ei, G);
  }

  boost::python::numpy::ndarray nd_edges = boost::python::numpy::from_data (edge_feat, dtype, boost::python::make_tuple (nb_edges, 4), boost::python::make_tuple (sizeof(T) + sizeof(T) + sizeof(T) + sizeof(T), sizeof(T)), boost::python::object());
  boost::python::numpy::dtype dtype2 = boost::python::numpy::dtype::get_builtin<int>();
  boost::python::numpy::ndarray nd_receivers = boost::python::numpy::from_data (receivers, dtype2, boost::python::make_tuple (nb_edges), boost::python::make_tuple (sizeof(int)), boost::python::object());
  boost::python::numpy::ndarray nd_senders = boost::python::numpy::from_data (senders, dtype2, boost::python::make_tuple (nb_edges), boost::python::make_tuple (sizeof(int)), boost::python::object());

  // globals
  float glob=0;
  boost::python::numpy::ndarray ndT = boost::python::numpy::from_data (&glob, dtype, boost::python::make_tuple (1), boost::python::make_tuple (sizeof(T)), boost::python::object());

  // -------------------------------------
  // edge features / senders and receivers
  //--------------------------------------
  boost::tuple <T, T, T, T, T, T, bool> *cluster_feat = new boost::tuple <T, T, T, T, T, T, bool> [nb_edges];
  ind = 0;
/*
  for (boost::tie(ei, ei_end) = boost::edges(G); ei != ei_end; ++ei, ind++)
    cluster_feat[ind] = boost::tuple <T, T, T, T, T, T, bool> (G[*ei].new_hit_in_x(), G[*ei].new_hit_in_y(), G[*ei].new_hit_in_z(), G[*ei].new_hit_out_x(), G[*ei].new_hit_out_y(), G[*ei].new_hit_out_z(), G[*ei].pass_strip_range());

  boost::python::numpy::ndarray nd_clusters = boost::python::numpy::from_data (edge_feat, dtype, boost::python::make_tuple (nb_edges, 4), boost::python::make_tuple (sizeof(T) + sizeof(T) + sizeof(T) + sizeof(T) + sizeof(T) + sizeof(T), sizeof(T)), boost::python::object());
  boost::python::numpy::ndarray nd_receivers_cl = boost::python::numpy::from_data (receivers_cl, dtype2, boost::python::make_tuple (nb_edges), boost::python::make_tuple (sizeof(int)), boost::python::object());
  boost::python::numpy::ndarray nd_senders_cl = boost::python::numpy::from_data (senders_cl, dtype2, boost::python::make_tuple (nb_edges), boost::python::make_tuple (sizeof(int)), boost::python::object());
*/

  //----------------------------
  // Write out graph to NPZ file
  //----------------------------
  std::cout << "Writing graph to NPZ file ..." << std::endl;
  boost::python::object my_python_class_module = boost::python::import ("numpy");
  // Retrieve the main module's namespace
  boost::python::object global (my_python_class_module.attr ("__dict__"));
  boost::python::dict kw;
  kw ["nodes"] = nd_nodes;
  kw ["edges"] = nd_edges;
  kw["receivers"] = nd_receivers;
  kw["senders"] = nd_senders;
  kw["globals"] = ndT;
  kw ["n_node"] = nb_nodes;
  kw ["n_edge"] = nb_edges;
  std::string filename="/event" + event_id + "_INPUT.npz";
  std::string path_SaveGraphs = output_dir + filename;
  boost::python::object str_obj = boost::python::str (path_SaveGraphs.c_str());
  boost::python::tuple t = make_tuple (str_obj);
  my_python_class_module.attr ("savez_compressed") (*t, **kw);
  std::cout << "... done." << std::endl;

  delete [] node_feat;
}

//----------------------------------------------------------------------------------
template <class T>
void graph<T>::save_pyg (const std::string& event_id, const std::string& output_dir)
//----------------------------------------------------------------------------------
{
  torch::Tensor tensor = torch::rand({2, 3});
  std::cout << tensor << std::endl;

//  torch::jit::script::Module tensors = torch::jit::load("x.pth");
//    c10::IValue iv = tensors.attr("x");
//    torch::Tensor ts = iv.toTensor();
//    std::cout << ts;  torch::jit::save("x.pyg");


//  torch::jit::script::Module model;
//  try {
//    model = torch::jit::load(argv[1]);
//  } catch (const c10::Error &e) {
//    std::cerr << "error loading the model\n";
//    return -1;
//  }
//
//  auto x = torch::randn({5, 32});
//  auto edge_index = torch::tensor({
//      {0, 1, 1, 2, 2, 3, 3, 4},
//      {1, 0, 2, 1, 3, 2, 4, 3},
//  });
//
//  std::vector<torch::jit::IValue> inputs;
//  inputs.push_back(x);
//  inputs.push_back(edge_index);

//  auto out = model.forward(inputs).toTensor();
//  std::cout << "output tensor shape: " << out.sizes() << std::endl;
}
