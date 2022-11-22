
#ifndef __graph_creator_hpp
#include "graph creator.hpp"
#endif

//#include "Acts/Geometry/GeometryIdentifier.hpp"
//template class graph_creator<float>;
//template class graph_creator<double>;

//----------------------------------------------------------------------------
template <class T>
graph_creator<T>::graph_creator (boost::program_options::variables_map& po_vm)
//----------------------------------------------------------------------------
{
  input_dir = po_vm["input-dir"].as<string> ();
  output_dir = po_vm["output-dir"].as<string> ();
  true_graph = po_vm["give-true-graph"].as<bool> ();
  module_map_dir = po_vm["input-module-map"].template as<string> ();
  save_graph = po_vm["save-graph-on-disk"].as<bool> ();
  min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
  min_pt = po_vm["min-pt-cut"].as<T> ();
  phi_slice = po_vm["phi-slice"].as<bool> ();
  phi_slice_cut1 = po_vm["cut1-phi-slice"].as<T> ();
  phi_slice_cut2 = po_vm["cut2-phi-slice"].as<T> ();
  eta_region = po_vm["eta-region"].as<bool> ();
  eta_cut1 = po_vm["cut1-eta"].as<T> ();
  eta_cut2 = po_vm["cut2-eta"].as<T> ();

  if (module_map_dir.empty()) throw invalid_argument ("Missing Module Map");

  m_modMap.read_TTree (module_map_dir.c_str());

  string module_map_dir_output = "/sps/l2it/collard/MMTriplet_3hits_ptCut300MeV_events_0kto1_woutOverlapSP_particleInfo.out.root";
  m_modMap.save_TTree (module_map_dir_output);
  module_map_triplet<T> m_modMap2;
  m_modMap2.read_TTree (module_map_dir_output);
  if (m_modMap == m_modMap2) cout << "OK !!!!! YUPI" << endl;

  if (!m_modMap) throw runtime_error ("Cannot retrieve ModuleMap from " + module_map_dir);

//using HitsContainer = multimap<long int, hit>;
  graph G;

}

/*
ActsExamples::ModuleMapCreatorWriter::Config
ActsExamples::Options::readModuleMapWriterConfig(
    const ActsExamples::Options::Variables& variables) {
  auto minPt = variables["min-pt-cut"].template as<float>();
  auto minNHits = variables["min-nhits"].template as<long unsigned int>();
  auto rootName = variables["root-filename"].template as<std::string>();
  auto giveCutsValues = variables["give-cut-values"].template as<bool>();
  auto savetree = variables["save-modlinks-tree"].template as<bool>();

  ModuleMapCreatorWriter::Config cfg;
  cfg.minPt = minPt;
  cfg.minNHits = minNHits;
  cfg.rootName = rootName;
  cfg.giveCutsValues = giveCutsValues;
  cfg.saveModuleLinksTree = savetree;
  return cfg;
}

ActsExamples::GraphCreatorWriter::Config
ActsExamples::Options::readGraphCreatorConfig(
    const ActsExamples::Options::Variables& variables) {
  auto inputModuleMap = variables["input-module-map"].template as<std::string>();
  auto minPt = variables["min-pt-cut"].template as<float>();
  auto minNHits = variables["min-nhits"].template as<long unsigned int>();
  auto trueGraph = variables["give-true-graph"].template as<bool>();
  auto saveGraph = variables["save-graph-on-disk"].template as<bool>();

  GraphCreatorWriter::Config cfg;
  cfg.inputModuleMap = inputModuleMap;
  cfg.trueGraph = trueGraph;
  cfg.saveGraph = saveGraph;
  cfg.minPt = minPt;
  cfg.minNHits = minNHits;
  
  return cfg;
}
*/
