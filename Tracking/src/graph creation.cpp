
#ifndef __graph_creation_hpp
#include "graph creation.hpp"
#endif

//#include "Acts/Geometry/GeometryIdentifier.hpp"

//----------------------------------------------------------------------------
graph_creation::graph_creation ( boost::program_options::variables_map& po_vm)
//----------------------------------------------------------------------------
{
  input_dir = po_vm["input-dir"].as<string> ();
  output_dir = po_vm["output-dir"].as<string> ();
  true_graph = po_vm["give-true-graph"].as<bool> ();
  module_map_dir = po_vm["input-module-map"].template as<string> ();
  save_graph = po_vm["save-graph-on-disk"].as<bool> ();
  min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
  min_pt = po_vm["min-pt-cut"].as<float> ();
  phi_slice = po_vm["phi-slice"].as<bool> ();
  phi_slice_cut1 = po_vm["cut1-phi-slice"].as<float> ();
  phi_slice_cut2 = po_vm["cut2-phi-slice"].as<float> ();
  eta_region = po_vm["eta-region"].as<bool> ();
  eta_cut1 = po_vm["cut1-eta"].as<float> ();
  eta_cut2 = po_vm["cut2-eta"].as<float> ();

  cout << "module map input directory = " << module_map_dir.c_str() << endl;

  if (module_map_dir.empty() ) throw invalid_argument ("Missing Module Map");
  m_mmFile = TFile::Open (module_map_dir.c_str(), "READ");
  if (!m_mmFile) throw invalid_argument ("Cannot open file " + module_map_dir);

//  m_modMap = nullptr;
//  m_modMap = (ModuleMapTriplet*) m_mmFile -> Get ("ModuleMap");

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
