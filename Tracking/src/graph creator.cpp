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
  input_dir = po_vm["input-dir"].as<std::string> ();
  output_dir = po_vm["output-dir"].as<std::string> ();
  true_graph = po_vm["give-true-graph"].as<bool> ();
  module_map_dir = po_vm["input-module-map"].template as<std::string> ();
  save_graph = po_vm["save-graph-on-disk"].as<bool> ();
  min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
  min_pt = po_vm["min-pt-cut"].as<T> ();
  phi_slice = po_vm["phi-slice"].as<bool> ();
  phi_slice_cut1 = po_vm["cut1-phi-slice"].as<T> ();
  phi_slice_cut2 = po_vm["cut2-phi-slice"].as<T> ();
  eta_region = po_vm["eta-region"].as<bool> ();
  eta_cut1 = po_vm["cut1-eta"].as<T> ();
  eta_cut2 = po_vm["cut2-eta"].as<T> ();

  if (module_map_dir.empty()) throw std::invalid_argument ("Missing Module Map");

  m_modMapTriplet.read_TTree (module_map_dir.c_str());

//  std::string module_map_dir_output = "/sps/l2it/collard/MMTriplet_3hits_ptCut300MeV_events_0kto1_woutOverlapSP_particleInfo.out.root";
//  m_modMap.save_TTree (module_map_dir_output);
//  module_map_triplet<T> m_modMap2;
//  m_modMap2.read_TTree (module_map_dir_output);
//  if (m_modMap == m_modMap2) cout << "OK !!!!! YUPI" << endl;

  if (!m_modMapTriplet) throw std::runtime_error ("Cannot retrieve ModuleMap from " + module_map_dir);
  event_id = "";
}

//--------------------------------------------------------------------------------------
template <class T>
void graph_creator<T>::build (std::string hits_filename, std::string particles_filename)
//--------------------------------------------------------------------------------------
{
  event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
  if (event_id != boost::regex_replace (particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
    throw std::invalid_argument ("hits and particules file are not part of the same event");

  // load event hits
  hits<T> hit_pts;  // define in class data ?
  std::filesystem::path hits_path = hits_filename;
  if (hits_path.extension () == ".csv") hit_pts.read_csv (hits_filename);
  else if (hits_path.extension () == ".root")
    { TTree_hits<T> TTh;
      TTh.read(hits_filename);
      hit_pts = TTh;
    }
  else throw std::invalid_argument ("unkonow extension for hit file" + hits_filename);

  particles<T> p;
  std::filesystem::path particles_path = particles_filename;
  if (particles_path.extension () == ".csv") p.read_csv (particles_filename);
  else if (particles_path.extension () == ".root") p.read_TTree (particles_filename);
  else throw std::invalid_argument ("unkonow extension for particles file" + particles_filename);

  using HitGraphContainer = boost::unordered::iterator_detail::iterator <boost::unordered::detail::ptr_node <std::pair<const long unsigned int, int> > >;


  graph G;
  graph_true G_true;
  std::vector<T> triplets_score_fake_edges;
  std::vector<T> triplets_score_true_edges;

 //check purpose
  int true_edges_number = 0;

  //map hit-node to not add multiple time the same node
  mapB hit_to_node;
  double edges = 0;

  // loop over module triplets

  std::cout << m_modMapTriplet.size() << std::endl;

for (auto ModuleTriplet = m_modMapTriplet.begin(); ModuleTriplet != m_modMapTriplet.end(); ModuleTriplet++)
    { unsigned int long module1 = ModuleTriplet -> first[0];
      unsigned int long module2 = ModuleTriplet -> first[1];
      unsigned int long module3 = ModuleTriplet -> first[2];
      std::cout << module1 << ", " << module2 << ", " << module3 << std::endl;

//      Range hits1 = makeRange(inputHits.equal_range(module1));
//      Range hits2 = makeRange(inputHits.equal_range(module2));
//      Range hits3 = makeRange(inputHits.equal_range(module3));
auto hits1 = hit_pts.equal_range(module1);
auto hits2 = hit_pts.equal_range(module2);
auto hits3 = hit_pts.equal_range(module3);

uint64_t nb_hits1 = std::distance(hits1.first, hits1.second);
uint64_t nb_hits2 = std::distance(hits2.first, hits2.second);
uint64_t nb_hits3 = std::distance(hits3.first, hits3.second);
uint64_t loop_edges = nb_hits1 * nb_hits2 + nb_hits2 * nb_hits3;

int i=0;
for (auto it=hits1.first; it!=hits1.second; ++it, i++)
  { std::cout << ' ' << it->first;
    std::cout << '\n';

    std::cout << "i -> " << i << std::endl;
    std::cout << nb_hits1 << std::endl;
    std::cout << nb_hits2 << std::endl;
    std::cout << nb_hits3 << std::endl;
    std::cout << loop_edges << std::endl;

    if (loop_edges)
	    { edges += loop_edges;
	      //loop over central SP
	      for (std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<float> > > it = hits2.first; it != hits2.second; it++)
	        { T x_centralSP = it->second.x();
	          T y_centralSP = it->second.y();
	          T z_centralSP = it->second.z();
            std::cout << x_centralSP << " " << y_centralSP << " " << z_centralSP << std::endl;


            exit(0);
          }
      }
  }
}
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
