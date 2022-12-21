#ifndef __graph_creator_hpp
#include "graph creator.hpp"
#endif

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
  _phi_slice = po_vm["phi-slice"].as<bool> ();
  _phi_slice_cut1 = po_vm["cut1-phi-slice"].as<T> ();
  _phi_slice_cut2 = po_vm["cut2-phi-slice"].as<T> ();
  _eta_region = po_vm["eta-region"].as<bool> ();
  _eta_cut1 = po_vm["cut1-eta"].as<T> ();
  _eta_cut2 = po_vm["cut2-eta"].as<T> ();

  if (module_map_dir.empty()) throw std::invalid_argument ("Missing Module Map");

  m_modMapTriplet.read_TTree (module_map_dir.c_str());

/*
  std::string module_map_dir_output = "/sps/l2it/collard/MMTriplet_3hits_ptCut300MeV_events_0kto1_woutOverlapSP_particleInfo.out.root";
  m_modMapTriplet.save_TTree (module_map_dir_output);
  module_map_triplet<T> m_modMap2;
  m_modMap2.read_TTree (module_map_dir_output);
  if (m_modMapTriplet == m_modMap2) std::cout << "OK !!!!! YUPI" << std::endl;
*/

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


  graph<T> G;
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
//      std::cout << module1 << ", " << module2 << ", " << module3 << std::endl;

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

      // loop over central module
//      int i=0;
//      for (auto it=hits1.first; it!=hits1.second; ++it, i++)
//        std::cout << ' ' << it->first;
//      std::cout << '\n';

//      std::cout << "i -> " << i << std::endl;
//      std::cout << nb_hits1 << std::endl;
//      std::cout << nb_hits2 << std::endl;
//      std::cout << nb_hits3 << std::endl;
//      std::cout << loop_edges << std::endl;

      if (loop_edges)
        { edges += loop_edges;
          //loop over central SP
          for (std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<T> > > centralSP = hits2.first; centralSP != hits2.second; centralSP++)
            { T x_centralSP = centralSP->second.x();
              T y_centralSP = centralSP->second.y();
              T z_centralSP = centralSP->second.z();
//              std::cout << x_centralSP << " " << y_centralSP << " " << z_centralSP << std::endl;

      	      std::vector<struct m_Links> vector_top_links;
              std::vector<struct m_Links> vector_bottom_links;

              T phi_central = Phi (x_centralSP, y_centralSP);
              T eta_central = Eta (x_centralSP, y_centralSP, z_centralSP);

//              std::cout << "phi central = " << phi_central << std::endl;
//              std::cout << "eta central = " << eta_central << std::endl;

              if (_phi_slice && (phi_central > _phi_slice_cut2 || phi_central < _phi_slice_cut1)) continue;
     	        if (_eta_region && (eta_central > _eta_cut2 || eta_central < _eta_cut1)) continue;
//              std::cout << _phi_slice << " " << _phi_slice_cut2 << " " << _phi_slice_cut1 << std::endl;
//              std::cout << _eta_region << " " << _eta_cut2 << " " << _eta_cut1 << std::endl;

              // loop over bottom module
              for (std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<T> > > bottomSP = hits1.first; bottomSP != hits1.second; bottomSP++)
                { T x_bottomSP = bottomSP->second.x();
                  T y_bottomSP = bottomSP->second.y();
                  T z_bottomSP = bottomSP->second.z();
//                  std::cout << x_bottomSP << " " << y_bottomSP << "  " << z_bottomSP << std::endl;
		              T phi_bottom = Phi (x_bottomSP, y_bottomSP);
		              T eta_bottom = Eta (x_bottomSP, y_bottomSP, z_bottomSP);

                  if (_phi_slice && (phi_bottom > _phi_slice_cut2 || phi_bottom < _phi_slice_cut1)) continue;
		              if (_eta_region && (eta_bottom > _eta_cut2 || eta_bottom < _eta_cut1)) continue;

//                  std::cout << "dphin min / max " << " " << ModuleTriplet->second.modules12().dphi_min() << " " << ModuleTriplet->second.modules12().dphi_max() << std:: endl;

                  //applied cuts
                  T dphi_bc = Dphi (x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
		              if (dphi_bc < ModuleTriplet->second.modules12().dphi_min() || dphi_bc > ModuleTriplet->second.modules12().dphi_max()) continue;

		              T z0_bc = Z0 (x_bottomSP, y_bottomSP, z_bottomSP, x_centralSP, y_centralSP, z_centralSP);
		              if (z0_bc < ModuleTriplet->second.modules12().z0_min() || z0_bc > ModuleTriplet->second.modules12().z0_max()) continue;

            		  T deta_bc = Eta (x_bottomSP, y_bottomSP, z_bottomSP) - Eta (x_centralSP, y_centralSP, z_centralSP);
            		  if (deta_bc < ModuleTriplet->second.modules12().deta_min() || deta_bc > ModuleTriplet->second.modules12().deta_max()) continue;

            		  T phi_slope_bc = phi_slope (x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
            		  if (phi_slope_bc < ModuleTriplet->second.modules12().phi_slope_min() || phi_slope_bc > ModuleTriplet->second.modules12().phi_slope_max()) continue;

                  // a reecrire avec des objets
            		  m_Links bottom_link;
//		              bottom_link.hit_id = bottomSP->second.hit_id();
//		              bottom_link.x = x_bottomSP;
//            		  bottom_link.y = y_bottomSP;
//		              bottom_link.z = z_bottomSP;
		              bottom_link.hitInfo = &(bottomSP->second);
		              bottom_link.dphi = dphi_bc;
		              bottom_link.deta = deta_bc;
		              //		  bottom_link.z0 = z0_bc;
		              //bottom_link.dx = x_centralSP - x_bottomSP;
		              //bottom_link.dy = y_centralSP - y_bottomSP;
            		  //bottom_link.dr = Dr(x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
		              //bottom_link.dz = Dz(z_bottomSP, z_centralSP) ;

            		  vector_bottom_links.push_back(bottom_link);
                  continue;
                }

              for (std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<T> > > topSP = hits3.first; topSP != hits3.second; topSP++)
                { T x_topSP = topSP->second.x();
        		      T y_topSP = topSP->second.y();
		              T z_topSP = topSP->second.z();

                  T phi_top = Phi (x_topSP, y_topSP);
          		    T eta_top = Eta (x_topSP, y_topSP, z_topSP);

		              if (_phi_slice && (phi_top > _phi_slice_cut2 || phi_top < _phi_slice_cut1)) continue;
		              if (_eta_region && (eta_top > _eta_cut2 || eta_top < _eta_cut1)) continue;

            		  //applied cuts
		              T dphi_ct = Dphi (x_centralSP, y_centralSP, x_topSP, y_topSP);
            		  if (dphi_ct < ModuleTriplet->second.modules23().dphi_min() || dphi_ct > ModuleTriplet->second.modules23().dphi_max()) continue;

            		  T z0_ct = Z0 (x_centralSP, y_centralSP, z_centralSP, x_topSP, y_topSP, z_topSP);
		              if (z0_ct < ModuleTriplet->second.modules23().z0_min() || z0_ct > ModuleTriplet->second.modules23().z0_max()) continue;

            		  T deta_ct = Eta (x_centralSP, y_centralSP, z_centralSP) - Eta(x_topSP , y_topSP, z_topSP);
		              if (deta_ct < ModuleTriplet->second.modules23().deta_min() || deta_ct > ModuleTriplet->second.modules23().deta_max()) continue;

	            	  T phi_slope_ct = phi_slope (x_centralSP, y_centralSP, x_topSP, y_topSP);
            		  if (phi_slope_ct < ModuleTriplet->second.modules23().phi_slope_min() || phi_slope_ct > ModuleTriplet->second.modules23().phi_slope_max()) continue;

                  // a modifier avec des objets
            		  m_Links top_link;
//            		  top_link.hit_id = topSP->second.hit_id();
//            		  top_link.x = x_topSP;
//            		  top_link.y = y_topSP;
//            		  top_link.z = z_topSP;
		              top_link.hitInfo = &(topSP->second);
            		  top_link.dphi = dphi_ct;
		              top_link.deta = deta_ct;
		              //top_link.dx = x_topSP - x_centralSP;
		              //top_link.dy = y_topSP - y_centralSP;
		              //top_link.dr = Dr(x_centralSP, y_centralSP, x_topSP, y_topSP);
		              //top_link.dz = Dz(z_centralSP, z_topSP);

		              vector_top_links.push_back (top_link);
                }

	            //loop over list of bottom hits

	            for (m_Links b_hits: vector_bottom_links)
		            { //loop over list of top hits
		              for (m_Links t_hits: vector_top_links)
		                { T diff_dydx = Diff_dydx (b_hits.hitInfo->x(), x_centralSP, t_hits.hitInfo->x(), b_hits.hitInfo->y(), y_centralSP, t_hits.hitInfo->y());
            		      if (diff_dydx < ModuleTriplet->second.diff_dydx_min()  ||  diff_dydx > ModuleTriplet->second.diff_dydx_max()) continue;

  		                T diff_dzdr = Diff_dzdr (b_hits.hitInfo->x(), x_centralSP, t_hits.hitInfo->x(), b_hits.hitInfo->y(), y_centralSP, t_hits.hitInfo->y(), b_hits.hitInfo->z(), z_centralSP, t_hits.hitInfo->z());
            		      if ((diff_dzdr < ModuleTriplet->second.diff_dzdr_min()) || (diff_dzdr > ModuleTriplet->second.diff_dzdr_max())) continue;

            		      /////Graph creation
          	  	      /// 2 edges to add: bottom -> central and central -> top  
		                  /// 3 nodes to add: v1 -> v2 -> v3

            		      ///////////////////////////////////////////////////////
	  	                ///////////////////CENTRAL TO TOP//////////////////////
		                  ///////////////////////////////////////////////////////

            		      //----------------------
	  	                // Graph creation: nodes
		                  //----------------------
		                  //So far, I did not find a way to check if a node already exist based on the hit_id feature
            		      //So I had to map the node vertex id to the hit id

            		      vertex_type<T> v2;
                      HitGraphContainer hit2_in_graph = hit_to_node.find (centralSP->second.hit_id());

		                  if (hit2_in_graph == hit_to_node.end())
                  			{ v2 = G.add_node (&centralSP->second);
			                    //add_nodeTrueGraph (v2, x_centralSP, y_centralSP, z_centralSP, centralSP.second.hit_id, G_true);
                  			  hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (centralSP->second.hit_id(), v2));
      			            }
            		      else
                        v2 = hit2_in_graph->second;

                      vertex_type<T> v3;
		                  HitGraphContainer hit3_in_graph = hit_to_node.find (t_hits.hitInfo->hit_id());
                      if (hit3_in_graph == hit_to_node.end())
                        { v3 = G.add_node (t_hits.hitInfo);
                          //add_nodeTrueGraph(v3, t_hits.x, t_hits.y, t_hits.z, t_hits.hit_id, G_true);
                          hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (t_hits.hitInfo->hit_id(), v3));
                        }
                      else
                        v3 = hit3_in_graph->second;

                      //---------------------
                      // Graph creation: edge
                      //---------------------
                      // create an edge if it does not already exist
                      T dr_ct = R (y_centralSP, t_hits.hitInfo->y()) - R (x_centralSP, t_hits.hitInfo->x());
                      T dz_ct = t_hits.hitInfo->z() - z_centralSP;

                      //HERE MODIF
                      if (!G.edge(v2,v3).second)
                        G.add_edge (v2, v3, t_hits.deta, t_hits.dphi, dr_ct, dz_ct );




                    }
                }

//            exit(0);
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
