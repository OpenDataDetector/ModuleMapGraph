/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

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
  clock_t start, end;
  clock_t start_main, end_main;

  start_main = start = clock();

  event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
  if (event_id != boost::regex_replace (particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
    throw std::invalid_argument ("hits and particules file are not part of the same event");

  // load event hits
  hits<T> hit_pts;  // define in class data ?
  TTree_hits<T> TThits;
  std::filesystem::path hits_path = hits_filename;
  if (hits_path.extension () == ".csv")
    { hit_pts.read_csv (hits_filename);
      TThits = hit_pts;
    }
  else if (hits_path.extension () == ".root")
    TThits.read (hits_filename);
  else throw std::invalid_argument ("unknow extension for hit file" + hits_filename);

  // load event particles
  particles<T> p;
  TTree_particles<T> TTp;
  std::filesystem::path particles_path = particles_filename;
  if (particles_path.extension () == ".csv")
    { p.read_csv (particles_filename);
      TTp = p;
    }
  else if (particles_path.extension () == ".root")
    TTp.read (particles_filename);
  else throw std::invalid_argument ("unkonow extension for particles file" + particles_filename);

  using HitGraphContainer = boost::unordered::iterator_detail::iterator<boost::unordered::detail::ptr_node <std::pair<const uint64_t, int> > >;

  hits_infos<T> HitsInfos (TThits, TTp);

  graph<T> G;
  graph_true<T> G_true;
  std::vector<T> triplets_score_fake_edges;
  std::vector<T> triplets_score_true_edges;

 //check purpose
  int true_edges_number = 0;

  //map hit-node to not add multiple time the same node
  mapB hit_to_node;
  uint32_t edges = 0;

  // loop over module triplets

  std::cout << m_modMapTriplet.size() << std::endl;
  int nloops = 0;

  for (auto ModuleTriplet = m_modMapTriplet.begin(); ModuleTriplet != m_modMapTriplet.end(); ModuleTriplet++)
    { uint64_t module1 = ModuleTriplet->first[0];
      uint64_t module2 = ModuleTriplet->first[1];
      uint64_t module3 = ModuleTriplet->first[2];

      auto hits1 = TThits.moduleID_equal_range (module1);
      auto hits2 = TThits.moduleID_equal_range (module2);
      auto hits3 = TThits.moduleID_equal_range (module3);

      uint64_t nb_hits1 = std::distance(hits1.first, hits1.second);
      uint64_t nb_hits2 = std::distance(hits2.first, hits2.second);
      uint64_t nb_hits3 = std::distance(hits3.first, hits3.second);
      uint64_t loop_edges = nb_hits1 * nb_hits2 + nb_hits2 * nb_hits3;

      if (loop_edges)
        { edges += loop_edges;
          //loop over central SP
          for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> centralSP = hits2.first; centralSP != hits2.second; centralSP++)
            { std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> v_hits;
              TThits.get (centralSP->second);
              hit<T> hit_centralSP = TThits.get_hit(); // ptr ?
              T x_centralSP = TThits.x();
              T y_centralSP = TThits.y();
              T z_centralSP = TThits.z();
              if (true_graph) v_hits = HitsInfos.particleID_equal_range (hit_centralSP.particle_id());

      	      std::vector<struct m_Links> vector_top_links;
              std::vector<struct m_Links> vector_bottom_links;

              T phi_central = Phi (x_centralSP, y_centralSP);
              T eta_central = Eta (hit_centralSP);

              if (_phi_slice && (phi_central > _phi_slice_cut2 || phi_central < _phi_slice_cut1)) continue;
     	        if (_eta_region && (eta_central > _eta_cut2 || eta_central < _eta_cut1)) continue;

              // loop over bottom module
              for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> bottomSP = hits1.first; bottomSP != hits1.second; bottomSP++)
                { TThits.get (bottomSP->second);
                  hit<T> hit_bottomSP = TThits.get_hit(); // ptr ?
                  T x_bottomSP = TThits.x();
                  T y_bottomSP = TThits.y();
                  T z_bottomSP = TThits.z();
		              T phi_bottom = Phi (x_bottomSP, y_bottomSP);
		              T eta_bottom = Eta (hit_bottomSP);

                  if (_phi_slice && (phi_bottom > _phi_slice_cut2 || phi_bottom < _phi_slice_cut1)) continue;
		              if (_eta_region && (eta_bottom > _eta_cut2 || eta_bottom < _eta_cut1)) continue;

//                  std::cout << "dphin min / max " << " " << ModuleTriplet->second.modules12().dphi_min() << " " << ModuleTriplet->second.modules12().dphi_max() << std:: endl;

                  //applied cuts
                  T dphi_bc = Dphi (x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
		              if (dphi_bc < ModuleTriplet->second.modules12().dphi_min() || dphi_bc > ModuleTriplet->second.modules12().dphi_max()) continue;

		              T z0_bc = Z0 (hit_bottomSP, hit_centralSP);
		              if (z0_bc < ModuleTriplet->second.modules12().z0_min() || z0_bc > ModuleTriplet->second.modules12().z0_max()) continue;

            		  T deta_bc = Eta (hit_bottomSP) - Eta (hit_centralSP);
            		  if (deta_bc < ModuleTriplet->second.modules12().deta_min() || deta_bc > ModuleTriplet->second.modules12().deta_max()) continue;

            		  T phi_slope_bc = phi_slope (hit_bottomSP, hit_centralSP);
            		  if (phi_slope_bc < ModuleTriplet->second.modules12().phi_slope_min() || phi_slope_bc > ModuleTriplet->second.modules12().phi_slope_max()) continue;

                  // a reecrire avec des objets
            		  m_Links bottom_link;
//		              bottom_link.hit_id = bottomSP->second.hit_id();
//		              bottom_link.x = x_bottomSP;
//            		  bottom_link.y = y_bottomSP;
//		              bottom_link.z = z_bottomSP;
		              bottom_link.hitInfo = hit_bottomSP; // ptr ?
		              bottom_link.dphi = dphi_bc;
		              bottom_link.deta = deta_bc;
		              //		  bottom_link.z0 = z0_bc;
		              //bottom_link.dx = x_centralSP - x_bottomSP;
		              //bottom_link.dy = y_centralSP - y_bottomSP;
            		  //bottom_link.dr = Dr(x_bottomSP, y_bottomSP, x_centralSP, y_centralSP);
		              //bottom_link.dz = Dz(z_bottomSP, z_centralSP) ;

            		  vector_bottom_links.push_back (bottom_link);
                }

              for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> topSP = hits3.first; topSP != hits3.second; topSP++)
                { TThits.get (topSP->second);
                  hit<T> hit_topSP = TThits.get_hit(); // ptr ?
                  T x_topSP = TThits.x();
        		      T y_topSP = TThits.y();
		              T z_topSP = TThits.z();

                  T phi_top = Phi (x_topSP, y_topSP);
          		    T eta_top = Eta (hit_topSP);

		              if (_phi_slice && (phi_top > _phi_slice_cut2 || phi_top < _phi_slice_cut1)) continue;
		              if (_eta_region && (eta_top > _eta_cut2 || eta_top < _eta_cut1)) continue;

            		  //applied cuts
		              T dphi_ct = Dphi (x_centralSP, y_centralSP, x_topSP, y_topSP);
            		  if (dphi_ct < ModuleTriplet->second.modules23().dphi_min() || dphi_ct > ModuleTriplet->second.modules23().dphi_max()) continue;

            		  T z0_ct = Z0 (hit_centralSP, hit_topSP);
		              if (z0_ct < ModuleTriplet->second.modules23().z0_min() || z0_ct > ModuleTriplet->second.modules23().z0_max()) continue;

            		  T deta_ct = Eta (hit_centralSP) - Eta(hit_topSP);
		              if (deta_ct < ModuleTriplet->second.modules23().deta_min() || deta_ct > ModuleTriplet->second.modules23().deta_max()) continue;

	            	  T phi_slope_ct = phi_slope (hit_centralSP, hit_topSP);
            		  if (phi_slope_ct < ModuleTriplet->second.modules23().phi_slope_min() || phi_slope_ct > ModuleTriplet->second.modules23().phi_slope_max()) continue;

                  // a modifier avec des objets
            		  m_Links top_link;
//            		  top_link.hit_id = topSP->second.hit_id();
//            		  top_link.x = x_topSP;
//            		  top_link.y = y_topSP;
//            		  top_link.z = z_topSP;
		              top_link.hitInfo = hit_topSP; // prt ?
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
		                { T diff_dydx = Diff_dydx (b_hits.hitInfo, hit_centralSP, t_hits.hitInfo);
            		      if (diff_dydx < ModuleTriplet->second.diff_dydx_min()  ||  diff_dydx > ModuleTriplet->second.diff_dydx_max()) continue;

  		                T diff_dzdr = Diff_dzdr (b_hits.hitInfo, hit_centralSP, t_hits.hitInfo);
            		      if ((diff_dzdr < ModuleTriplet->second.diff_dzdr_min()) || (diff_dzdr > ModuleTriplet->second.diff_dzdr_max())) continue;
// nloops++;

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
                      HitGraphContainer hit2_in_graph = hit_to_node.find (hit_centralSP.hit_id());

		                  if (hit2_in_graph == hit_to_node.end())
                  			{ v2 = G.add_node (hit_centralSP);
			                    G_true.add_node (hit_centralSP);
                  			  hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (hit_centralSP.hit_id(), v2));
      			            }
            		      else
                        v2 = hit2_in_graph->second;

                      vertex_type<T> v3;
		                  HitGraphContainer hit3_in_graph = hit_to_node.find (t_hits.hitInfo.hit_id());
                      if (hit3_in_graph == hit_to_node.end())
                        { v3 = G.add_node (t_hits.hitInfo);
                          G_true.add_node (t_hits.hitInfo);
                          hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (t_hits.hitInfo.hit_id(), v3));
                        }
                      else
                        v3 = hit3_in_graph->second;

                      //---------------------
                      // Graph creation: edge
                      //---------------------
                      // create an edge if it does not already exist
                      T dr_ct = R(t_hits.hitInfo) - R(hit_centralSP); //dR (hit_centralSP, t_hits.hitInfo);
                      T dz_ct = t_hits.hitInfo.z() - z_centralSP;

                      //HERE MODIF
                      if (!G.get_edge(v2,v3).second)
                        { edge<T> edg (t_hits.deta, t_hits.dphi, dr_ct, dz_ct);
                          G.add_edge (v2, v3, edg);
                        }

                      if (true_graph)
                        { std::cout << "---------------------- "  << G_true[v2].hit_id() << " / " << G_true[v3].hit_id() << std::endl;

//                          std::cout << hit_centralSP.particle_id() << std::endl;
//                          std::cout << v_hits.first->second << std::endl;
//                          std::cout << v_hits.second->second << std::endl;
//                          std::cout << "-------------------------------" << std::endl;
//                          int i = 0;
                          nloops++;
                          for (auto hits = v_hits.first; hits != v_hits.second; hits++)
                            { TThits.get(hits->second);
                              std::cout << "particleID vs hitID: " << hits->first << " / " << TThits.module_ID() << " / " << TThits.hit_id() << std::endl;
                            }
                          std::cout << std::endl;
//                            exit(0);
std::cout << "Gtrue.2nd = " << G_true.get_edge (v2, v3).second << std::endl;

                          if (!G_true.get_edge (v2, v3).second)
                            G_true.add_edge (v2, v3, true_edges_number, min_pt, min_N_hits, hit_centralSP, t_hits.hitInfo, v_hits, TThits, TTp);
                          else
                          { std::cout << "is segment = " << G_true[G_true.get_edge (v2, v3).first].is_segment_true() << std::endl;
                            if (G_true[G_true.get_edge (v2, v3).first].is_segment_true() == 0){ std::cout << G_true[G_true.get_edge (v2, v3).first].is_segment_true() << " : ";
                              //the edge exist already. As there are shared hits, let's check if the edge is a true one
                             G_true.modify_flag (v2, v3, true_edges_number, min_pt, min_N_hits, hit_centralSP, t_hits.hitInfo, v_hits, TThits, TTp);
                            }
                          }
//                          if (nloops==300) exit(0);
                        }
                                            std::cout << "endloop------------------\n";

//std::cout << ".";
                      ///////////////////////////////////////////////////////
                      ///////////////////BOTTOM TO CENTRAL///////////////////
                      ///////////////////////////////////////////////////////
                    
                      //----------------------
                      // Graph creation: nodes
                      //----------------------
                      //So far, I did not find a way to check if a node already exist based on the hit_id feature
                      //So I had to map the node vertex id to the hit id

                      vertex_type<T> v1;
                      HitGraphContainer hit1_in_graph = hit_to_node.find (b_hits.hitInfo.hit_id());
                      if (hit1_in_graph == hit_to_node.end())
                        { v1 = G.add_node (b_hits.hitInfo);
                          G_true.add_node (b_hits.hitInfo);
                          hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (b_hits.hitInfo.hit_id(), v1));
                        }
                      else
                        v1 = hit1_in_graph->second;

                      //v2 is already known

                      //---------------------
                      // Graph creation: edge
                      //---------------------
                      // create an edge if it does not already exist
                      T dr_bc = R(hit_centralSP) - R(b_hits.hitInfo); //  dR (b_hits.hitInfo, hit_centralSP); bug
                      T dz_bc = z_centralSP - b_hits.hitInfo.z();

                      // HERE MODIF
                      if (!G.get_edge (v1, v2).second)
                        { edge<T> edg (b_hits.deta, b_hits.dphi, dr_bc, dz_bc);
                          G.add_edge (v1, v2, edg);
                        }

                    if (true_graph)
//                        std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> v_hits = TThits.particleID_equal_range (hit_centralSP.particle_id()); // why repeated ? definir más arriba
                      if (!G_true.get_edge(v1, v2).second)
                        G_true.add_edge (v1, v2, true_edges_number, min_pt, min_N_hits, b_hits.hitInfo, hit_centralSP, v_hits, TThits, TTp);
                      else
                        if (!G_true[G_true.get_edge (v1, v2).first].is_segment_true())
                          //the edge exist already. As there are shared hits, let's check if the edge is a true one
                          G_true.modify_flag (v1, v2, true_edges_number, min_pt, min_N_hits, b_hits.hitInfo, hit_centralSP, v_hits, TThits, TTp);

		    /*
		    cout << "begin scoring" << endl;
                    /// Seeder scoring 

                    float Rcentrale = R(x_centralSP, y_centralSP);

                    float Ri    = 1./Rcentrale          ;
                    float ax    = x_centralSP*Ri           ;
                    float ay    = y_centralSP*Ri ;


                    float dxt  = t_hits.x-x_centralSP   ;
                    float dyt  = t_hits.y-y_centralSP   ;
                    float xt   = dxt*ax+dyt*ay ;
                    float yt   = dyt*ax-dxt*ay ;
                    float dxyt = xt*xt+yt*yt     ;
                    float r2t  = 1./dxyt      ;
                    float Ut   = xt*r2t        ;
                    float Vt   = yt*r2t        ;

                    float dxb  = b_hits.x-x_centralSP   ;
                    float dyb  = b_hits.y-y_centralSP   ;
                    float xb   = dxb*ax+dyb*ay ;
                    float yb   = dyb*ax-dxb*ay ;
                    float dxyb = xb*xb+yb*yb     ;
                    float r2b  = 1./dxyb      ;
                    float Ub   = xb*r2b        ;
                    float Vb   = yb*r2b        ;

                    float A   = (Vt-Vb)/ (Ut - Ub);
                    float B   = Vb-A*Ub;

                    float d0 = std::abs((A-B*Rcentrale)*Rcentrale);
                    float Q = 100. * d0 + (std::abs(b_hits.z0) - float(vector_top_links.size()) * 100.);
		    cout << "end scoring" << endl;
                 

                    if (G_true[boost::edge(v1, v2, G_true).first].is_segment_true == 1 && G_true[boost::edge(v2, v3, G_true).first].is_segment_true == 1){
                        th1d_seederScore_true->Fill(Q);
                        triplets_score_trueEdges.push_back(Q);
                    }else{
                        th1d_seederScore_false->Fill(Q);
                        triplets_score_fakeEdges.push_back(Q);
                    }
		    */

                } //end top vector SP loop
            } // end bottom vector SP loop
        } //end central SP loop
        //std::cout<<"\n true edges scores"<<std::endl;
        //for(auto& score : triplets_score_trueEdges) std::cout<<score<<std::endl;

        //std::cout<<"fake edges scores"<<std::endl;
        //for(auto& score : triplets_score_fakeEdges) std::cout<<score<<std::endl;
    	}  // endif loop_edges
    } // end loop over module triplet

    std::cout << event_id << " " << "There are " << G.num_edges() << " edges" << std::endl;
// to do
//    cout << ctx.eventNumber << " " << "There are " << true_edges_number << " true edges" << endl;
    std::cout << event_id << " " << "There are " << G.num_vertices() << " nodes" << std::endl;

    /*
    string out = "/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/out/test_seederScoring.root";
    TFile* rootFile = TFile::Open(out.c_str(), "RECREATE");
    rootFile->cd();
    th1d_seederScore_true->Write();
    th1d_seederScore_false->Write();
    rootFile->Close();
    */

    std::cout << event_id << " " << std::setprecision(20) << edges << std::endl;

    if (save_graph)
      { std::cout << "writing output to file " << output_dir << std::endl;
        std::cout << "filename = " << event_id << std::endl;

        G.save (event_id, output_dir);

        if (true_graph)
          G_true.save (event_id, output_dir);
      }

  end_main = clock();
  std::cout << "cpu time for GraphCreatorWriterModuleTriplet: " << (long double)(end_main-start_main)/CLOCKS_PER_SEC << std::endl;
  std::cout << "nb loops = " << nloops << std::endl;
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
