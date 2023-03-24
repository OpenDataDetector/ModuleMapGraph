/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_GRAPH_TRUE_CPP_
#define TRACKING_GRAPH_TRUE_CPP_

#include "graph true.hpp"

//---------------------------------------------
template <class T>
void graph_true<T>::add_node (const hit<T>& ht)
//---------------------------------------------
{
  vertex_type<T> v = boost::add_vertex (G);
  G[v].r() = R (ht.x(), ht.y());
  G[v].z() = ht.z();
  G[v].eta() = Eta (ht);
  G[v].phi() =  Phi (ht.x(), ht.y());
  G[v].hit_id() = ht.hit_id();
}


//---------------------------------------------------------------------------------------------------------------------------------------
template <class T>
void graph_true<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, int& n_edges, const T& minPt, const uint64_t& minNHits, hit<T>& h1, hit<T>& h2, 
  const std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, hit<T>>>, std::_Rb_tree_iterator<std::pair<const uint64_t, hit<T>>>>&  v_hits)
//---------------------------------------------------------------------------------------------------------------------------------------
//  inline int long ActsExamples::add_TrueEdge(vertex& v1, vertex& v2, int long n_true_edges, graph_true& G, float minPt, int minNHits, 
//                                    ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation h1,
//                                    ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation h2,
                                    //ActsExamples::Range<std::_Rb_tree_const_iterator<std::pair<const long int, std::vector<ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation> > > > v_hits)
{
  /*
    Add a true edge and its features (true boolean flag, pt, mask) 
  */

  edge_true_type<T> e;
  bool b;
  boost::tie(e, b) = boost::add_edge(v1, v2, G);
  G[e].mask_edge() = 1;
  G[e].is_segment_true() = 0;
  G[e].region() = define_region (h1, h2);

  if (h1.particle_id() == h2.particle_id() && std::abs(h1.particle_pdgId()) != 11)
    // check marginal particles
    if (!(std::abs(h1.eta_particle())>4 || std::sqrt(h1.vx()*h1.vx() + h1.vy()*h1.vy()) > 260))
//      for (auto& hits: v_hits) {
      for (std::_Rb_tree_iterator<std::pair<const uint64_t, hit<T>>> hits = v_hits.first; hits != v_hits.second; hits++) {
        if (std::sort(v_hits.first, v_hits.second)<3) break;
            for (size_t hh=0; hh<hits.second.size()-1;hh++){
                auto it1=hh;
                auto it2=hh+1;
                //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
                //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
                //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
                //A->B
                //B->D  
                //check standard successives hits on differents modules
                if (hits.second[it1].athena_moduleId == hits.second[it2].athena_moduleId) { //check if hits are on the same modules
                    //two successives hits are indeed on the same module
                    //find that B and C are on the same module
                    it2 = hh+2;  
                    //let's check if the edge seen is made of B and D
                    if (hits.second[it1].hit_id == h1.hit_id && hits.second[it2].hit_id == h2.hit_id) {
                        if (hits.second.size() -1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
                        if (h1.pt_particle >= minPt   && h1.barcode<200000 ) {
                            G[e].is_segment_true=1;
                            n_edges++;
                            
                        }else{
                            G[e].mask_edge=0;
                        }
                        G[e].pt_particle=h1.pt_particle;
                        break;
                    }
                }
                else if (hits.second[it1].hit_id == h1.hit_id && hits.second[it2].hit_id == h2.hit_id) {
                    if (h1.pt_particle >= minPt && h1.barcode<200000 ) {
                        G[e].is_segment_true=1;
                        n_edges++;
                        
                    }else{
                        G[e].mask_edge=0;
                    }
                    G[e].pt_particle=h1.pt_particle;
                    break;
                }
            }
        }  
//  return n_edges;
}


//---------------------------------------------------------------------------------------------------------------------------------------
template <class T>
void graph_true<T>::add_edge (const vertex_type<T>& v1, const vertex_type<T>& v2, int& n_edges, const T& minPt, const uint64_t& minNHits, hit<T>& h1, hit<T>& h2, 
  const std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>>&  v_hits, TTree_hits<T>& TThits, TTree_particles<T>& TTp)
//---------------------------------------------------------------------------------------------------------------------------------------
//  inline int long ActsExamples::add_TrueEdge(vertex& v1, vertex& v2, int long n_true_edges, graph_true& G, float minPt, int minNHits, 
//                                    ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation h1,
//                                    ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation h2,
                                    //ActsExamples::Range<std::_Rb_tree_const_iterator<std::pair<const long int, std::vector<ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation> > > > v_hits)
{
  /*
    Add a true edge and its features (true boolean flag, pt, mask) 
  */

  edge_true_type<T> e;
  bool b;
  boost::tie(e, b) = boost::add_edge(v1, v2, G);
  G[e].mask_edge() = 1;
  G[e].is_segment_true() = 0;
  G[e].region() = define_region (h1, h2);
  TTp.getID (h1.particle_id());
  T pT = 0.001 * TTp.pT();
//  std::cout << h1.particle_id() << " / " << h2.particle_id() << " / " << TTp.particle_ID() << " / " << TTp.pdgID() << std::endl;
//  std::cout << std::abs(TTp.eta()) << " " << std::sqrt(TTp.vx()*TTp.vx() + TTp.vy()*TTp.vy()) << std::endl;
//  std::cout << pT << " " << minPt << " " << TTp.barcode() << std::endl;


  if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11)
    // check marginal particles
    if (!(std::abs(TTp.eta())>4 || std::sqrt(TTp.vx()*TTp.vx() + TTp.vy()*TTp.vy()) > 260))
      {
        int size = std::distance (v_hits.first, v_hits.second);
        for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hits = v_hits.first; hits != v_hits.second; hits++)
          { //        if (std::sort(v_hits.first, v_hits.second)<3) break;
//            std::cout << size << std::endl;
            if (size < 3) break;
              //for (size_t hh=0; hh<size-1; hh++)
                { auto it1 = hits->second;
                  std::_Rb_tree_iterator<std::pair<const uint64_t, int>> next_hit = hits;
                  auto it2 = (++next_hit)->second;
//                  std::cout << TThits[it1].hit_id() << " / " << TThits[it2].hit_id() << std::endl;
                  //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
                  //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
                  //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
                  //A->B
                  //B->D  
                  //check standard successives hits on differents modules
                  if (TThits[it1].module_ID() == TThits[it2].module_ID())
                    { //check if hits are on the same modules
                      //two successives hits are indeed on the same module
                      //find that B and C are on the same module
                      it2 = (++next_hit)->second; //hh+2;

                      //let's check if the edge seen is made of B and D
                      if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                        { if (size - 1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
                          if (pT >= minPt   && TTp.barcode()<200000 )
                            { G[e].is_segment_true () = 1;
//                                                  std::cout << "GT = " << G[e].is_segment_true() << std::endl;
                              n_edges++;
                            }
                          else
                            G[e].mask_edge () = 0;
                          G[e].pT () = pT;
                          break;
                        }
                    }
                  else
                    if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                      { if (pT >= minPt && TTp.barcode() <200000 )
                          { G[e].is_segment_true () = 1;
//                                                  std::cout << "GT2 = " << G[e].is_segment_true() << std::endl;
                            n_edges++;
                          }
                        else
                          G[e].mask_edge () = 0;
                        G[e].pT () = pT;
                        break;
                    } 
            } 
        }
      }
//  return n_edges;
}


//---------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
void graph_true<T>::modify_flag (vertex_type<T>& v1, vertex_type<T>& v2, int& n_true_edges, const T& minPt, const uint64_t& minNHits, const hit<T>& h1,  const hit<T>& h2,
  const std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>>&  v_hits, TTree_hits<T>& TThits, TTree_particles<T>& TTp)
//---------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  /*
  Check if an existing edge is a true one
  */
  TTp.getID (h1.particle_id());
  uint64_t id1 = h1.hit_id();
  uint64_t id2 = h2.hit_id();
//  if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11) std::cout <<"OK\n";
//  std::cout << h1.particle_id() << " / " << h2.particle_id() << std::endl;

  if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11)
    if (!(std::abs(TTp.eta())>4) || (std::sqrt(TTp.vx() * TTp.vx() + TTp.vy() * TTp.vy()) > 260))
//      for (auto& hits: v_hits) {
      for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hits = v_hits.first; hits != v_hits.second; hits++)
        { int size = std::distance (v_hits.first, v_hits.second);
//        std::cout << "start\n";
          if (size < 3) break;
          for (size_t hh=0; hh<size-1; hh++)
            { auto it1 = hh;
              auto it2 = hh + 1;
              //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
              //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
              //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
              //A->B
              //B->D  
              //check standard successives hits on differents modules
//  std::cout << TThits[it1].hit_id() << ", " << TThits[it2].hit_id() << std::endl;
              if (TThits[it1].module_ID() == TThits[it2].module_ID())
                { //check if hits are on the same modules
                  //two successives hits are indeed on the same module
                  //find that B and C are on the same module
                 it2 = hh + 2;
                  //let's check if the edge seen is made of B and D
                if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                  { if (size-1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
                    if (TTp.pT() >= minPt   && TTp.barcode() < 200000)
                      { G[get_edge(v1, v2).first].is_segment_true() = 1;
//                      std::cout << "GT = " << G[get_edge(v1, v2).first].is_segment_true() << std::endl;
                        n_true_edges++;
                      }
                    else
                      G[get_edge(v1, v2).first].mask_edge() = 0;
                    break;
                  }
                }
              else
                if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                  { if (TTp.pT() >= minPt && TTp.barcode() < 200000 )
                      { G[get_edge(v1, v2).first].is_segment_true() = 1;
//                        std::cout << "GT2 = " << G[get_edge(v1, v2).first].is_segment_true() << std::endl;
                        n_true_edges++;
                      }  
                    else
                      G[boost::edge(v1, v2, G).first].mask_edge() = 0;
                    break;
                  }   
              }
          }
}


//-----------------------------------------------------------------------------------
template <class T>
void graph_true<T>::save (const std::string& event_id, const std::string& output_dir)
//-----------------------------------------------------------------------------------
{
  boost::dynamic_properties dp (boost::ignore_other_properties);

  //edge
  dp.property("is_segment_true", boost::get (&edge_true<T>::_is_segment_true, G));
//    dp.property("pt_particle", boost::get(&EdgePropertyTrue::pt_particle, G));
//    dp.property("mask_edge", boost::get(&EdgePropertyTrue::mask_edge, G));
//    dp.property("region", boost::get(&EdgePropertyTrue::region, G));
    //node
//    dp.property("r", boost::get(&VertexPropertyTrue::r, G));
//    dp.property("phi", boost::get(&VertexPropertyTrue::phi, G));
//    dp.property("z", boost::get(&VertexPropertyTrue::z, G));
//    dp.property("hit_id", boost::get(&VertexPropertyTrue::hit_id, G));
//    dp.property("pt_particle", boost::get(&VertexPropertyTrue::pt_particle, G));
//    dp.property("eta", boost::get(&VertexPropertyTrue::eta, G));
    //dp.property("index", boost::get(&VertexPropertyTrue::index, G)); //not set yet

    std::string filename = "/event" + event_id + "_TARGET.txt";
    std::string path_SaveGraphs = output_dir + filename;
    std::fstream outGraph_TRUE (path_SaveGraphs,std::ios::out);
    boost::write_graphml (outGraph_TRUE, G, dp, true);
    outGraph_TRUE.close();
}


#endif
