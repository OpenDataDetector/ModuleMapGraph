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
  boost::tie(e, b) = boost::add_edge (v1, v2, G);
  G[e].mask_edge() = 1;
  G[e].is_segment_true() = 0;
  G[e].region() = define_region (h1, h2);
//  G[e].pT () = 0;
  TTp.getID (h1.particle_id());
  T pT = 0.001 * TTp.pT();
//std::cout << G[v1].pt_particle() << std::endl;
//std::cout << G[v2].pt_particle() << std::endl;
 // std::cout << "node.pt_particle = " << boost::get (&vertex_true<T>::_pt_particle, G) << std::endl;
//  exit(0);
  std::cout << "+\n";
  std::cout << "TAG mask edge = " << G[e].mask_edge() <<std::endl;
//  std::cout << "----------------------------------------------------------------------------------" << std::endl;
//  std::cout << h1.particle_id() << " / " << h2.particle_id() << " / " << TTp.particle_ID() << " / " << TTp.pdgID() << std::endl;
//  std::cout << std::abs(TTp.eta()) << " " << std::sqrt(TTp.vx()*TTp.vx() + TTp.vy()*TTp.vy()) << std::endl;
//  std::cout << pT << " " << minPt << " " << TTp.barcode() << std::endl;

  if (std::distance (v_hits.first, v_hits.second) > 2)
    if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11)
    // check marginal particles
      if (std::abs(TTp.eta()) <= 4  &&  std::sqrt(TTp.vx()*TTp.vx() + TTp.vy()*TTp.vy()) <= 260)
        for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hit = v_hits.first; hit != v_hits.second; hit++)
          { //        if (std::sort(v_hits.first, v_hits.second)<3) break;
            int it1 = hit->second;
            std::_Rb_tree_iterator<std::pair<const uint64_t, int>> next_hit = hit;
            int it2 = (++next_hit)->second;
            if (next_hit == v_hits.second) break;

//            std::cout << TThits[it1].hit_id() << " " << TThits[it2].hit_id() << std::endl;
//            std::cout << TThits[it1].module_ID() << " / " << TThits[it2].module_ID() << std::endl;
//                  std::cout << TThits[it1].hit_id() << " / " << TThits[it2].hit_id() << std::endl;
                  //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
                  //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
                  //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
                  //A->B
                  //B->D  
                  //check standard successives hits on differents modules
///                  if (TThits[it1].module_ID() == TThits[it2].module_ID())
///                    { //check if hits are on the same modules
///                      //two successives hits are indeed on the same module
///                      //find that B and C are on the same module
///                      it2 = (++next_hit)->second; //hh+2;
///
///                      //let's check if the edge seen is made of B and D
///                      if (TThits[it1].hit_id() == h1.hit_id()  &&  TThits[it2].hit_id() == h2.hit_id())
///                        { if (size - 1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
///                          if (pT >= minPt   && TTp.barcode()<200000 )
///                            { G[e].is_segment_true () = 1;
///                              std::cout << "GT = " << G[e].is_segment_true() << std::endl;
///                              n_edges++;
///                            }
///                          else
///                            G[e].mask_edge () = 0;
///                          G[e].pT () = pT;
///                          break;
///                        }
///                    }
///                  else
            if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
              { if (pT >= minPt && TTp.barcode () <200000)
                  { G[e].is_segment_true () = 1;
                    std::cout << "TAG segment = " << G[e].is_segment_true() << std::endl;
                    std::cout << loops++ << " / " << h1.hit_id() << " / " << h2.hit_id () << std::endl;
                    n_edges++;
//              std::cout << "TAG segment = " << G[e].is_segment_true() <<std::endl;
//              exit(0);
                  }
                else
                  { G[e].mask_edge () = 0;
                    std::cout << "TAG edge = " << G[e].mask_edge() <<std::endl;
                  }
std:: cout << "XXXXXXXXXXXXXXXXXXXXXX\n";
                G[e].pT () = pT;
                std::cout << "values = " << minPt << " / " << pT << " / " << TTp.barcode() << std::endl;
//                        std::cout << "TAG pT = " << G[e].pT() <<std::endl;
//              exit(0);
                break;
              }
          }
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
//  uint64_t id1 = h1.hit_id();
//  uint64_t id2 = h2.hit_id();
  T pT = 0.001 * TTp.pT();
//  if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11) std::cout <<"OK\n";
  std::cout << "modify flag " << h1.particle_id() << " / " << h2.particle_id() << " / " << std::endl;
//  std::cout << "mask distance = " << std::distance (v_hits.first, v_hits.second) << std::endl;
//std::cout << "vhits.particleID = " << v_hits.first->first << " /  " << v_hits.first->second << std::endl;
//std::cout << G[v1].pt_particle() << std::endl;
//std::cout << G[v2].pt_particle() << std::endl;
//exit(0);
// 242327 / 245245
  if (std::distance (v_hits.first, v_hits.second) > 2)
    if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11)
      if ((std::abs(TTp.eta()) <= 4) && (std::sqrt(TTp.vx() * TTp.vx() + TTp.vy() * TTp.vy()) <= 260))
        for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hit = v_hits.first; hit != v_hits.second; hit++)
          { std::_Rb_tree_iterator<std::pair<const uint64_t, int>> next_hit = hit;
            int it1 = hit->second;
            int it2 = (++next_hit)->second;
            if (next_hit == v_hits.second) break;
            std::cout << TThits[it1].hit_id() << " " << TThits[it2].hit_id() << std::endl;
//            std::cout << hit->first << ": " << hit->second << " / " << it1 << " / " << it2 << std::endl;
//              int it1 = nhit->second;
//              std::_Rb_tree_iterator<std::pair<const uint64_t, int>> next_nhit = nhit;
//              int it2 = (++next_nhit)->second;
            //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
            //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
            //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
            //A->B
            //B->D  
              //check standard successives hits on differents modules
//  std::cout << TThits[it1].hit_id() << ", " << TThits[it2].hit_id() << std::endl;
///              if (TThits[it1].module_ID() == TThits[it2].module_ID())
///                { //check if hits are on the same modules
                  //two successives hits are indeed on the same module
                  //find that B and C are on the same module
///                 it2 = hh + 2;
///                 exit(0);
//                it2 = (++next_nhit)->second;
                  //let's check if the edge seen is made of B and D
///                if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
///                  { // if (size-1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
///                    if (TTp.pT() >= minPt   && TTp.barcode() < 200000)
///                      { G[get_edge(v1, v2).first].is_segment_true() = 1;
//                      std::cout << "GT = " << G[get_edge(v1, v2).first].is_segment_true() << std::endl;
///                        n_true_edges++;
///                      }
///                    else
///                      G[get_edge(v1, v2).first].mask_edge() = 0;
///                    break;
///                  }
///                }
///              else
                if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                  { std::cout << "mask h1 / h2 : " << h1.hit_id() << " / " << h2.hit_id () << std::endl;
                    std::cout << "mask " << pT << " / " << minPt << " | " << TTp.barcode() << std::endl;
                    if (pT >= minPt && TTp.barcode() < 200000)
                      { G[get_edge(v1, v2).first].is_segment_true() = 1;
//                        std::cout << loops << " / " << h1.hit_id() << " / " << h2.hit_id () << std::endl;
                        std::cout << "TAG edge modify = " << G[get_edge(v1, v2).first].is_segment_true() << std::endl;
                        n_true_edges++;
                      }  
                    else
                    {
                      G[get_edge(v1, v2).first].mask_edge() = 0;
                      std::cout << "TAG mask modify = " <<  G[boost::edge(v1, v2, G).first].mask_edge() << std::endl;
                    }
                    break;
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
  dp.property ("is_segment_true", boost::get (&edge_true<T>::_is_segment_true, G));
  dp.property ("pt_particle", boost::get (&edge_true<T>::_pt_particle, G));
  dp.property ("mask_edge", boost::get (&edge_true<T>::_mask_edge, G));
  dp.property ("region", boost::get (&edge_true<T>::_region, G));

    //node
  dp.property ("r", boost::get (&vertex_true<T>::_r, G));
  dp.property ("phi", boost::get (&vertex_true<T>::_phi, G));
  dp.property ("z", boost::get (&vertex_true<T>::_z, G));
  dp.property ("hit_id", boost::get (&vertex_true<T>::_hit_id, G));
  dp.property ("pt_particle", boost::get (&vertex_true<T>::_pt_particle, G));
  dp.property ("eta", boost::get (&vertex_true<T>::_eta, G));
//  dp.property ("index", boost::get (&vertex_true<T>::index, G)); //not set yet

    std::string filename = "/event" + event_id + "_TARGET.txt";
    std::string path_SaveGraphs = output_dir + filename;
    std::fstream outGraph_TRUE (path_SaveGraphs,std::ios::out);
    boost::write_graphml (outGraph_TRUE, G, dp, true);
    outGraph_TRUE.close();
}


#endif
