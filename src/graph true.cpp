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
  std::cout << G[v].r() << std::endl << std::endl;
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

  if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11)
    // check marginal particles
    if (!(std::abs(TTp.eta())>4 || std::sqrt(TTp.vx()*TTp.vx() + TTp.vy()*TTp.vy()) > 260))
//      for (auto& hits: v_hits) {
      for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hits = v_hits.first; hits != v_hits.second; hits++)
        { //        if (std::sort(v_hits.first, v_hits.second)<3) break;
          int size = std::distance (v_hits.first, v_hits.second);
          if (size < 3) break;
            for (size_t hh=0; hh<size-1;hh++)
              {
                auto it1=hh;
                auto it2=hh+1;
///                int p = TTp.find_particle(TThits[it1].particle_ID());
///                TTp.get(p);
                //There is a possibility that two successives hits of a particles are on the same silicon module,du to clustering effect.
                //In such case, one must be carefull of how to flag a connection as true as the module map only connect one module to another one.
                //Taken A->B->C->D four hits of a particle, with B and C on the same module, the true connection must be:
                //A->B
                //B->D  
                //check standard successives hits on differents modules
                if (TThits[it1].module_ID() == TThits[it2].module_ID()) { //check if hits are on the same modules
                    //two successives hits are indeed on the same module
                    //find that B and C are on the same module
                    it2 = hh+2;

                    //let's check if the edge seen is made of B and D
                    if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                      { if (size - 1 < minNHits) break; //in that case we need to be sure that by removing C the particle still leave 3 hits in the detector
                        if (TTp.pT() >= minPt   && TTp.barcode()<200000 )
                          { G[e].is_segment_true () = 1;
                            n_edges++;
                          }
                        else
                          G[e].mask_edge () = 0;
                        G[e].pT () = TTp.pT();
                        break;
                    }
                }
                else
                  if (TThits[it1].hit_id() == h1.hit_id() && TThits[it2].hit_id() == h2.hit_id())
                    { if (TTp.pT() >= minPt && TTp.barcode() <200000 )
                        { G[e].is_segment_true () = 1;
                          n_edges++;
                        }
                      else
                        G[e].mask_edge () = 0;
                      G[e].pT () = TTp.pT ();
                      break;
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

  if (h1.particle_id() == h2.particle_id() && std::abs(TTp.pdgID()) != 11)
    if (!(std::abs(TTp.eta())>4) || (std::sqrt(TTp.vx() * TTp.vx() + TTp.vy() * TTp.vy()) > 260))
//      for (auto& hits: v_hits) {
      for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hits = v_hits.first; hits != v_hits.second; hits++)
        { int size = std::distance (v_hits.first, v_hits.second);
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
                        n_true_edges++;
                      }  
                    else
                      G[boost::edge(v1, v2, G).first].mask_edge() = 0;
                    break;
                  }   
              }
          }
}

#endif
