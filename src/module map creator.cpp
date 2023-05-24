/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_MODULE_MAP_CREATOR_CPP_
#define TRACKING_MODULE_MAP_CREATOR_CPP_

#include "module map creator.hpp"


//----------------------------------------------------------------------------------------
template <class T, class U>
module_map_creator<T,U>::module_map_creator (boost::program_options::variables_map& po_vm)
//----------------------------------------------------------------------------------------
{
  _input_dir = po_vm["input-dir"].as<std::string> ();
//  output_dir = po_vm["output-dir"].as<std::string> ();
//  true_graph = po_vm["give-true-graph"].as<bool> ();
  _module_map_dir = po_vm["input-module-map"].template as<std::string> ();
//  not_follow_electrons = po_vm["no-follow-electron"].as<bool> ();
  //  save_graph = po_vm["save-graph-on-disk"].as<bool> ();
  uint64_t min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
  T min_pt = po_vm["min-pt-cut"].as<T> ();
//  _phi_slice = po_vm["phi-slice"].as<bool> ();
//  _phi_slice_cut1 = po_vm["cut1-phi-slice"].as<T> ();
//  _phi_slice_cut2 = po_vm["cut2-phi-slice"].as<T> ();
//  _eta_region = po_vm["eta-region"].as<bool> ();
//  _eta_cut1 = po_vm["cut1-eta"].as<T> ();
//  _eta_cut2 = po_vm["cut2-eta"].as<T> ();

//  if (module_map_dir.empty()) throw std::invalid_argument ("Missing Module Map");

//  m_modMapTriplet.read_TTree (module_map_dir.c_str());

  std::cout << "#############" << "\n"
    << "Input options: "<< "\n"
    << "  #cut on pt = " << min_pt << "\n"
    << "  #cut on nhits = " << min_N_hits << "\n"
//    << " with cuts ? " << m_cfg.giveCutsValues << "\n"
    << std::endl;

/*
  std::string module_map_dir_output = "/sps/l2it/collard/MMTriplet_3hits_ptCut300MeV_events_0kto1_woutOverlapSP_particleInfo.out.root";
  m_modMapTriplet.save_TTree (module_map_dir_output);
  module_map_triplet<T> m_modMap2;
  m_modMap2.read_TTree (module_map_dir_output);
  if (m_modMapTriplet == m_modMap2) std::cout << "OK !!!!! YUPI" << std::endl;
*/

//  if (!m_modMapTriplet) throw std::runtime_error ("Cannot retrieve ModuleMap from " + module_map_dir);
//  event_id = "";
}

//---------------------------------------------------------------------------------------------
template <class T, class U>
void module_map_creator<T,U>::build (std::string hits_filename, std::string particles_filename)
//---------------------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_main, end_main;

  start_main = start = clock();

  _event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
  if (_event_id != boost::regex_replace (particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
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

  // loop on particles (faster - no particles set to 0 like in hits)
  for (int pID=0; pID<TTp.size(); pID++){
    TTp.get(pID);
    uint64_t particleID = TTp.particle_ID();
//    T pT = 0.001 * TTp.pT();
        std::cout << "PID = " << TTp.particle_ID() << std::endl;

    //----------
    // cut on pt
    //----------
    if (TTp.pT() < _min_pt) continue;

    //------------------------------------
    // cut on barcode (ignore secondaries)
    //------------------------------------
    if (TTp.barcode() > 200000) continue;

    //--------------------------------
    // Do we want to follow electron ?
    //--------------------------------
    if (not_follow_electrons)
      if (abs(TTp.pdgID()) == 11) continue;

    //-------------------------------------------------
    // Preselection on number of hits (at least 2 hits)
    //-------------------------------------------------
//    std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> HitRange = TThits.particleID_equal_range (particleID);
    std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> HitRange = HitsInfos.particleID_equal_range (particleID); // test on HitsInfo (should be faster)
    int size = distance (HitRange.first, HitRange.second);
    if (size < 2) continue; //remove particles leaving only one hit here (or no hit)

    //-------------------------
    // Split cluster management
    //-------------------------
    // it happens that two hits (or even more) belonging to the same particle are on the same module (i.e split clusters)
    // in that case, as the module map connect a module to another one, one of the hit is removed (the second)

    // sort the hits so that hit belonging to the same module are next to each other in the vector
    if (TTp.eta() > 4) continue;
    if (std::sqrt(TTp.vx()*TTp.vx() + TTp.vy()*TTp.vy()) > 260) continue;

    //--------------------
    // Module Map creation
    //--------------------

    for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> hit = HitRange.first; hit != HitRange.second; hit++){
      int it1 = hit->second;
      std::_Rb_tree_iterator<std::pair<const uint64_t, int>> next_hit, next_next_hit;
      next_next_hit = next_hit = hit;
      int it2 = (++next_hit)->second;
      if (next_hit == HitRange.second) break;

      int it3 = (++(++next_next_hit))->second;
      if (next_next_hit == HitRange.second) break;

      uint64_t module1 = TThits[it1].hit_id();
      uint64_t module2 = TThits[it2].hit_id();
      uint64_t module3 = TThits[it1].hit_id();
      const std::vector<uint64_t> module = {module1, module2, module3};

      _module_map_triplet.add_triplet_occurence (module, TThits, TTp);
    }

  }
}


#endif
