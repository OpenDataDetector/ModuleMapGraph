/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "graph_creator.hpp"

//------------------------------------------------------------------------------
template <class T, class U>
graph_creator<T,U>::graph_creator (boost::program_options::variables_map& po_vm)
//------------------------------------------------------------------------------
{
  _events_dir = po_vm["input-dir"].as<std::string> () + "/";
  _output_dir = po_vm["output-dir"].as<std::string> ();
  _true_graph = po_vm["give-true-graph"].as<bool> ();
  _module_map_dir = po_vm["input-module-map"].template as<std::string> ();
  _save_graph_graphml = po_vm["save-graph-on-disk-graphml"].as<bool> ();
  _save_graph_npz = po_vm["save-graph-on-disk-npz"].as<bool> ();
  _save_graph_pyg = po_vm["save-graph-on-disk-pyg"].as<bool> ();
  _min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
  _min_pt = po_vm["min-pt-cut"].as<T> ();
  _max_pt = po_vm["max-pt-cut"].as<T> ();
  _phi_slice = po_vm["phi-slice"].as<bool> ();
  _phi_slice_cut1 = po_vm["cut1-phi-slice"].as<T> ();
  _phi_slice_cut2 = po_vm["cut2-phi-slice"].as<T> ();
  _eta_region = po_vm["eta-region"].as<bool> ();
  _eta_cut1 = po_vm["cut1-eta"].as<T> ();
  _eta_cut2 = po_vm["cut2-eta"].as<T> ();
  _strip_hit_pair = po_vm["strip-hit-pair"].as<bool> ();
  _extra_features = po_vm["extra-features"].as<bool> ();

  if (_strip_hit_pair) {
    _strip_module_DB = strip_module_DB<data_type2> (po_vm["input-strip-modules"].as<std::string> ());
    _extra_features = true;
  }

  if (_module_map_dir.empty()) throw std::invalid_argument ("Missing Module Map");

  _module_map_triplet.read_TTree (_module_map_dir.c_str());
  if (!_module_map_triplet) throw std::runtime_error ("Cannot retrieve ModuleMap from " + _module_map_dir);

  // log all hits events filenames
  std::string log_hits_filenames = "events-hits.txt";
  std::string cmd_hits = "ls " + _events_dir + "|grep event |grep hits.* > " + log_hits_filenames;
  system (cmd_hits.c_str());
  cmd_hits = "ls " + _events_dir + "|grep event |grep truth.* >> " + log_hits_filenames;
  system (cmd_hits.c_str());

  // log all particles events filenames
  std::string log_particles_filenames = "events-particles.txt";
  std::string cmd_particles = "ls " + _events_dir + "|grep event |grep particles.* > " + log_particles_filenames;
  system (cmd_particles.c_str());

  // open files containing events filenames
  std::ifstream h_file (log_hits_filenames);
  if (h_file.fail()) throw std::invalid_argument ("Cannot open file " + log_hits_filenames);
  std::ifstream p_file (log_particles_filenames);
  if (p_file.fail()) throw std::invalid_argument ("Cannot open file " + log_particles_filenames);

  std::string hits_filename, particles_filename;
  h_file >> hits_filename;
  p_file >> particles_filename;

  int i=0;
  for (; !h_file.eof() && !p_file.eof(); i++) {
    build (hits_filename, particles_filename);

    h_file >> hits_filename;
    p_file >> particles_filename;
  }

  h_file.close();
  p_file.close();

/*
  std::string _module_map_dir_output = "/sps/l2it/collard/MMTriplet_3hits_ptCut300MeV_events_0kto1_woutOverlapSP_particleInfo.out.root";
  _module_map_triplet.save_TTree (_module_map_dir_output);
  module_map_triplet<T> m_modMap2;
  m_modMap2.read_TTree (_module_map_dir_output);
  if (_module_map_triplet == m_modMap2) std::cout << "OK !!!!! YUPI" << std::endl;
*/
}


//----------------------------------------------------------------------------------------
template <class T, class U>
void graph_creator<T,U>::build (std::string hits_filename, std::string particles_filename)
//----------------------------------------------------------------------------------------
{
  clock_t start, end;
  clock_t start_main, end_main;
  clock_t start_doublets, end_doublets;
  clock_t start_triplets, end_triplets;

  start_main = start = clock();

  std::string event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
  if (event_id != boost::regex_replace (particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
    throw std::invalid_argument ("hits and particules file are not part of the same event");
  std::stringstream ID;
  ID << event_id;
  int eventID = 0;
  ID >> eventID;

  // load event hits
  hits<T> hit_pts (_extra_features);  // define in class data ?
  TTree_hits<T> TThits (_extra_features);
  std::filesystem::path hits_path = hits_filename;
  if (hits_path.extension () == ".csv")
    { hit_pts.read_csv (_events_dir, hits_filename);
      TThits = hit_pts;
    }
  else if (hits_path.extension () == ".root")
    TThits.read (_events_dir + hits_filename);
  else throw std::invalid_argument ("unknow extension for hit file: " + hits_filename);

  // load event particles
  particles<T> p;
  TTree_particles<T> TTp;
  std::filesystem::path particles_path = particles_filename;
  if (particles_path.extension () == ".csv")
    { p.read_csv (_events_dir, particles_filename);
      TTp = p;
    }
  else if (particles_path.extension () == ".root")
    TTp.read (_events_dir + particles_filename);
  else throw std::invalid_argument ("unknow extension for particles file: " + particles_filename);

//  using HitGraphContainer = boost::unordered::iterator_detail::iterator<boost::unordered::detail::ptr_node <std::pair<const uint64_t, int> > >;
  using HitGraphContainer = boost::unordered::unordered_map<long unsigned int, int>::iterator;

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


int nloops = 0;
int nb_connexions = 0;
int nb_kills = 0;
int nb_pass = 0;

// temporary multimap for tests
  std::multimap <std::vector<uint64_t>, int> MMD;
  int loop = 0;
  int MMD_size = _module_map_triplet.map_doublet().size();
  module_doublet<T> *MD = new module_doublet<T> [MMD_size];

  for (std::pair<std::vector<uint64_t>, module_doublet<T>> ModuleDoublet : _module_map_triplet.map_doublet()) {
    MMD.insert (std::pair<std::vector<uint64_t>, int> (ModuleDoublet.first, loop));
    MD[loop] = ModuleDoublet.second;
    loop++;
  }
  std::vector<int> *M1_SP, *M2_SP;
  M1_SP = new std::vector<int> [MMD_size];
  M2_SP = new std::vector<int> [MMD_size];
// end of temporary part

  // ---------------------------------------------
  // loop over module doublets to kill connections
  // ---------------------------------------------

  std::multimap<std::vector<uint64_t>, std::vector<int>> hit_pair_survivors;
  std::multimap<std::vector<uint64_t>, int> new_hit_pair_survivors;
  //std::map<int, std::vector<int>> M1_SP, M2_SP;
  int nb_elements = 0;
  std::vector<int> positions, vSP1, vSP2;
  std::vector<geometric_cuts<T>> cuts;

  start_doublets = clock();
//  for (std::pair<std::vector<uint64_t>, module_doublet<T>> ModuleDoublet : _module_map_triplet.map_doublet()) {
  for (std::pair<std::vector<uint64_t>, int> ModuleDoublet : MMD) {
    uint64_t module1 = ModuleDoublet.first[0];
    uint64_t module2 = ModuleDoublet.first[1];
    std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> hits1 = TThits.moduleID_equal_range (module1);
    std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> hits2 = TThits.moduleID_equal_range (module2);
//    uint64_t nb_hits1 = std::distance(hits1.first, hits1.second);
//    uint64_t nb_hits2 = std::distance(hits2.first, hits2.second);

    //loop over module1 SP
    for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> SPi_mod1 = hits1.first; SPi_mod1 != hits1.second; SPi_mod1++) {
      bool new_module = false;
      int SP1 = SPi_mod1->second;
      TThits.get (SP1);
      uint64_t SP1_hitID = TThits.hit_id();
//              if (_true_graph) v_hits = HitsInfos.particleID_equal_range (TThits.particle_ID());

      std::vector<struct m_Links> vector_links;

      T phi_SP1 = TThits.Phi();
      T eta_SP1 = TThits.Eta();

      if (_phi_slice && (phi_SP1 > _phi_slice_cut2 || phi_SP1 < _phi_slice_cut1)) continue;
     	if (_eta_region && (eta_SP1 > _eta_cut2 || eta_SP1 < _eta_cut1)) continue;

      // loop over module2 SP
      std::vector<int> vSP1, vSP2;
      int nloops = 0;
      for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> SPi_mod2 = hits2.first; SPi_mod2 != hits2.second; SPi_mod2++) {
        nb_connexions++;
        int SP2 = SPi_mod2->second;
        TThits.get (SP2);
        T phi_SP2 = TThits.Phi();
		    T eta_SP2 = TThits.Eta();

        if (_phi_slice && (phi_SP2 > _phi_slice_cut2 || phi_SP2 < _phi_slice_cut1)) continue;
        if (_eta_region && (eta_SP2 > _eta_cut2 || eta_SP2 < _eta_cut1)) continue;

        //applied cuts
        geometric_cuts<T> cuts_bc (TThits, SP1, SP2);
//        if (cuts_bc.d_phi() < ModuleDoublet.second.dphi_min() || cuts_bc.d_phi() > ModuleDoublet.second.dphi_max() ||
//           (cuts_bc.z0() < ModuleDoublet.second.z0_min() || cuts_bc.z0() > ModuleDoublet.second.z0_max()) ||
//   		     (cuts_bc.d_eta() < ModuleDoublet.second.deta_min() || cuts_bc.d_eta() > ModuleDoublet.second.deta_max()) ||
//   		     (cuts_bc.phi_slope() < ModuleDoublet.second.phi_slope_min() || cuts_bc.phi_slope() > ModuleDoublet.second.phi_slope_max())) continue;
        if (cuts_bc.d_phi() < MD[ModuleDoublet.second].dphi_min() || cuts_bc.d_phi() > MD[ModuleDoublet.second].dphi_max() ||
            cuts_bc.z0() < MD[ModuleDoublet.second].z0_min() || cuts_bc.z0() > MD[ModuleDoublet.second].z0_max() ||
   		      cuts_bc.d_eta() < MD[ModuleDoublet.second].deta_min() || cuts_bc.d_eta() > MD[ModuleDoublet.second].deta_max() ||
   		      cuts_bc.phi_slope() < MD[ModuleDoublet.second].phi_slope_min() || cuts_bc.phi_slope() > MD[ModuleDoublet.second].phi_slope_max()) continue;
        nb_pass++;
        new_module = true;

//        hit_pair_survivors.insert (std::pair<std::vector<uint64_t>, std::vector<int>> (std::vector<uint64_t> {module1, module2}, std::vector<int> {SP1, SP2}));
//        if (!nloops) {
//          M1_SP.insert (std::pair<int, std::vector<int>> (nb_elements, std::vector<int> {SP1}));
//          M2_SP.insert (std::pair<int, std::vector<int>> (nb_elements, std::vector<int> {SP2}));
//        }
//        else {
//          M1_SP.find(nb_elements)->second.push_back (SP1);
//          M2_SP.find(nb_elements)->second.push_back (SP2);
//        }
        nloops++;
        M1_SP[ModuleDoublet.second].push_back (SP1);
        M2_SP[ModuleDoublet.second].push_back (SP2);
//        vSP2.push_back (SP2);
//        hit_pair_survivors.insert (std::pair<std::vector<uint64_t>, std::vector<int>> (std::vector<uint64_t> {module1, module2}, std::vector<int> {SP1, SP2}));

//          new_hit_pair_survivors.insert (std::pair<std::vector<uint64_t>, int> (std::vector<uint64_t> {module1, module2}, nb_pass));
//          vSP2.push_back (SP2);
//          cuts.push_back (cuts_bc);
      }
      nb_elements++;
//      if (new_module) new_hit_pair_survivors.insert (std::pair<std::vector<uint64_t>, int> (std::vector<uint64_t> {module1, module2}, nb_elements));
//      positions.push_back (++nb_elements);
//      M1_SP.insert (std::pair<int, std::vector<int>> (nb_elements, vSP1));
//      M2_SP.insert (std::pair<int, std::vector<int>> (nb_elements, vSP2));
    }
  }

  end_doublets = clock();
  std::cout << "cpu time for doublets loop: " << (long double)(end_doublets-start_doublets)/CLOCKS_PER_SEC << std::endl;
  std::cout << green << "nb connexions = " << nb_connexions << reset;
  nb_kills = nb_connexions - nb_pass;
  std::cout << "nb pass = " << nb_pass << std::endl;
  std::cout << red << "nb kills = " << nb_kills << reset;
  std::cout << blue << "% kills = " << 100. * (T) nb_kills / (T) nb_connexions << reset;
  std::cout << blue << "% pass = " << 100. * (T) nb_pass / (T) nb_connexions << reset;

  nb_connexions = nb_pass = nb_kills = 0;

  // -------------------------
  // loop over module triplets
  // -------------------------

  start_triplets = clock();
  for (std::pair<std::vector<uint64_t>, module_triplet<T,U>> ModuleTriplet : _module_map_triplet.map_triplet()) {
    uint64_t module1 = ModuleTriplet.first[0];
    uint64_t module2 = ModuleTriplet.first[1];
    uint64_t module3 = ModuleTriplet.first[2];

    std::vector<uint64_t> modules12 {ModuleTriplet.first[0], ModuleTriplet.first[1]};
    std::vector<uint64_t> modules23 {ModuleTriplet.first[1], ModuleTriplet.first[2]};
//    std::pair<std::_Rb_tree_iterator<std::pair<const std::vector<uint64_t>, std::vector<int>>>, std::_Rb_tree_iterator<std::pair<const std::vector<uint64_t>, std::vector<int>>>> hits_M1_M2 = hit_pair_survivors.equal_range (modules12);
//    std::pair<std::_Rb_tree_iterator<std::pair<const std::vector<uint64_t>, std::vector<int>>>, std::_Rb_tree_iterator<std::pair<const std::vector<uint64_t>, std::vector<int>>>> hits_M2_M3 = hit_pair_survivors.equal_range (modules23);
    std::vector<int> hits_M1 = M1_SP[MMD.find(modules12)->second];
    std::vector<int> hitsM2_M1_M2 = M2_SP[MMD.find(modules12)->second];
    std::vector<int> hitsM2_M2_M3 = M1_SP[MMD.find(modules23)->second];
    std::vector<int> hits_M3 = M2_SP[MMD.find(modules23)->second];
//    std::vector<int> hits_M2;

//    std::vector<int> hits_M3 = M2_SP[MMD.find(modules23)->second];
//    std::vector<int> hits_M2;

    if (hitsM2_M1_M2.size() || hitsM2_M2_M3.size()) {
     	std::multimap<int, std::vector<struct m_Links>> top_links;
      std::multimap<int, std::vector<struct m_Links>> bottom_links;
      std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> v_hits;

//      std::set_intersection (hitsM2_M1_M2.begin(), hitsM2_M1_M2.end(), hitsM2_M2_M3.begin(), hitsM2_M2_M3.end(), hits_M2.begin());
      for (int i=0; i<hitsM2_M1_M2.size(); i++) {
        std::vector<int>::iterator it = find (hitsM2_M2_M3.begin(), hitsM2_M2_M3.end(), hitsM2_M1_M2[i]);
        if (it == hitsM2_M2_M3.end()) continue;
        int SP1 = hits_M1[i];
        int SP2 = hitsM2_M1_M2[i];
        geometric_cuts<T> cuts_bc (TThits, SP1, SP2);
        if (cuts_bc.d_phi() < ModuleTriplet.second.modules12().dphi_min() || cuts_bc.d_phi() > ModuleTriplet.second.modules12().dphi_max() ||
            cuts_bc.z0() < ModuleTriplet.second.modules12().z0_min() || cuts_bc.z0() > ModuleTriplet.second.modules12().z0_max() ||
   		      cuts_bc.d_eta() < ModuleTriplet.second.modules12().deta_min() || cuts_bc.d_eta() > ModuleTriplet.second.modules12().deta_max() ||
   		      cuts_bc.phi_slope() < ModuleTriplet.second.modules12().phi_slope_min() || cuts_bc.phi_slope() > ModuleTriplet.second.modules12().phi_slope_max()) continue;

        // look for common hits on M2 module between M1-M2 and M2-M3
        if (it != hitsM2_M2_M3.end()) {
          for (int j = distance (hitsM2_M2_M3.begin(), it); j<hits_M3.size() && hitsM2_M2_M3[j]==SP2; j++) {
            int SP3 = hits_M3[j];
            nb_connexions++;

            geometric_cuts<T> cuts_ct (TThits, SP2, SP3);
     	  	  if (cuts_ct.d_phi() < ModuleTriplet.second.modules23().dphi_min() || cuts_ct.d_phi() > ModuleTriplet.second.modules23().dphi_max()) continue;
            if (cuts_ct.z0() < ModuleTriplet.second.modules23().z0_min() || cuts_ct.z0() > ModuleTriplet.second.modules23().z0_max()) continue;
            if (cuts_ct.d_eta() < ModuleTriplet.second.modules23().deta_min() || cuts_ct.d_eta() > ModuleTriplet.second.modules23().deta_max()) continue;
     		    if (cuts_ct.phi_slope() < ModuleTriplet.second.modules23().phi_slope_min() || cuts_ct.phi_slope() > ModuleTriplet.second.modules23().phi_slope_max()) continue;

            // cuts on dy_dx and dy_dz
		        T diff_dydx = Diff_dydx (TThits, SP1, SP2, SP3);
            if (diff_dydx < ModuleTriplet.second.diff_dydx_min()  ||  diff_dydx > ModuleTriplet.second.diff_dydx_max()) continue;
            T diff_dzdr = Diff_dzdr (TThits, SP1, SP2, SP3);
  		      if ((diff_dzdr < ModuleTriplet.second.diff_dzdr_min()) || (diff_dzdr > ModuleTriplet.second.diff_dzdr_max())) continue;

   		      /////Graph creation
 	  	      /// 2 edges to add: bottom -> central and central -> top  
            /// 3 nodes to add: v1 -> v2 -> v3
   		      ///////////////////////////////////////////////////////
            ///////////////////CENTRAL TO TOP//////////////////////
            ///////////////////////////////////////////////////////

   		      //----------------------
            // Graph creation: nodes
            //----------------------
            // So far, I did not find a way to check if a node already exist based on the hit_id feature
   		      // So I had to map the node vertex id to the hit id

            TThits.get (SP2);
   		      vertex_type<T> v2;
            HitGraphContainer hit2_in_graph = hit_to_node.find (TThits.hit_id());

            if (hit2_in_graph == hit_to_node.end()) {
            	v2 = G.add_node (TThits);
			        G_true.add_node (TThits);
              hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (TThits.hit_id(), v2));
            }
   		      else
              v2 = hit2_in_graph->second;

            TThits.get (SP3);
            vertex_type<T> v3;
            HitGraphContainer hit3_in_graph = hit_to_node.find (TThits.hit_id());
            if (hit3_in_graph == hit_to_node.end()) {
              v3 = G.add_node (TThits);
              G_true.add_node (TThits);
              hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (TThits.hit_id(), v3));
            }
            else
              v3 = hit3_in_graph->second;

            //---------------------
            // Graph creation: edge
            //---------------------
            // create an edge if it does not already exist
            TThits.get (SP3);
            T dr_ct = TThits.R() - TThits.R (SP2);
            T dz_ct = TThits.z() - TThits.z(SP2);

            //HERE MODIF
            if (!G.get_edge(v2,v3).second) {
              edge<T> edg (cuts_ct.d_eta(), cuts_ct.d_phi(), dr_ct, dz_ct);
              if (_strip_hit_pair)
                edg.barrel_strip_hit (TThits, SP2, SP3, _strip_module_DB);
              G.add_edge (v2, v3, edg);
            }

            if (_true_graph) {
              v_hits = HitsInfos.particleID_equal_range (TThits.particle_ID (SP2));
              if (!G_true.get_edge (v2, v3).second)
                G_true.add_edge (v2, v3, true_edges_number, _min_pt, _min_N_hits, SP2, SP3, v_hits, TThits, TTp);
              else if (G_true[G_true.get_edge (v2, v3).first].is_segment_true() == 0) // the edge exist already. As there are shared hits, let's check if the edge is a true one
                G_true.modify_flag (v2, v3, true_edges_number, _min_pt, _min_N_hits, SP2, SP3, v_hits, TThits, TTp);
            }

            ///////////////////////////////////////////////////////
            ///////////////////BOTTOM TO CENTRAL///////////////////
            ///////////////////////////////////////////////////////

            //----------------------
            // Graph creation: nodes
            //----------------------
            // So far, I did not find a way to check if a node already exist based on the hit_id feature
            // So I had to map the node vertex id to the hit id

            vertex_type<T> v1;
            TThits.get (SP1);
            HitGraphContainer hit1_in_graph = hit_to_node.find (TThits.hit_id());
            if (hit1_in_graph == hit_to_node.end()) {
              v1 = G.add_node (TThits);
              G_true.add_node (TThits);
              hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (TThits.hit_id(), v1));
            }
            else
              v1 = hit1_in_graph->second;

            //v2 is already known

            //---------------------
            // Graph creation: edge
            //---------------------
            // create an edge if it does not already exist
            T dr_bc = TThits.R(SP2) - TThits.R();
            T dz_bc = TThits.z(SP2) - TThits.z();

            // HERE MODIF
            if (!G.get_edge (v1, v2).second) {
              edge<T> edg (cuts_bc.d_eta(), cuts_bc.d_phi(), dr_bc, dz_bc);
              if (_strip_hit_pair)
                edg.barrel_strip_hit (TThits, SP2, SP1, _strip_module_DB);
              G.add_edge (v1, v2, edg);
            }

            if (_true_graph)
              if (!G_true.get_edge(v1, v2).second)
                G_true.add_edge (v1, v2, true_edges_number, _min_pt, _min_N_hits, SP1, SP2, v_hits, TThits, TTp);
              else if (!G_true[G_true.get_edge (v1, v2).first].is_segment_true()) // the edge exist already. As there are shared hits, let's check if the edge is a true one
                G_true.modify_flag (v1, v2, true_edges_number, _min_pt, _min_N_hits, SP1, SP2, v_hits, TThits, TTp);
      nb_pass++;

          }
        }
      }
/*
      for (int i=0; i<hitsM2_M1_M2.size(); i++) {
        std::vector<int>::iterator it = find (hitsM2_M2_M3.begin(), hitsM2_M2_M3.end(), hitsM2_M1_M2[i]);
          int SP1 = M1_SP[MMD.find(modules12)->second] [i];
          int SP2 = M2_SP[MMD.find(modules12)->second] [i];
          nb_connexions++;

          geometric_cuts<T> cuts_bc (TThits, SP1, SP2);
          if (cuts_bc.d_phi() < ModuleTriplet.second.modules12().dphi_min() || cuts_bc.d_phi() > ModuleTriplet.second.modules12().dphi_max()) continue;
          if (cuts_bc.z0() < ModuleTriplet.second.modules12().z0_min() || cuts_bc.z0() > ModuleTriplet.second.modules12().z0_max()) continue;
   		    if (cuts_bc.d_eta() < ModuleTriplet.second.modules12().deta_min() || cuts_bc.d_eta() > ModuleTriplet.second.modules12().deta_max()) continue;
   		    if (cuts_bc.phi_slope() < ModuleTriplet.second.modules12().phi_slope_min() || cuts_bc.phi_slope() > ModuleTriplet.second.modules12().phi_slope_max()) continue;

          m_Links bottom_link;
          bottom_link.location = SP1;
          bottom_link.dphi = cuts_bc.d_phi();
          bottom_link.deta = cuts_bc.d_eta();
          if (bottom_links.find(SP2) == bottom_links.end()) bottom_links.insert (std::pair<int, std::vector<struct m_Links>> (SP2, std::vector<m_Links> {bottom_link}));
     		  else bottom_links.find(SP2)->second.push_back (bottom_link);
        }

      for (int i=0; i<hitsM2_M2_M3.size(); i++) {
          int SP2 = M1_SP[MMD.find(modules23)->second] [i];
          int SP3 = M2_SP[MMD.find(modules23)->second] [i];
          geometric_cuts<T> cuts_ct (TThits, SP2, SP3);
   	  	  if (cuts_ct.d_phi() < ModuleTriplet.second.modules23().dphi_min() || cuts_ct.d_phi() > ModuleTriplet.second.modules23().dphi_max()) continue;
          if (cuts_ct.z0() < ModuleTriplet.second.modules23().z0_min() || cuts_ct.z0() > ModuleTriplet.second.modules23().z0_max()) continue;
          if (cuts_ct.d_eta() < ModuleTriplet.second.modules23().deta_min() || cuts_ct.d_eta() > ModuleTriplet.second.modules23().deta_max()) continue;
     		  if (cuts_ct.phi_slope() < ModuleTriplet.second.modules23().phi_slope_min() || cuts_ct.phi_slope() > ModuleTriplet.second.modules23().phi_slope_max()) continue;

          // a modifier avec des objets
   	  	  m_Links top_link;
          top_link.location = SP3;
   		    top_link.dphi = cuts_ct.d_phi();
          top_link.deta = cuts_ct.d_eta();
          if (top_links.find(SP2) == top_links.end()) top_links.insert (std::pair<int, std::vector<struct m_Links>> (SP2, std::vector<m_Links> {top_link}));
   	  	  else top_links.find(SP2)->second.push_back (top_link);
        }

/*
    int nb_hits_M1_M2 = std::distance (hits_M1_M2.first, hits_M1_M2.second);
    int nb_hits_M2_M3 = std::distance (hits_M2_M3.first, hits_M2_M3.second);
    int loops_on_edges = nb_hits_M1_M2 * nb_hits_M2_M3;

    if (loops_on_edges) {
      // loop on modules 1 and 2
    	std::multimap<int, std::vector<struct m_Links>> top_links;
      std::multimap<int, std::vector<struct m_Links>> bottom_links;
      std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> v_hits;
      for (std::_Rb_tree_iterator<std::pair<const std::vector<uint64_t>, std::vector<int>>> SP = hits_M1_M2.first; SP != hits_M1_M2.second; SP++) {
        int SP1 = SP->second.at(0);
        int SP2 = SP->second.at(1);

        geometric_cuts<T> cuts_bc (TThits, SP1, SP2);
        if (cuts_bc.d_phi() < ModuleTriplet.second.modules12().dphi_min() || cuts_bc.d_phi() > ModuleTriplet.second.modules12().dphi_max()) continue;
        if (cuts_bc.z0() < ModuleTriplet.second.modules12().z0_min() || cuts_bc.z0() > ModuleTriplet.second.modules12().z0_max()) continue;
   		  if (cuts_bc.d_eta() < ModuleTriplet.second.modules12().deta_min() || cuts_bc.d_eta() > ModuleTriplet.second.modules12().deta_max()) continue;
   		  if (cuts_bc.phi_slope() < ModuleTriplet.second.modules12().phi_slope_min() || cuts_bc.phi_slope() > ModuleTriplet.second.modules12().phi_slope_max()) continue;

        m_Links bottom_link;
        bottom_link.location = SP1;
        bottom_link.dphi = cuts_bc.d_phi();
        bottom_link.deta = cuts_bc.d_eta();
        if (bottom_links.find(SP2) == bottom_links.end()) bottom_links.insert (std::pair<int, std::vector<struct m_Links>> (SP2, std::vector<m_Links> {bottom_link}));
   		  else bottom_links.find(SP2)->second.push_back (bottom_link);
      }

      // loop on modules 2 and 3
      for (std::_Rb_tree_iterator<std::pair<const std::vector<uint64_t>, std::vector<int>>> SP = hits_M2_M3.first; SP != hits_M2_M3.second; SP++) {
        int SP2 = SP->second.at(0);
        int SP3 = SP->second.at(1);
      for (int j=0; j<nb_hits_M2_M3; j++) {
        int SP2 = hits_M2[j];
        int SP3 = hits_M3[j];

        geometric_cuts<T> cuts_ct (TThits, SP2, SP3);
   		  if (cuts_ct.d_phi() < ModuleTriplet.second.modules23().dphi_min() || cuts_ct.d_phi() > ModuleTriplet.second.modules23().dphi_max()) continue;
        if (cuts_ct.z0() < ModuleTriplet.second.modules23().z0_min() || cuts_ct.z0() > ModuleTriplet.second.modules23().z0_max()) continue;
        if (cuts_ct.d_eta() < ModuleTriplet.second.modules23().deta_min() || cuts_ct.d_eta() > ModuleTriplet.second.modules23().deta_max()) continue;
   		  if (cuts_ct.phi_slope() < ModuleTriplet.second.modules23().phi_slope_min() || cuts_ct.phi_slope() > ModuleTriplet.second.modules23().phi_slope_max()) continue;

        // a modifier avec des objets
   		  m_Links top_link;
        top_link.location = SP3;
   		  top_link.dphi = cuts_ct.d_phi();
        top_link.deta = cuts_ct.d_eta();
        if (top_links.find(SP2) == top_links.end()) top_links.insert (std::pair<int, std::vector<struct m_Links>> (SP2, std::vector<m_Links> {top_link}));
   		  else top_links.find(SP2)->second.push_back (top_link);
      }
*/
/*
      // loop over hits in central module
      for (std::pair<int, std::vector<m_Links>> hit : bottom_links) {
        int central_SP = hit.first;
        uint64_t central_hitID = TThits.hit_id (central_SP);
        std::vector<m_Links> vector_bottom_links = hit.second;
        if (top_links.find (central_SP) == top_links.end()) continue;
        std::vector<m_Links> vector_top_links = top_links.find (central_SP)->second;

        //loop over list of bottom hits
        for (m_Links b_hits: vector_bottom_links) {
		      //loop over list of top hits
		      for (m_Links t_hits: vector_top_links) {
		        T diff_dydx = Diff_dydx (TThits, b_hits.location, central_SP, t_hits.location);
            if (diff_dydx < ModuleTriplet.second.diff_dydx_min()  ||  diff_dydx > ModuleTriplet.second.diff_dydx_max()) continue;
            T diff_dzdr = Diff_dzdr (TThits, b_hits.location, central_SP, t_hits.location);
  		      if ((diff_dzdr < ModuleTriplet.second.diff_dzdr_min()) || (diff_dzdr > ModuleTriplet.second.diff_dzdr_max())) continue;

   		      /////Graph creation
 	  	      /// 2 edges to add: bottom -> central and central -> top  
            /// 3 nodes to add: v1 -> v2 -> v3
   		      ///////////////////////////////////////////////////////
            ///////////////////CENTRAL TO TOP//////////////////////
            ///////////////////////////////////////////////////////

   		      //----------------------
            // Graph creation: nodes
            //----------------------
            // So far, I did not find a way to check if a node already exist based on the hit_id feature
   		      // So I had to map the node vertex id to the hit id

   		      vertex_type<T> v2;
            HitGraphContainer hit2_in_graph = hit_to_node.find (central_hitID);

            if (hit2_in_graph == hit_to_node.end()) {
              TThits.get (central_SP);
            	v2 = G.add_node (TThits);
			        G_true.add_node (TThits);
              hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (central_hitID, v2));
            }
   		      else
              v2 = hit2_in_graph->second;

            TThits.get (t_hits.location);
            vertex_type<T> v3;
            HitGraphContainer hit3_in_graph = hit_to_node.find (TThits.hit_id());
            if (hit3_in_graph == hit_to_node.end()) {
              v3 = G.add_node (TThits);
              G_true.add_node (TThits);
              hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (TThits.hit_id(), v3));
            }
            else
              v3 = hit3_in_graph->second;

            //---------------------
            // Graph creation: edge
            //---------------------
            // create an edge if it does not already exist
            TThits.get (t_hits.location);
            T dr_ct = TThits.R() - TThits.R (central_SP);
            T dz_ct = TThits.z() - TThits.z(central_SP);

            //HERE MODIF
            if (!G.get_edge(v2,v3).second) {
              edge<T> edg (t_hits.deta, t_hits.dphi, dr_ct, dz_ct);
              if (_strip_hit_pair)
                edg.barrel_strip_hit (TThits, central_SP, t_hits.location, _strip_module_DB);
              G.add_edge (v2, v3, edg);
            }

            if (_true_graph) {
              v_hits = HitsInfos.particleID_equal_range (TThits.particle_ID (central_SP));
              if (!G_true.get_edge (v2, v3).second)
                G_true.add_edge (v2, v3, true_edges_number, _min_pt, _min_N_hits, central_SP, t_hits.location, v_hits, TThits, TTp);
              else if (G_true[G_true.get_edge (v2, v3).first].is_segment_true() == 0) // the edge exist already. As there are shared hits, let's check if the edge is a true one
                G_true.modify_flag (v2, v3, true_edges_number, _min_pt, _min_N_hits, central_SP, t_hits.location, v_hits, TThits, TTp);
            }

            ///////////////////////////////////////////////////////
            ///////////////////BOTTOM TO CENTRAL///////////////////
            ///////////////////////////////////////////////////////

            //----------------------
            // Graph creation: nodes
            //----------------------
            // So far, I did not find a way to check if a node already exist based on the hit_id feature
            // So I had to map the node vertex id to the hit id

            vertex_type<T> v1;
            TThits.get (b_hits.location);
            HitGraphContainer hit1_in_graph = hit_to_node.find (TThits.hit_id());
            if (hit1_in_graph == hit_to_node.end()) {
              v1 = G.add_node (TThits);
              G_true.add_node (TThits);
              hit_to_node.insert (std::pair<uint64_t,vertex_type<T>> (TThits.hit_id(), v1));
            }
            else
              v1 = hit1_in_graph->second;

            //v2 is already known

            //---------------------
            // Graph creation: edge
            //---------------------
            // create an edge if it does not already exist
            T dr_bc = TThits.R(central_SP) - TThits.R();
            T dz_bc = TThits.z(central_SP) - TThits.z();

            // HERE MODIF
            if (!G.get_edge (v1, v2).second) {
              edge<T> edg (b_hits.deta, b_hits.dphi, dr_bc, dz_bc);
              if (_strip_hit_pair)
                edg.barrel_strip_hit (TThits, central_SP, b_hits.location, _strip_module_DB);
              G.add_edge (v1, v2, edg);
            }

            if (_true_graph)
              if (!G_true.get_edge(v1, v2).second)
                G_true.add_edge (v1, v2, true_edges_number, _min_pt, _min_N_hits, b_hits.location, central_SP, v_hits, TThits, TTp);
              else if (!G_true[G_true.get_edge (v1, v2).first].is_segment_true()) // the edge exist already. As there are shared hits, let's check if the edge is a true one
                G_true.modify_flag (v1, v2, true_edges_number, _min_pt, _min_N_hits, b_hits.location, central_SP, v_hits, TThits, TTp);
          }
        }
      }
      */
      nb_pass++;
    }
  }

/*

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
	
        //std::cout<<"\n true edges scores"<<std::endl;
        //for(auto& score : triplets_score_trueEdges) std::cout<<score<<std::endl;

        //std::cout<<"fake edges scores"<<std::endl;
        //for(auto& score : triplets_score_fakeEdges) std::cout<<score<<std::endl;
    	}  // endif loop_edges
      */
  
  end_triplets = clock();
  std::cout << cyan << "cpu time for doublets selection (loop only - no i/o): " << (long double)(end_doublets - start_doublets)/CLOCKS_PER_SEC << reset;
  std::cout << cyan << "cpu time for triplets selection (loop only - no i/o): " << (long double)(end_triplets-start_triplets)/CLOCKS_PER_SEC << reset;
  std::cout << magenta << "cpu time for global selection (loop only - no i/o): " << (long double)(end_triplets-start_doublets)/CLOCKS_PER_SEC << reset;

    std::cout << event_id << " " << "There are " << G.num_edges() << " edges" << std::endl;
// to do
    std::cout << event_id << " " << "There are " << true_edges_number << " true edges" << std::endl;
    std::cout << event_id << " " << "There are " << G.num_vertices() << " nodes" << std::endl;
    std::cout << "nb loops = " << nloops << std::endl;

  std::cout << green << "nb connexions = " << nb_connexions << reset;
  nb_kills = nb_connexions - nb_pass;
  std::cout << "nb pass = " << nb_pass << std::endl;
  std::cout << red << "nb kills = " << nb_kills << reset;
  std::cout << blue << "% kills = " << 100. * (T) nb_kills / (T) nb_connexions << reset;
  std::cout << blue << "% pass = " << 100. * (T) nb_pass / (T) nb_connexions << reset;

    /*
    string out = "/sps/l2it/crougier/GitLab/GNN4ITkTeam/l2it_acts/ACTS/out/test_seederScoring.root";
    TFile* rootFile = TFile::Open(out.c_str(), "RECREATE");
    rootFile->cd();
    th1d_seederScore_true->Write();
    th1d_seederScore_false->Write();
    rootFile->Close();
    */

    std::cout << event_id << " " << std::setprecision(20) << edges << std::endl;

    if (_save_graph_graphml) {
      std::cout << "writing output in directory " << _output_dir << std::endl;
      std::cout << "event id = " << event_id << std::endl;
      G.save (event_id, _output_dir, _extra_features);
      if (_true_graph) G_true.save (event_id, _output_dir);
    }

    if (_save_graph_npz) {
      G.save_npz (event_id, _output_dir, _extra_features);
      if (_true_graph) G_true.save_npz (event_id, _output_dir);
    }

    if (_save_graph_pyg) {
      G.save_pyg (event_id, _output_dir, _extra_features);
      //if (_true_graph) G_true.save_pyg (event_id, _output_dir);
    }

  end_main = clock();
  std::cout << "cpu time for GraphCreatorWriterModuleTriplet: " << (long double)(end_main-start_main)/CLOCKS_PER_SEC << std::endl;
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
