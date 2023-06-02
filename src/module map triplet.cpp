/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_MODULE_MAP_TRIPLET_CPP_
#define TRACKING_MODULE_MAP_TRIPLET_CPP_

#include "module map triplet.hpp"


//=====Private methods for module map triplet===========================================


//=====Public methods for module map triplet============================================


//---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T, class U>
module_map_triplet<T,U>::module_map_triplet (boost::program_options::variables_map& po_vm, const std::string& events_path, const std::string& hits_filenames, const std::string& particles_filenames)
//---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  std::string input_dir = po_vm["input-dir"].as<std::string> ();
//  output_dir = po_vm["output-dir"].as<std::string> ();
//  true_graph = po_vm["give-true-graph"].as<bool> ();
  std::string module_map_dir = po_vm["input-module-map"].template as<std::string> ();
//  bool not_follow_electrons = po_vm["no-follow-electron"].as<bool> ();
  //  save_graph = po_vm["save-graph-on-disk"].as<bool> ();
  int min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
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

  clock_t start, end;
  clock_t start_main, end_main;

  start_main = start = clock();

  // open files containing events filenames
  std::ifstream h_file (hits_filenames);
  if (h_file.fail()) throw std::invalid_argument ("Cannot open file " + hits_filenames);
  std::ifstream p_file (particles_filenames);
  if (p_file.fail()) throw std::invalid_argument ("Cannot open file " + particles_filenames);

  std::string hits_filename, particles_filename;
  h_file >> hits_filename;
  p_file >> particles_filename;

int i=0;
    std::cout << "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX i = " << i << std::endl;
  for (; !h_file.eof() && !p_file.eof(); i++) {
    std::string event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
    if (event_id != boost::regex_replace (particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
      throw std::invalid_argument ("hits and particules file are not part of the same event");

    std::cout << "event ID = " << event_id << std::endl;
    temp_eventID = i+1;;
    add_event_triplets (events_path+hits_filename, events_path+particles_filename, min_pt);
    std::cout << hits_filename << " / " << particles_filename << std::endl;
    std::cout << "--------------------------------------- i = " << i << std::endl;
    h_file >> hits_filename;
    p_file >> particles_filename;
  }

  h_file.close();
  p_file.close();
}


//-----------------------------------------------------------------------------------------------------------------------------------------
template <class T, class U>
void module_map_triplet<T,U>::add_event_triplets (const std::string& hits_filename, const std::string& particles_filename, const T& min_pt)
//-----------------------------------------------------------------------------------------------------------------------------------------
{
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
    TTp.get (pID);
    uint64_t particleID = TTp.particle_ID();
//    T pT = 0.001 * TTp.pT();
//x        std::cout << "PID = " << TTp.particle_ID() << std::endl;
    //----------
    // cut on pt
    //----------
    if (0.001*TTp.pT() < min_pt) continue;

    //------------------------------------
    // cut on barcode (ignore secondaries)
    //------------------------------------
    if (TTp.barcode() > 200000) continue;

    //--------------------------------
    // Do we want to follow electron ?
    //--------------------------------
//    if (not_follow_electrons)
      if (abs (TTp.pdgID()) == 11) continue;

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
    if (abs (TTp.eta ()) > 4) continue;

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

      uint64_t module1 = TThits[it1].module_ID();
      uint64_t module2 = TThits[it2].module_ID();
      uint64_t module3 = TThits[it3].module_ID();
      const std::vector<uint64_t> module = {module1, module2, module3};

      T R1 = TThits[it1].R();
      T x1 = TThits.x();
      T y1 = TThits.y();
      T z1 = TThits.z();
      T eta1 = TThits.Eta();
      T phi1 = TThits.Phi();

      T R2 = TThits[it2].R();
      T x2 = TThits.x();
      T y2 = TThits.y();
      T z2 = TThits.z();
      T eta2 = TThits.Eta();
      T phi2 = TThits.Phi();

      T R3 = TThits[it3].R();
      T x3 = TThits.x();
      T y3 = TThits.y();
      T z3 = TThits.z();
      T eta3 = TThits.Eta();
      T phi3 = TThits.Phi();

      geometric_cuts<T> cuts12 (TThits, it1, it2);
      geometric_cuts<T> cuts23 (TThits, it2, it3);

      cuts12.check_cut_values ();
      cuts23.check_cut_values ();

      T diff_dzdr = Diff_dzdr (TThits, it1, it2, it3);
      T diff_dydx = Diff_dydx (TThits, it1, it2, it3);

//  std::cout << "diff = " << diff_dzdr << std::endl;

//std::cout << "dzdr = " << diff_dzdr << std::endl;
//      if (module1 == 453755254643621888 && module2 == 1446526293595127808 && module3 == 1160371795396657152) exit(0);

      if (isnan (diff_dzdr))
          std::cout << "Error: diff_dzdr Not A Number, you cannot add the link to the module map." << std::endl;

      if (isnan (diff_dydx))
        std::cout << "Error: diff_dydx Not A Number, you cannot add the link to the module map." << std::endl;

      if (isinf(diff_dzdr))
        std::cout << "Error: diff_dzdr is infinite, you cannot add the link to the module map." << std::endl;

      if (isinf(diff_dydx))
        std::cout << "Error: diff_dydx is infinite, you cannot add the link to the module map." << std::endl;

      add_triplet_occurence (module, TThits, TTp, cuts12, cuts23, diff_dzdr, diff_dydx);
//      _ModMap.at(module).add_triplet_occurence (module, TThits, TTp, cuts12);
//      module_triplet<T,U> MT = _ModMap.find(module)->second;
//      _module_map_triplet (module, TThits, TTp);
    }

  }
}


/*
//--------------------------------------------
template <class Tf>
bool operator += (const module_triplet<T>& mt)
//--------------------------------------------
{
  if( isnan(mt.modules12().z0_12) || isnan(z0_23)){
        std::cout<<"Error : z0 Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(dphi_12) || isnan(dphi_23)){
        std::cout<<"Error : dphi Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(phiSlope_12) || isnan(phiSlope_23) ){
        std::cout<<"Error : phiSlope Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isnan(deta_12) || isnan(deta_23) ){
        std::cout<<"Error : deta Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dydx)){
        std::cout<<"Error : diff_dydx Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dzdr)){
        std::cout<<"Error : diff_dzdr Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(z0_12) || isinf(z0_23) ){
        std::cout<<"Error : z0 is infinite , you cannot add the link to the module map. "<<std::endl;
        return false;
    }
    if( isinf(dphi_12) || isinf(dphi_23)){
        std::cout<<"Error : dphi is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(phiSlope_12) || isinf(phiSlope_23)){
        std::cout<<"Error : phiSlope is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(deta_12) || isinf(deta_23) ){
        std::cout<<"Error : deta is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dzdr) ){
        std::cout<<"Error : diff_dzdr is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dydx)){
        std::cout<<"Error : diff_dydx is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
}
*/


//---------------------------------------------------------------------------------------------
template <class Tf, class Uf>
bool operator == (const module_map_triplet<Tf,Uf>& mmt1, const module_map_triplet<Tf,Uf>& mmt2)
//---------------------------------------------------------------------------------------------
{
  return (mmt1._ModMap == mmt2._ModMap);
}


//---------------------------------------------------------------------------------------------
template <class Tf, class Uf>
bool operator != (const module_map_triplet<Tf,Uf>& mmt1, const module_map_triplet<Tf,Uf>& mmt2)
//---------------------------------------------------------------------------------------------
{
  return !(mmt1._ModMap == mmt2._ModMap);
}


//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T, class U>
bool module_map_triplet<T,U>::add_triplet_occurence (const std::vector<uint64_t>& triplet, const TTree_hits<T>& TThits, const TTree_particles<T>& TTp, const geometric_cuts<T>& cuts12, const geometric_cuts<T>& cuts23, const T& diff_dzdr, const T& diff_dydx)
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  bool new_particle = true;

//  int nb_particles = p.size();
//  std::pair <std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T, U>>>, std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T, U>>>> module_triplets = _ModMap.equal_range (triplet);
//  std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, module_triplet<T, U>>> mod_triplet = _ModMap.find (triplet);
//  module_triplet<T, U> mod_triplet = _ModMap.find (triplet)->second;
///  std::vector<int> particles_indices = _module_particles.find (triplet)->second;
////  std::pair <std::_Rb_tree_iterator<std::pair <const std::vector<uint64_t>, int>>, std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, int>>>  mod_triplet = _modules_particles.equal_range (triplet);
  std::pair <std::_Rb_tree_iterator<std::pair <const std::vector<uint64_t>, std::vector<T>>>, std::_Rb_tree_iterator <std::pair <const std::vector<uint64_t>, std::vector<T>>>>  mod_triplet = _modules_particlesKey.equal_range (triplet);

///  std::_Rb_tree_iterator<std::pair <const std::vector<uint64_t>, int>> mod_triplet = _ModMap.find (triplet);
  int size = distance (mod_triplet.first, mod_triplet.second);

//  if (mod_triplet == _ModMap.end()) {
//    _ModMap.insert (std::pair <std::vector<uint64_t>, module_triplet<T,U>> (triplet, module_triplet<T,U> (cuts12, cuts23, Diff_dzdr (TThits, triplet[0], triplet[1], triplet[2]), Diff_dydx (TThits, triplet[0], triplet[1], triplet[2])));
//  }
  std::vector<T> key;
  key.push_back (TTp.pT());
  key.push_back (TTp.pdgID());
  key.push_back (TTp.eta());
  key.push_back (TTp.vx());
  key.push_back (TTp.vy());
  key.push_back (TTp.vz());

  for (std::_Rb_tree_iterator<std::pair <const std::vector<uint64_t>, std::vector<T>>> it = mod_triplet.first; it != mod_triplet.second && new_particle; it++) {
    new_particle *= (it -> second != key);
////    _ModMap_particles.get (it->second);

//  for (int i=0; i<particles_indices.size() && new_particle; i++) {
//    _ModMap_particles.get (particles_indices[i]);
////    new_particle *= !(TTp.eta() == _ModMap_particles.eta()
////                  && TTp.pT()  == _ModMap_particles.pT()
////                  && TTp.vx() == _ModMap_particles.vx()
////                  && TTp.vy() == _ModMap_particles.vy()
////                  && TTp.vz() == _ModMap_particles.vz()
////                  && TTp.pdgID() == _ModMap_particles.pdgID());
  }

  if (new_particle) {
    _modules_particlesKey.insert (std::pair <std::vector<uint64_t>, std::vector<T>> (triplet, key));
    if (_particlesSPECS_TTp_link.find (key) == _particlesSPECS_TTp_link.end()) {
      _particlesSPECS_TTp_link.insert (std::pair <std::vector<T>, int> (key, _ModMap_particles.size()));
    }
////  else 
////      _modules_particles.insert (std::pair <const std::vector<uint64_t>, int> (triplet, _particlesSPECS_TTp_link.find (key)->second));
//    _ModMap.set (cuts12, cuts23, Diff_dzdr (TThits, triplet[0], triplet[1], triplet[2]), Diff_dydx (TThits, triplet[0], triplet[1], triplet[2]));
    _cuts12.push_back(cuts12);
    _cuts23.push_back(cuts23);
    _diff_dzdr.push_back (diff_dzdr);
    _diff_dydx.push_back (diff_dydx);

  }
  // CHANGE THIS SHIT !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  geometric_cuts<double> cuts12d (cuts12.z0(), cuts12.d_phi(), cuts12.phi_slope(), cuts12.d_eta());
  geometric_cuts<double> cuts23d (cuts23.z0(), cuts23.d_phi(), cuts23.phi_slope(), cuts23.d_eta());
  //--------------------------------------------------------------------------------------
    if (!size) _ModMap.insert (std::pair <std::vector<uint64_t>, module_triplet<T,U>> (triplet, module_triplet<T,U> (cuts12, cuts23, diff_dzdr, diff_dydx)));
    else (_ModMap.find (triplet) -> second).add_occurence (cuts12d, cuts23d, diff_dzdr, diff_dydx);

//    particles_indices.push_back(_ModMap_particles.size()); // is not gonna work -> add vector apart
    // too slow - replace by a table of std::multimap <std::vector<uint64_t>, int> _module_particles;
    // no need to copy, delete and insert => faster
//    _module_particles.erase (triplet);
//    _module_particles.insert (std::pair <std::vector<uint64_t>, std::vector<int>> (triplet, particles_indices));
//  }

    if (temp_eventID > 699) {
       std::cout << "Modules : (" << triplet[0] << ", " << triplet[1] << ", " << triplet[2] << ") \n";
       std::cout << (_ModMap.find (triplet) -> second).modules12().z0_min() << " / " << (_ModMap.find (triplet) -> second).modules12().z0_max() << std::endl;

    }
//  std::cout << "PID = " << TTp.particle_ID() << std::endl;
//if (triplet[0] == 414612640694796288 && triplet[1] == 455162629527175168 && triplet[2] == 1446728603734638592 && temp_eventID == 5) exit(0);
//  if (abs ((_ModMap.find (triplet) -> second).modules12().z0_min() + 39.7335) < 1E-4) exit(0);
//  if (triplet[0] == 296278801267032064 && triplet[1] == 295724647406632960 && triplet[2] == 334014040332304384) exit(0);
//  if (triplet[0] == 8162774324609024 && triplet[1] == 7608620464209920 && triplet[2] == 8171570417631232) exit(0);
//  if (triplet[0] == 290675690011885568 && triplet[1] == 327276233077293056 && triplet[2] == 365020268235587584) exit(0);

  return new_particle;
}


//--------------------------------------------------------------
template <class T, class U>
void module_map_triplet<T,U>::save_TTree (std::string MM_output)
//--------------------------------------------------------------
{
  clock_t start, end;
  start = clock();

  int long module1, module2, module3;
  module1 = module2 = module3 = 0;
  module_triplet<T,U> ModuleTriplet;

  std::cout << "Save the module map as " << MM_output << std::endl;

  //  string path_RootFile = joinPaths(outputDir, MMname);
  TFile* RootFile = TFile::Open (MM_output.c_str(), "RECREATE");
  TTree* treeModuleTriplets = new TTree ("TreeModuleTriplet", "Tree containing the module triplet' features");

  //Set up the branches
  treeModuleTriplets -> Branch ("Module1", &module1, "Module1/l");
  treeModuleTriplets -> Branch ("Module2", &module2, "Module2/l");
  treeModuleTriplets -> Branch ("Module3", &module3, "Module3/l");

  ModuleTriplet.branch (treeModuleTriplets);

  //Save module per module connection in the MM (because of the 1GB limit per buffer in ROOT)
  //    int c = 0;
  int size = _ModMap.size();
  int count = 0;

//  for (pair <const vector<int long>, module_triplet<T> >  &MMentry : _ModMap)
  for (std::pair <const std::vector<uint64_t>, module_triplet<T,U> >  &MMentry : _ModMap)
    { module1 = MMentry.first[0]; //mmentry.first[0];
      module2 = MMentry.first[1];
      module3 = MMentry.first[2];

      std::vector<int long> triplet = {module1, module2, module3};
      ModuleTriplet = MMentry.second;

      treeModuleTriplets -> Fill();
    }

  RootFile -> cd ();
  treeModuleTriplets -> Write ();
  //  delete treeModuleTriplets;
  RootFile -> Close (); // also deletes TTree if not already deleted

  end = clock ();
  std::cout << "Module Map saved to disk" << std::endl;
  std::cout << "cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
}


//-------------------------------------------------------------
template <class T, class U>
void module_map_triplet<T,U>::read_TTree (std::string MM_input)
//-------------------------------------------------------------
{
  clock_t start, end;
  start = clock();

  unsigned long long module1, module2, module3;
  module_triplet<T,U> ModuleTriplet;

  std::cout << "Read the Module Map in " << MM_input << std::endl;
  TFile* RootFile = TFile::Open (MM_input.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + MM_input);

  TTree* treeModuleTriplets = (TTree*) RootFile -> Get ("TreeModuleTriplet");

  //Set up the branches
  treeModuleTriplets -> SetBranchAddress ("Module1", &module1);
  treeModuleTriplets -> SetBranchAddress ("Module2", &module2);
  treeModuleTriplets -> SetBranchAddress ("Module3", &module3);

  ModuleTriplet.set_branch_address (treeModuleTriplets);

  int nb_entries = treeModuleTriplets -> GetEntries();
  std::cout << "nb entries = " << nb_entries << std::endl;

  for (int connection=0; connection < nb_entries; connection++)
    { treeModuleTriplets -> GetEntry (connection);
      std::vector<uint64_t> triplet = {module1, module2, module3};

//      _ModMap[triplet] = ModuleTriplet;
      _ModMap.insert (std::pair<std::vector<uint64_t>, module_triplet<T,U>> (triplet, ModuleTriplet));
    }

  RootFile -> Close ("R");

  end = clock();
  std::cout << "Module Map loaded in memory" << std::endl;
  std::cout << "cpu time : " << (long double)(end-start)/CLOCKS_PER_SEC << std::endl;
}

#endif
