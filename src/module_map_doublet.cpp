/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 COLLARD Christophe
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "module_map_doublet.hpp"


//=====Private methods for module map doublet===========================================


//=====Public methods for module map doublet============================================


//-----------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
module_map_doublet<T>::module_map_doublet (boost::program_options::variables_map& po_vm, const std::string& hits_filenames, const std::string& particles_filenames)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  std::string events_path = po_vm["input-dir"].as<std::string> () + "/";
  std::string module_map_dir = po_vm["input-module-map"].template as<std::string> ();
  int min_N_hits = po_vm["min-nhits"].as<long unsigned int> ();
  T min_pt = po_vm["min-pt-cut"].as<T> ();
  _strip_hit_pair = po_vm["strip-hit-pair"].as<bool> ();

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

  for (; !h_file.eof() && !p_file.eof();) {
    std::string event_id = boost::regex_replace (hits_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1"));
    if (event_id != boost::regex_replace (particles_filename, boost::regex("[^0-9]*([0-9]+).*"), std::string("\\1")))
      throw std::invalid_argument ("hits and particules file are not part of the same event");

    add_event_doublets (events_path, hits_filename, particles_filename, min_pt);
    h_file >> hits_filename;
    p_file >> particles_filename;
  }

  h_file.close();
  p_file.close();
}


//----------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
void module_map_doublet<T>::add_event_doublets (const std::string& path, const std::string& hits_filename, const std::string& particles_filename, const T& min_pt)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  // load event hits
  hits<T> hit_pts;  // define in class data ?
  TTree_hits<T> TThits;
  std::filesystem::path hits_path = hits_filename;
  if (hits_path.extension () == ".csv")
    { hit_pts.read_csv (path, hits_filename);
      TThits = hit_pts;
    }
  else if (hits_path.extension () == ".root")
    TThits.read (path + hits_filename);
  else throw std::invalid_argument ("unknow extension for hit file" + hits_filename);

  // load event particles
  particles<T> p;
  TTree_particles<T> TTp;
  std::filesystem::path particles_path = particles_filename;
  if (particles_path.extension () == ".csv")
    { p.read_csv (path, particles_filename);
      TTp = p;
    }
  else if (particles_path.extension () == ".root")
    TTp.read (path + particles_filename);
  else throw std::invalid_argument ("unkonow extension for particles file" + particles_filename);

//  using HitGraphContainer = boost::unordered::iterator_detail::iterator<boost::unordered::detail::ptr_node <std::pair<const uint64_t, int> > >;
  using HitGraphContainer = boost::unordered::unordered_map<long unsigned int, int>::iterator;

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
      std::_Rb_tree_iterator<std::pair<const uint64_t, int>> next_hit;
      next_hit = hit;
      int it2 = (++next_hit)->second;
      if (next_hit == HitRange.second) break;

      uint64_t module1 = TThits[it1].module_ID();
      uint64_t module2 = TThits[it2].module_ID();
      const std::vector<uint64_t> module = {module1, module2};

      geometric_cuts<T> cuts (TThits, it1, it2);

      cuts.check_cut_values ();

      add_triplet_occurence (module, TThits, TTp, cuts);
    }
  }
}


//---------------------------------------------------------------------------------------
template <class Tf>
bool operator == (const module_map_doublet<Tf>& mmd1, const module_map_doublet<Tf>& mmd2)
//---------------------------------------------------------------------------------------
{
  return (mmd1._ModMapDoublet == mmd2._ModMapDoublet);
}


//---------------------------------------------------------------------------------------
template <class Tf>
bool operator != (const module_map_doublet<Tf>& mmd1, const module_map_doublet<Tf>& mmd2)
//---------------------------------------------------------------------------------------
{
  return !(mmd1._ModMapDoublet == mmd2._ModMapDoublet);
}


//---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
void module_map_doublet<T>::add_doublet_occurence (const std::vector<uint64_t>& doublet, const TTree_hits<T>& TThits, const TTree_particles<T>& TTp, const geometric_cuts<T>& cuts)
//---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  geometric_cuts<double> cuts12d (cuts.z0(), cuts.d_phi(), cuts.phi_slope(), cuts.d_eta());

  if (!_ModMapDoublet.find(doublet)) _ModMapDoublet.insert (std::pair <std::vector<uint64_t>, module_doublet<T>> (doublet, module_doublet<T> (cuts)));
  else (_ModMapDoublet.find (doublet) -> second).add_occurence (cuts);
}
