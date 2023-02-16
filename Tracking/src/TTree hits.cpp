/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_SRC_TTREE_HITS_CPP_
#define TRACKING_SRC_TTREE_HITS_CPP_

#include "TTree hits.hpp"


//------------------------------------
template <class T>
void TTree_hits<T>::allocate_memory ()
//------------------------------------
{
    hit_id = new std::vector<int>;
    x = new std::vector<T>;
    y = new std::vector<T>;
    z = new std::vector<T>;
//    vx = new vector<T>;
//    vy = new vector<T>;
//    vz = new vector<T>;
//    x_v = new vector<T>;
//    y_v = new vector<T>;
//    z_v = new vector<T>;
    particle_id = new std::vector <long int>;
//    pt_particle = new vector<T>;
//    eta_particle = new vector<T>;
//    vx_particle = new vector<T>;
//    vy_particle = new vector<T>;
//    athena_moduleId = new vector<long int>;
//    index = new vector<int>;
//    barcode = new vector<long int>;
//    subevent = new vector<int>;
//    particle_pdgId = new vector<int>;
    module_ID = new std::vector <uint64_t>;
}


//--------------------------
template <class T>
TTree_hits<T>::TTree_hits ()
//--------------------------
{
  allocate_memory();
}

//--------------------------------------
template <class T>
TTree_hits<T>::TTree_hits (hits<T>& hts)
//--------------------------------------
{
  allocate_memory();
  for (std::_Rb_tree_iterator <std::pair <const uint64_t, hit<T> > > it=hts.begin(); it!=hts.end(); ++it)
    push_back (it->second);
      // converts multinap of hits into standard type
}


//---------------------------
template <class T>
TTree_hits<T>::~TTree_hits ()
//---------------------------
{
    delete hit_id;
    delete x;
    delete y;
    delete z;
//    delete vx;
//    delete vy;
//    delete vz;
//    delete x_v;
//    delete y_v;
//    delete z_v;
    delete particle_id;
//    delete pt_particle;
//    delete eta_particle;
//    delete vx_particle;
//    delete vy_particle;
//    delete athena_moduleId;
//    delete index;
//    delete barcode;
//    delete subevent;
//    delete particle_pdgId;
    delete module_ID;
}


//------------------------------------------
template <class T>
void TTree_hits<T>::branch (TTree* treeHits)
//------------------------------------------
{
  treeHits -> Branch ("hit_id", "std::vector<int>", &hit_id);
  treeHits -> Branch ("particle_id", "std::vector<long int>", &particle_id);

  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
  treeHits -> Branch ("x", vector_Tname.c_str(), &x);
  treeHits -> Branch ("y", vector_Tname.c_str(), &y);
  treeHits -> Branch ("z", vector_Tname.c_str(), &z);
  treeHits -> Branch ("ID", "std::vector<uint64_t>", &module_ID);
}


//------------------------------------------------------
template <class T>
void TTree_hits<T>::set_branch_address (TTree* treeHits)
//------------------------------------------------------
{
  treeHits -> SetBranchAddress ("hit_id", &hit_id);
  treeHits -> SetBranchAddress ("particle_id", (&particle_id));
  treeHits -> SetBranchAddress ("x", &x);
  treeHits -> SetBranchAddress ("y", &y);
  treeHits -> SetBranchAddress ("z", &z);
  treeHits -> SetBranchAddress ("ID", &module_ID);
}


//----------------------------------------
template <class T>
void TTree_hits<T>::push_back (hit<T>& ht)
//----------------------------------------
{
  (*hit_id).push_back (ht.hit_id());
  (*particle_id).push_back (ht.particle_id());
  (*x).push_back (ht.x());
  (*y).push_back (ht.y());
  (*z).push_back (ht.z());
  (*module_ID).push_back (ht.module_ID());
}


//--------------------------------
template <class T>
TTree_hits<T>::operator hits<T> ()
//--------------------------------
{
  hits<T> hts;
  for (int i=0; i<hit_id->size(); i++)
    hts += hit<T> ((*hit_id)[i], (*x)[i], (*y)[i], (*z)[i], (*particle_id)[i], (*module_ID)[i]);

  return hts;
}

/*
//-----------------------------------------------------
template <class T>
void TTree_hits<T>::create_hits_multimap (hits<T>& hts)
//-----------------------------------------------------
{
  for (int i=0; i<hit_id->size(); i++)
    { hit<T> ht ((*hit_id)[i], (*x)[i], (*y)[i], (*z)[i], (*particle_id)[i], (*module_ID)[i]);
      hts += HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
    }
}
*/

//----------------------------------------------------
template <class T>
void TTree_hits<T>::save (const std::string& filename)
//----------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventHits = new TTree ("TreeEventHits", "Tree containing the hits of an event' features");

  // Set up the branches
  branch (treeEventHits);
  treeEventHits -> Fill();
  RootFile -> cd ();
  treeEventHits -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  std::cout << "hits root file written in " << filename << std::endl;
}


//----------------------------------------------------
template <class T>
void TTree_hits<T>::read (const std::string& filename)
//----------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + filename);

  TTree* treeEventHits = (TTree*) RootFile -> Get ("TreeEventHits");
  set_branch_address (treeEventHits);
  treeEventHits -> GetEntry(0);

  RootFile -> Close ();
//  create_multimap ();
}


#endif
