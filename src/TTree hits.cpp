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
    _hit_id = new std::vector<uint64_t>;
    _x = new std::vector<T>;
    _y = new std::vector<T>;
    _z = new std::vector<T>;
//    _vx = new std::vector<T>;
//    _vy = new std::vector<T>;
//    _vz = new std::vector<T>;
//    x_v = new vector<T>;
//    y_v = new vector<T>;
//    z_v = new vector<T>;
    _particle_id = new std::vector <long int>;
    _module_ID = new std::vector <uint64_t>;
//    pt_particle = new vector<T>;
//    _eta_particle = new std::vector<T>;
//    vx_particle = new vector<T>;
//    vy_particle = new vector<T>;
//    athena_moduleId = new vector<long int>;
//    index = new vector<int>;
//    barcode = new vector<long int>;
//    subevent = new vector<int>;
//    _particle_pdgId = new std::vector<int>;
  _size = -1;
  _position = 0;
}


//--------------------------
template <class T>
TTree_hits<T>::TTree_hits ()
//--------------------------
{
  allocate_memory();
}

/*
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
*/

//---------------------------
template <class T>
TTree_hits<T>::~TTree_hits ()
//---------------------------
{
    delete _hit_id;
    delete _x;
    delete _y;
    delete _z;
//    delete vx;
//    delete vy;
//    delete vz;
//    delete x_v;
//    delete y_v;
//    delete z_v;
    delete _particle_id;
    delete _module_ID;
//    delete pt_particle;
//    delete _eta_particle;
//    delete vx_particle;
//    delete vy_particle;
//    delete athena_moduleId;
//    delete index;
//    delete barcode;
//    delete subevent;
//    delete _particle_pdgId;
}

/*
//--------------------------------
template <class T>
TTree_hits<T>::operator hits<T> ()
//--------------------------------
{
  hits<T> hts;
  for (int i=0; i<_hit_id->size(); i++)
    hts += hit<T> ((*_hit_id)[i], (*_x)[i], (*_y)[i], (*_z)[i], (*_particle_id)[i], (*_module_ID)[i]);
//    hts += hit<T> ((*_hit_id)[i], (*_x)[i], (*_y)[i], (*_z)[i], (*_vx)[i], (*_vy)[i], (*_vz)[i], (*_particle_id)[i], (*_module_ID)[i], (*_eta_particle)[i], (*_particle_pdgId)[i]);

  return hts;
}
*/

//-----------------------------
template <class T>
void TTree_hits<T>::get (int i)
//-----------------------------
{
  assert (i>=0 && i<_size);
  _position = i;
}


//------------------------------------------
template <class T>
void TTree_hits<T>::branch (TTree* treeHits)
//------------------------------------------
{
  treeHits -> Branch ("hit_id", &_hit_id);
  treeHits -> Branch ("particle_id", "std::vector<long int>", &_particle_id);

  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
  treeHits -> Branch ("x", vector_Tname.c_str(), &_x);
  treeHits -> Branch ("y", vector_Tname.c_str(), &_y);
  treeHits -> Branch ("z", vector_Tname.c_str(), &_z);
  treeHits -> Branch ("ID", "std::vector<uint64_t>", &_module_ID);
//  treeHits -> Branch ("eta_module", &_eta_particle);
//  treeHits -> Branch ("particle_pdgId", &_particle_pdgId);
}


//------------------------------------------------------
template <class T>
void TTree_hits<T>::set_branch_address (TTree* treeHits)
//------------------------------------------------------
{
  treeHits -> SetBranchAddress ("hit_id", &_hit_id);
  treeHits -> SetBranchAddress ("x", &_x);
  treeHits -> SetBranchAddress ("y", &_y);
  treeHits -> SetBranchAddress ("z", &_z);
  treeHits -> SetBranchAddress ("particle_id", (&_particle_id));
  treeHits -> SetBranchAddress ("ID", &_module_ID);
//  treeHits -> SetBranchAddress ("eta_particle", &_eta_particle);
//  treeHits -> SetBranchAddress ("particle_pdgId", &_particle_pdgId);
//_size = _hit_id.size();
//_position = 0;
}


//----------------------------------------
template <class T>
void TTree_hits<T>::push_back (hit<T>& ht)
//----------------------------------------
{
  (*_hit_id).push_back (ht.hit_id());
  (*_x).push_back (ht.x());
  (*_y).push_back (ht.y());
  (*_z).push_back (ht.z());
  (*_particle_id).push_back (ht.particle_id());
  (*_module_ID).push_back (ht.module_ID());
  _size++;
//  (*_eta_particle).push_back (ht.eta_particle());
//  (*_particle_pdgId).push_back (ht.particle_pdgId());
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
  _size = (*_hit_id).size();
}


#endif
