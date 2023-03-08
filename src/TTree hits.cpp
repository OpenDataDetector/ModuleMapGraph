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
    _particle_ID = new std::vector <long int>;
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
  _size = 0;
  _position = -1;
}


//--------------------------
template <class T>
TTree_hits<T>::TTree_hits ()
//--------------------------
{
  allocate_memory();
}


//--------------------------------------------------
template <class T>
TTree_hits<T>::TTree_hits (const TTree_hits<T>& TTh)
//--------------------------------------------------
{
  *this = TTh;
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
    delete _particle_ID;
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


//-----------------------------------------------------------------
template <class T>
TTree_hits<T>& TTree_hits<T>::operator = (const TTree_hits<T>& TTh)
//-----------------------------------------------------------------
{
  assert (!_size || _size == TTh._size);
  assert (TTh._size);
  if (!_size) allocate_memory();
  _size = TTh._size;
  _position = TTh._position;
  for (int i=0; i<_size; i++)
    { (*_hit_id).push_back ((*TTh._hit_id)[i]);
      (*_x).push_back ((*TTh._x)[i]);
      (*_y).push_back ((*TTh._y)[i]);
      (*_z).push_back ((*TTh._z)[i]);
      (*_particle_ID).push_back ((*TTh._particle_ID)[i]);
      (*_module_ID).push_back ((*TTh._module_ID)[i]);
    }
  _moduleID_TTreeHits_map = TTh._moduleID_TTreeHits_map;

  return *this;
}

//-----------------------------------------------------------------------
template <class Tf>
bool operator == (const TTree_hits<Tf>& TTh1, const TTree_hits<Tf>& TTh2)
//-----------------------------------------------------------------------
{
  bool test = (TTh1._size >= 0);
  test *= (TTh1._size == TTh2._size);

  for (int i=0; i<TTh1._size && test; i++)
    { test *= (TTh1._hit_id[i] == TTh2._hit_id[i]);
      test *= (TTh1._x[i] == TTh2._x[i]);
      test *= (TTh1._y[i] == TTh2._y[i]);
      test *= (TTh1._z[i] == TTh2._z[i]);
      test *= (TTh1._particle_ID[i] == TTh2._particle_ID[i]);
      test *= (TTh1._module_ID[i] == TTh2._module_ID[i]);
    }

  return test;
}


//-----------------------------------------------------------------------
template <class Tf>
bool operator != (const TTree_hits<Tf>& TTh1, const TTree_hits<Tf>& TTh2)
//-----------------------------------------------------------------------
{
  return !(TTh1==TTh2);
}


//-----------------------------
template <class T>
void TTree_hits<T>::get (int i)
//-----------------------------
{
  assert (i>=0 && i<_size);
  _position = i;
}


//------------------------------
template <class T>
hit<T> TTree_hits<T>::get_hit ()
//------------------------------
{
  return hit<T> ((*_hit_id)[_position], (*_x)[_position], (*_y)[_position], (*_z)[_position], (*_particle_ID)[_position], (*_module_ID)[_position]);
}


//------------------------------------------
template <class T>
void TTree_hits<T>::branch (TTree* treeHits)
//------------------------------------------
{
  treeHits -> Branch ("hit_id", &_hit_id);
  treeHits -> Branch ("particle_ID", "std::vector<long int>", &_particle_ID);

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
  treeHits -> SetBranchAddress ("particle_ID", (&_particle_ID));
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
  (*_particle_ID).push_back (ht.particle_id());
  (*_module_ID).push_back (ht.module_ID());

  _moduleID_TTreeHits_map.insert (std::pair<uint64_t, int> (ht.module_ID(), _size));
  _size++;
//  (*_eta_particle).push_back (ht.eta_particle());
//  (*_particle_pdgId).push_back (ht.particle_pdgId());
}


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

  for (int i=0; i<_size; i++)
    _moduleID_TTreeHits_map.insert (std::pair<uint64_t, int> ((*_module_ID)[i], i));
}


#endif
