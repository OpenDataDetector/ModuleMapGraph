/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __TTree_particles_cpp
#define __TTree_particles_cpp

#ifndef __TTree_particles_hpp
#include "TTree particles.hpp"
#endif


//-----------------------------------------
template <class T>
void TTree_particles<T>::allocate_memory ()
//-----------------------------------------
{
  _event_id = new std::vector<int>;
  _particle_ID = new std::vector<uint64_t>;
  _subevent = new std::vector<int>; //PU or HS
  _barcode = new std::vector<int>;
  _N_SP = new std::vector<int>; //on different modules, e.g split SPs = 1
  _pdgID = new std::vector<int>;
  _eta = new std::vector<T>;
//  phi = new std::vector<T>;
  _pT = new std::vector<T>;
  _vx = new std::vector<T>;
  _vy = new std::vector<T>;
  _vz = new std::vector<T>;

  _cut_z0 = new std::vector<std::pair<double,double>>; //two entries per index: 12 and 23
  _cut_dphi = new std::vector<std::pair<double,double>>;
  _cut_phiSlope = new std::vector<std::pair<double,double>>;
  _cut_deta = new std::vector<std::pair<double,double>>;

  _cut_diff_dzdr = new std::vector<double>;
  _cut_diff_dxdy = new std::vector<double>;

  _size = 0;
  _position = -1;
}


//------------------------------------
template <class T>
TTree_particles<T>::TTree_particles ()
//------------------------------------
{
  allocate_memory();
}


//---------------------------------------------------------------
template <class T>
TTree_particles<T>::TTree_particles (const TTree_particles<T>& p)
//---------------------------------------------------------------
{
  allocate_memory ();
  if (p._size)
    { _size = p._size;
      _position = p._position;

      *_event_id = *p._event_id;
      *_particle_ID = *p._particle_ID;
      *_subevent = *p._subevent;
      *_barcode = *p._barcode;
      *_N_SP = *p._N_SP;
      *_pdgID = *p._pdgID;
      *_eta = *p._eta;
//  *phi = *p.phi;
      *_pT = *p._pT;
      *_vx = *p._vx;
      *_vy = *p._vy;
      *_vz = *p._vz;

      *_cut_z0 = *p._cut_z0;
      *_cut_dphi = *p._cut_dphi;
      *_cut_phiSlope = *p._cut_phiSlope;
      *_cut_deta = *p._cut_deta;

      *_cut_diff_dzdr = *p._cut_diff_dzdr;
      *_cut_diff_dxdy = *p._cut_diff_dxdy;

      _particleID_TTreeParticles_map = p._particleID_TTreeParticles_map;
    }
}


//---------------------------------------------------
template <class T>
TTree_particles<T>::TTree_particles (particles<T>& p)
//---------------------------------------------------
{
  allocate_memory();
  for (std::_Rb_tree_iterator <std::pair <const uint64_t, particle<T> > > it=p.begin(); it!=p.end(); ++it)
    push_back (it->second);

  _size = p.size();
}


//-------------------------------------
template <class T>
TTree_particles<T>::~TTree_particles ()
//-------------------------------------
{
  _size = 0;
  _position = -1;
  delete _event_id;
  delete _particle_ID;
  delete _subevent;
  delete _barcode;
  delete _N_SP;
  delete _pdgID;
  delete _eta;
//  delete phi;
  delete _pT;
  delete _vx;
  delete _vy;
  delete _vz;

  delete _cut_z0;
  delete _cut_dphi;
  delete _cut_phiSlope;
  delete _cut_deta;

  delete _cut_diff_dzdr;
  delete _cut_diff_dxdy;
}


//------------------------------------------
template <class T>
TTree_particles<T>::operator particles<T> ()
//------------------------------------------
{
  particles<T> p;
  for (int i=0; i<_particle_ID->size(); i++)
    p += particle<T> ((*_event_id)[i], (*_particle_ID)[i], (*_subevent)[i], (*_barcode)[i], (*_N_SP)[i], (*_pdgID)[i], (*_eta)[i], (*_pT)[i], (*_vx)[i], (*_vy)[i], (*_vz)[i], (*_cut_z0)[i], (*_cut_dphi)[i], (*_cut_phiSlope)[i], (*_cut_deta)[i], (*_cut_diff_dzdr)[i], (*_cut_diff_dxdy)[i]);

//    p += particle<T> ((*_event_id)[i], (*_particle_ID)[i], (*_subevent)[i], (*_barcode)[i], (*_N_SP)[i], (*_pdgID)[i], (*_eta)[i], (*phi)[i], (*_pT)[i], (*_vx)[i], (*_vy)[i], (*_vz)[i], (*_cut_z0)[i], (*_cut_dphi)[i], (*_cut_phiSlope)[i], (*_cut_deta)[i]);//, (*_cut_diff_dzdr)[i], (*_cut_diff_dxdy)[i]);

  return p;
}


//------------------------------------------------------------------------------
template <class T>
TTree_particles<T>& TTree_particles<T>::operator = (const TTree_particles<T>& p)
//------------------------------------------------------------------------------
{
  assert (!_size || _size == p._size);
  assert (p._size);

  if (!(*_event_id).size()) allocate_memory ();
  _size = p._size;
  _position = p._position;

  *_event_id = *p._event_id;
  *_particle_ID = *p._particle_ID;
  *_subevent = *p._subevent;
  *_barcode = *p._barcode;
  *_N_SP = *p._N_SP;
  *_pdgID = *p._pdgID;
  *_eta = *p._eta;
//  *phi = *p.phi;
  *_pT = *p._pT;
  *_vx = *p._vx;
  *_vy = *p._vy;
  *_vz = *p._vz;

  *_cut_z0 = *p._cut_z0;
  *_cut_dphi = *p._cut_dphi;
  *_cut_phiSlope = *p._cut_phiSlope;
  *_cut_deta = *p._cut_deta;

  *_cut_diff_dzdr = *p._cut_diff_dzdr;
  *_cut_diff_dxdy = *p._cut_diff_dxdy;

  _particleID_TTreeParticles_map = p._particleID_TTreeParticles_map;

  return *this;
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator == (const TTree_particles<Tf>& p1, const TTree_particles<Tf>& p2)
//-----------------------------------------------------------------------------
{
  bool test = (p1._size >= 0);
  test *= (p1._size == p2._size);

  if (test) test *= (*p1._event_id == *p2._event_id);
  if (test) test *= ((*p1._particle_ID) == (*p2._particle_ID));
  if (test) test *= ((*p1._subevent) == (*p2._subevent));
  if (test) test *= ((*p1._barcode) == (*p2._barcode));
  if (test) test *= ((*p1._N_SP) == (*p2._N_SP));
  if (test) test *= ((*p1._pdgID) == (*p2._pdgID));
  if (test) test *= ((*p1._eta) == (*p2._eta));
  //if (test) test *= ((*p1.phi) == (*p2.phi));
  if (test) test *= ((*p1._pT) == (*p2._pT));
  if (test) test *= ((*p1._vx) == (*p2._vx));
  if (test) test *= ((*p1._vy) == (*p2._vy));
  if (test) test *= ((*p1._vz) == (*p2._vz));
  if (test) test *= ((*p1._cut_z0) == (*p2._cut_z0));
  if (test) test *= ((*p1._cut_dphi) == (*p2._cut_dphi));
  if (test) test *= ((*p1._cut_phiSlope) == (*p2._cut_phiSlope));
  if (test) test *= ((*p1._cut_deta) == (*p2._cut_deta));
  if (test) test *= ((*p1._cut_diff_dzdr) == (*p2._cut_diff_dzdr));
  if (test) test *= ((*p1._cut_diff_dxdy) == (*p2._cut_diff_dxdy));

  return test;
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator != (const TTree_particles<Tf>& p1, const TTree_particles<Tf>& p2)
//-----------------------------------------------------------------------------
{
  return !(p1 == p2);
}


//----------------------------------------
template <class T>
void TTree_particles<T>::get (int i) const
//----------------------------------------
{
  assert (i>=0 && i<_size);
  _position = i;
}


//------------------------------------------------------
template <class T>
void TTree_particles<T>::getID (const uint64_t& i) const
//------------------------------------------------------
{
  _position = -1;
  std::_Rb_tree_const_iterator<std::pair<const uint64_t,int> > ptr = _particleID_TTreeParticles_map.find(i);
  if (ptr != _particleID_TTreeParticles_map.end())
    { _position = ptr->second;
      assert (_position>=0 && _position<_size);
    }
}


//---------------------------------------------
template <class T>
particle<T> TTree_particles<T>::get_particle ()
//---------------------------------------------
{
  return particle<T> ((*_event_id)[_position], (*_particle_ID)[_position], (*_subevent)[_position], (*_barcode)[_position], (*_N_SP)[_position], (*_pdgID)[_position], (*_eta)[_position], (*_pT)[_position], (*_vx)[_position], (*_vy)[_position], (*_vz)[_position], (*_cut_z0)[_position], (*_cut_dphi)[_position], (*_cut_phiSlope)[_position], (*_cut_deta)[_position], (*_cut_diff_dzdr)[_position], (*_cut_diff_dxdy)[_position]);
}


//--------------------------------------------------------
template <class T>
int TTree_particles<T>::find_particle (const uint64_t& ID)
//--------------------------------------------------------
{
  int p = -1;
  p = _particleID_TTreeParticles_map.find (ID) -> second;
  std::cout << p << " / " << ID << std::endl;

  return p;
}

//----------------------------------------------------
template <class T>
void TTree_particles<T>::branch (TTree* treeParticles)
//----------------------------------------------------
{
  treeParticles -> Branch ("event_id", &_event_id);
  treeParticles -> Branch ("particle_id", &_particle_ID);
  treeParticles -> Branch ("subevent", &_subevent);
  treeParticles -> Branch ("barcode", &_barcode);
  treeParticles -> Branch ("N_SP", &_N_SP);
  treeParticles -> Branch ("pdgID", &_pdgID);

//  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
//  treeParticles -> Branch ("eta", vector_Tname.c_str(), &_eta);
//  treeParticles -> Branch ("phi", vector_Tname.c_str(), &phi);
  treeParticles -> Branch ("eta", &_eta);
  treeParticles -> Branch ("pT", &_pT);
  treeParticles -> Branch ("v_x", &_vx);
  treeParticles -> Branch ("v_y", &_vy);
  treeParticles -> Branch ("v_z", &_vz);

  treeParticles -> Branch ("cut_z0", &_cut_z0);
  treeParticles -> Branch ("cut_dphi", &_cut_dphi);
  treeParticles -> Branch ("cut_phiSlope", &_cut_phiSlope);
  treeParticles -> Branch ("cut_deta", &_cut_deta);

  treeParticles -> Branch ("cut_diff_dzdr", &_cut_diff_dzdr);
  treeParticles -> Branch ("cut_diff_dxdy", &_cut_diff_dxdy);
}


//----------------------------------------------------------------
template <class T>
void TTree_particles<T>::set_branch_address (TTree* treeParticles)
//----------------------------------------------------------------
{
  treeParticles -> SetBranchAddress ("event_id", (&_event_id));
  treeParticles -> SetBranchAddress ("particle_id", (&_particle_ID));
  treeParticles -> SetBranchAddress ("subevent", &_subevent);
  treeParticles -> SetBranchAddress ("barcode", &_barcode);
  treeParticles -> SetBranchAddress ("N_SP", &_N_SP);
  treeParticles -> SetBranchAddress ("pdgID", &_pdgID);

  treeParticles -> SetBranchAddress ("eta", &_eta);
//  treeParticles -> SetBranchAddress ("phi", &phi);
  treeParticles -> SetBranchAddress ("pT", &_pT);
  treeParticles -> SetBranchAddress ("v_x", &_vx);
  treeParticles -> SetBranchAddress ("v_y", &_vy);
  treeParticles -> SetBranchAddress ("v_z", &_vz);

  treeParticles -> SetBranchAddress ("cut_z0", &_cut_z0);
  treeParticles -> SetBranchAddress ("cut_dphi", &_cut_dphi);
  treeParticles -> SetBranchAddress ("cut_phiSlope", &_cut_phiSlope);
  treeParticles -> SetBranchAddress ("cut_deta", &_cut_deta);

  treeParticles -> SetBranchAddress ("cut_diff_dzdr", &_cut_diff_dzdr);
  treeParticles -> SetBranchAddress ("cut_diff_dxdy", &_cut_diff_dxdy);
}


//-------------------------------------------------
template <class T>
void TTree_particles<T>::push_back (particle<T>& p)
//-------------------------------------------------
{
  (*_event_id).push_back(p.event_id());
  (*_particle_ID).push_back (p.particle_ID());
  (*_subevent).push_back (p.subevent());
  (*_barcode).push_back (p.barcode());
  (*_N_SP).push_back (p.N_SP());
  (*_pdgID).push_back (p.pdgID());
  (*_eta).push_back (p.eta());
//  (*phi).push_back (p.phi());
  (*_pT).push_back (p.pT());
  (*_vx).push_back (p.v_x());
  (*_vy).push_back (p.v_y());
  (*_vz).push_back (p.v_z());

  (*_cut_z0).push_back (p.cut_z0());
  (*_cut_dphi).push_back (p.cut_dphi());
  (*_cut_phiSlope).push_back (p.cut_phiSlope());
  (*_cut_deta).push_back (p.cut_deta());

  (*_cut_diff_dzdr).push_back (p.cut_diff_dzdr());
  (*_cut_diff_dxdy).push_back (p.cut_diff_dxdy());

  _particleID_TTreeParticles_map.insert (std::pair<uint64_t, int> (p.particle_ID(), _size));
  _size++;
}


/*
//-----------------------------------------------------
template <class T>
void TTree_hits<T>::create_hits_multimap (hits<T>& hts)
//-----------------------------------------------------
{
  for (int i=0; i<hit_id->size(); i++)
    { hit<T> ht ((*hit_id)[i], (*x)[i], (*y)[i], (*z)[i], (*_particle_ID)[i], (*module_ID)[i]);
      hts += HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
    }
}
*/

//---------------------------------------------------------
template <class T>
void TTree_particles<T>::save (const std::string& filename)
//---------------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventParticles = new TTree ("TreeEventParticles", "Tree containing the particles of an event' features");

  // Set up the branches
  branch (treeEventParticles);
  treeEventParticles -> Fill();
  RootFile -> cd ();
  treeEventParticles -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  std::cout << "particles root file written in " << filename << std::endl;
}


//---------------------------------------------------------
template <class T>
void TTree_particles<T>::read (const std::string& filename)
//---------------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + filename);

  TTree* treeEventParticles = (TTree*) RootFile -> Get ("TreeEventParticles");
  set_branch_address (treeEventParticles);
  treeEventParticles -> GetEntry(0);

  RootFile -> Close ();

  _size = (*_particle_ID).size();

  for (int i=0; i<_size; i++)
    _particleID_TTreeParticles_map.insert (std::pair<uint64_t, int> ((*_particle_ID)[i], i));
}


#endif
