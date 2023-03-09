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
  particle_id = new std::vector<uint64_t>;
  subevent = new std::vector<int>; //PU or HS
  barcode = new std::vector<int>;
  N_SP = new std::vector<int>; //on different modules, e.g split SPs = 1
  pdgID = new std::vector<int>;
  eta = new std::vector<T>;
//  phi = new std::vector<T>;
  pT = new std::vector<T>;
  v_x = new std::vector<T>;
  v_y = new std::vector<T>;
  v_z = new std::vector<T>;

  cut_z0 = new std::vector<std::pair<double,double>>; //two entries per index: 12 and 23
  cut_dphi = new std::vector<std::pair<double,double>>;
  cut_phiSlope = new std::vector<std::pair<double,double>>;
  cut_deta = new std::vector<std::pair<double,double>>;

  cut_diff_dzdr = new std::vector<double>;
  cut_diff_dxdy = new std::vector<double>;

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


//------------------------------------------------------------
template <class T>
TTree_particles<T>::TTree_particles (const TTree_particles& p)
//------------------------------------------------------------
{
  allocate_memory ();
  _size = p._size;
  _position = p._position;

  *_event_id = *p._event_id;
  *particle_id = *p.particle_id;
  *subevent = *p.subevent;
  *barcode = *p.barcode;
  *N_SP = *p.N_SP;
  *pdgID = *p.pdgID;
  *eta = *p.eta;
//  *phi = *p.phi;
  *pT = *p.pT;
  *v_x = *p.v_x;
  *v_y = *p.v_y;
  *v_z = *p.v_z;

  *cut_z0 = *p.cut_z0;
  *cut_dphi = *p.cut_dphi;
  *cut_phiSlope = *p.cut_phiSlope;
  *cut_deta = *p.cut_deta;

  *cut_diff_dzdr = *p.cut_diff_dzdr;
  *cut_diff_dxdy = *p.cut_diff_dxdy;

  _particleID_TTreeParticles_map = p._particleID_TTreeParticles_map;
}


//---------------------------------------------------
template <class T>
TTree_particles<T>::TTree_particles (particles<T>& p)
//---------------------------------------------------
{
  allocate_memory();
  for (std::_Rb_tree_iterator <std::pair <const uint64_t, particle<T> > > it=p.begin(); it!=p.end(); ++it)
    push_back (it->second);

      // converts multinap of particles into standard type
}


//-------------------------------------
template <class T>
TTree_particles<T>::~TTree_particles ()
//-------------------------------------
{
  _size = 0;
  _position = -1;
  delete _event_id;
  delete particle_id;
  delete subevent;
  delete barcode;
  delete N_SP;
  delete pdgID;
  delete eta;
//  delete phi;
  delete pT;
  delete v_x;
  delete v_y;
  delete v_z;

  delete cut_z0;
  delete cut_dphi;
  delete cut_phiSlope;
  delete cut_deta;

  delete cut_diff_dzdr;
  delete cut_diff_dxdy;
}


//------------------------------------------
template <class T>
TTree_particles<T>::operator particles<T> ()
//------------------------------------------
{
  particles<T> p;
  for (int i=0; i<particle_id->size(); i++)
    p += particle<T> ((*_event_id)[i], (*particle_id)[i], (*subevent)[i], (*barcode)[i], (*N_SP)[i], (*pdgID)[i], (*eta)[i], (*pT)[i], (*v_x)[i], (*v_y)[i], (*v_z)[i], (*cut_z0)[i], (*cut_dphi)[i], (*cut_phiSlope)[i], (*cut_deta)[i], (*cut_diff_dzdr)[i], (*cut_diff_dxdy)[i]);
  _size++;
//    p += particle<T> ((*_event_id)[i], (*particle_id)[i], (*subevent)[i], (*barcode)[i], (*N_SP)[i], (*pdgID)[i], (*eta)[i], (*phi)[i], (*pT)[i], (*v_x)[i], (*v_y)[i], (*v_z)[i], (*cut_z0)[i], (*cut_dphi)[i], (*cut_phiSlope)[i], (*cut_deta)[i]);//, (*cut_diff_dzdr)[i], (*cut_diff_dxdy)[i]);

  return p;
}


//------------------------------------------------------------------------------
template <class T>
TTree_particles<T>& TTree_particles<T>::operator = (const TTree_particles<T>& p)
//------------------------------------------------------------------------------
{
  if (!(*_event_id).size()) allocate_memory ();
  _size = p._size;
  _position = p._position;

  *_event_id = *p._event_id;
  *particle_id = *p.particle_id;
  *subevent = *p.subevent;
  *barcode = *p.barcode;
  *N_SP = *p.N_SP;
  *pdgID = *p.pdgID;
  *eta = *p.eta;
//  *phi = *p.phi;
  *pT = *p.pT;
  *v_x = *p.v_x;
  *v_y = *p.v_y;
  *v_z = *p.v_z;

  *cut_z0 = *p.cut_z0;
  *cut_dphi = *p.cut_dphi;
  *cut_phiSlope = *p.cut_phiSlope;
  *cut_deta = *p.cut_deta;

  *cut_diff_dzdr = *p.cut_diff_dzdr;
  *cut_diff_dxdy = *p.cut_diff_dxdy;

  _particleID_TTreeParticles_map = p._particleID_TTreeParticles_map;

  return *this;
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator == (const TTree_particles<Tf>& p1, const TTree_particles<Tf>& p2)
//-----------------------------------------------------------------------------
{
  bool test = (p1._size == p2._size);

  if (test) test *= (*p1._event_id == *p2._event_id);
  if (test) test *= ((*p1.particle_id) == (*p2.particle_id));
  if (test) test *= ((*p1.subevent) == (*p2.subevent));
  if (test) test *= ((*p1.barcode) == (*p2.barcode));
  if (test) test *= ((*p1.N_SP) == (*p2.N_SP));
  if (test) test *= ((*p1.pdgID) == (*p2.pdgID));
  if (test) test *= ((*p1.eta) == (*p2.eta));
  //if (test) test *= ((*p1.phi) == (*p2.phi));
  if (test) test *= ((*p1.pT) == (*p2.pT));
  if (test) test *= ((*p1.v_x) == (*p2.v_x));
  if (test) test *= ((*p1.v_y) == (*p2.v_y));
  if (test) test *= ((*p1.v_z) == (*p2.v_z));
  if (test) test *= ((*p1.cut_z0) == (*p2.cut_z0));
  if (test) test *= ((*p1.cut_dphi) == (*p2.cut_dphi));
  if (test) test *= ((*p1.cut_phiSlope) == (*p2.cut_phiSlope));
  if (test) test *= ((*p1.cut_deta) == (*p2.cut_deta));
  if (test) test *= ((*p1.cut_diff_dzdr) == (*p2.cut_diff_dzdr));
  if (test) test *= ((*p1.cut_diff_dxdy) == (*p2.cut_diff_dxdy));

  return test;
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator != (const TTree_particles<Tf>& p1, const TTree_particles<Tf>& p2)
//-----------------------------------------------------------------------------
{
  return !(p1 == p2);
}


//----------------------------------------------------
template <class T>
void TTree_particles<T>::branch (TTree* treeParticles)
//----------------------------------------------------
{
  treeParticles -> Branch ("event_id", "std::vector<int>", &_event_id);
  treeParticles -> Branch ("particle_id", "std::vector<long int>", &particle_id);
  treeParticles -> Branch ("subevent", "std::vector<int>", &subevent);
  treeParticles -> Branch ("barcode", "std::vector<int>", &barcode);
  treeParticles -> Branch ("N_SP", "std::vector<int>", &N_SP);
  treeParticles -> Branch ("pdgID", "std::vector<int>", &pdgID);

  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
  treeParticles -> Branch ("eta", vector_Tname.c_str(), &eta);
//  treeParticles -> Branch ("phi", vector_Tname.c_str(), &phi);
  treeParticles -> Branch ("pT", vector_Tname.c_str(), &pT);
  treeParticles -> Branch ("v_x", vector_Tname.c_str(), &v_x);
  treeParticles -> Branch ("v_y", vector_Tname.c_str(), &v_y);
  treeParticles -> Branch ("v_z", vector_Tname.c_str(), &v_z);

  treeParticles -> Branch ("cut_z0", "std::vector<std::pair<double,double>>", &cut_z0);
  treeParticles -> Branch ("cut_dphi", "std::vector<std::pair<double,double>>", &cut_dphi);
  treeParticles -> Branch ("cut_phiSlope", "std::vector<std::pair<double,double>>", &cut_phiSlope);
  treeParticles -> Branch ("cut_deta", "std::vector<std::pair<double,double>>", &cut_deta);

  treeParticles -> Branch ("cut_diff_dzdr", "std::vector<double>", &cut_diff_dzdr);
  treeParticles -> Branch ("cut_diff_dxdy", "std::vector<double>", &cut_diff_dxdy);
}


//----------------------------------------------------------------
template <class T>
void TTree_particles<T>::set_branch_address (TTree* treeParticles)
//----------------------------------------------------------------
{
  treeParticles -> SetBranchAddress ("event_id", (&_event_id));
  treeParticles -> SetBranchAddress ("particle_id", (&particle_id));
  treeParticles -> SetBranchAddress ("subevent", &subevent);
  treeParticles -> SetBranchAddress ("barcode", &barcode);
  treeParticles -> SetBranchAddress ("N_SP", &N_SP);
  treeParticles -> SetBranchAddress ("pdgID", &pdgID);

  treeParticles -> SetBranchAddress ("eta", &eta);
//  treeParticles -> SetBranchAddress ("phi", &phi);
  treeParticles -> SetBranchAddress ("pT", &pT);
  treeParticles -> SetBranchAddress ("v_x", &v_x);
  treeParticles -> SetBranchAddress ("v_y", &v_y);
  treeParticles -> SetBranchAddress ("v_z", &v_z);

  treeParticles -> SetBranchAddress ("cut_z0", &cut_z0);
  treeParticles -> SetBranchAddress ("cut_dphi", &cut_dphi);
  treeParticles -> SetBranchAddress ("cut_phiSlope", &cut_phiSlope);
  treeParticles -> SetBranchAddress ("cut_deta", &cut_deta);

  treeParticles -> SetBranchAddress ("cut_diff_dzdr", &cut_diff_dzdr);
  treeParticles -> SetBranchAddress ("cut_diff_dxdy", &cut_diff_dxdy);
}


//-------------------------------------------------
template <class T>
void TTree_particles<T>::push_back (particle<T>& p)
//-------------------------------------------------
{
  (*_event_id).push_back(p.event_id());
  (*particle_id).push_back (p.particle_ID());
  (*subevent).push_back (p.subevent());
  (*barcode).push_back (p.barcode());
  (*N_SP).push_back (p.N_SP());
  (*pdgID).push_back (p.pdgID());
  (*eta).push_back (p.eta());
//  (*phi).push_back (p.phi());
  (*pT).push_back (p.pT());
  (*v_x).push_back (p.v_x());
  (*v_y).push_back (p.v_y());
  (*v_z).push_back (p.v_z());

  (*cut_z0).push_back (p.cut_z0());
  (*cut_dphi).push_back (p.cut_dphi());
  (*cut_phiSlope).push_back (p.cut_phiSlope());
  (*cut_deta).push_back (p.cut_deta());

  (*cut_diff_dzdr).push_back (p.cut_diff_dzdr());
  (*cut_diff_dxdy).push_back (p.cut_diff_dxdy());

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
    { hit<T> ht ((*hit_id)[i], (*x)[i], (*y)[i], (*z)[i], (*particle_id)[i], (*module_ID)[i]);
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
//  create_multimap ();
// get   _event_id from filename
}


#endif
