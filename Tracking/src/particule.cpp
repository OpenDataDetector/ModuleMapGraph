#ifndef __particule_hpp
#include "particule.hpp"
#endif


//---------------------
particule::particule ()
//---------------------
{
  event_id = new vector<int>;
  particule_id = new vector<int long>;
  subevent = new vector<int>;
  barcode = new vector<int>;
  N_SP = new vector<int>;
  pdgID = new vector<int>;
  eta = new vector<float>;
  phi = new vector<float>;
  pT = new vector<float>;
  v_x = new vector<float>;
  v_y = new vector<float>;
  v_z = new vector<float>;
  cut_z0 = new vector<pair<double,double>>;
  cut_dphi = new vector<pair<double,double>>;
  cut_phiSlope = new vector<pair<double,double>>;
  cut_deta = new vector<pair<double,double>>;
  cut_diff_dzdr = new vector<double>;
  cut_diff_dxdy = new vector<double>;
}


//----------------------
particule::~particule ()
//----------------------
{
  delete event_id;
  delete particule_id;
  delete subevent;
  delete barcode;
  delete N_SP;
  delete pdgID;
  delete eta;
  delete phi;
  delete pT;
  delete v_x;
  delete v_y;
  delete v_z;
  delete cut_z0;
  delete cut_dphi,
  delete cut_phiSlope;
  delete cut_deta;
  delete cut_diff_dzdr;
  delete cut_diff_dxdy;
}


//---------------------------------------------------
particule& particule::operator = (const particule& p)
//---------------------------------------------------
{
  // do not allocate memory for *this pointers since operator = of class vector does the job
  *event_id = *p.event_id;
  *particule_id = *p.particule_id;
  *subevent = *p.subevent;
  *barcode = *p.barcode;
  *N_SP = *p.N_SP;
  *pdgID = *p.pdgID;
  *eta = *p.eta;
  *phi = *p.phi;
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

  return *this;
}


//---------------------------------------------------------
bool operator == (const particule& p1, const particule& p2)
//---------------------------------------------------------
{
  bool test = true;

  test *= ((*p1.event_id) == (*p2.event_id));
  if (test) test *= ((*p1.particule_id) == (*p2.particule_id));
  if (test) test *= ((*p1.subevent) == (*p2.subevent));
  if (test) test *= ((*p1.barcode) == (*p2.barcode));
  if (test) test *= ((*p1.N_SP) == (*p2.N_SP));
  if (test) test *= ((*p1.pdgID) == (*p2.pdgID));
  if (test) test *= ((*p1.eta) == (*p2.eta));
  if (test) test *= ((*p1.phi) == (*p2.phi));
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


//---------------------------------------------------------
bool operator != (const particule& p1, const particule& p2)
//---------------------------------------------------------
{
  return !(p1 == p2);
}


//---------------------------------------------------
ostream& operator << (ostream& s, const particule& p)
//---------------------------------------------------
{
  s << "event ID = ";
  for (int i=0; i<(*p.event_id).size(); i++)
    s << (*p.particule_id)[i] << " ";
  cout << endl;

/*
  s << "particle ID = " << p.particule_id[0] << endl;
  s << "subevent = " << p.subevent[1] << endl;
  s << "barcode = " << p.barcode[1] << endl;; 
/*
    vector<int> N_SP; //on different modules, e.g split SPs = 1
    vector<int> pdgID;
    vector<float> eta;
    vector<float> phi;
    vector<float> pT;
    vector<float> v_x;
    vector<float> v_y;
    vector<float> v_z;

    vector<pair<double,double>> cut_z0; //two entries per index: 12 and 23
    vector<pair<double,double>> cut_dphi;
    vector<pair<double,double>> cut_phiSlope;
    vector<pair<double,double>> cut_deta;

    vector<double> cut_diff_dzdr;
    vector<double> cut_diff_dxdy;
*/

  return s;
}


//------------------------------------------------
void particule::branch (TTree* treeModuleTriplets)
//------------------------------------------------
{
  treeModuleTriplets -> Branch ("event_id", "std::vector<int>", &event_id);
  treeModuleTriplets -> Branch ("particle_id", "std::vector<int long>", &particule_id);
  treeModuleTriplets -> Branch ("subevent", "std::vector<int>", &subevent);
  treeModuleTriplets -> Branch ("barcode", "std::vector<int>", &barcode); //PU or HS
  treeModuleTriplets -> Branch ("N_SP", "std::vector<int>", &N_SP); //on different modules, e.g split SPs = 1
  treeModuleTriplets -> Branch ("pdgID", "std::vector<int>", &pdgID);
  treeModuleTriplets -> Branch ("eta","std::vector<float>",&eta);
  treeModuleTriplets -> Branch ("phi", "std::vector<float>", &phi);
  treeModuleTriplets -> Branch ("pT", "std::vector<float>", &pT);
  treeModuleTriplets -> Branch ("v_x", "std::vector<float>", &v_x);
  treeModuleTriplets -> Branch ("v_y", "std::vector<float>", &v_y);
  treeModuleTriplets -> Branch ("v_z", "std::vector<float>", &v_z);
  treeModuleTriplets -> Branch ("cut_z0", "std::vector<std::pair<double,double>>", &cut_z0); //two entries per index: 12 and 23
  treeModuleTriplets -> Branch ("cut_dphi", "std::vector<std::pair<double,double>>", &cut_dphi);
  treeModuleTriplets -> Branch ("cut_phiSlope", "std::vector<std::pair<double,double>>", &cut_phiSlope);
  treeModuleTriplets -> Branch ("cut_deta", "std::vector<std::pair<double,double>>", &cut_deta);
  treeModuleTriplets -> Branch ("cut_diff_dzdr", "std::vector<double>", &cut_diff_dzdr);
  treeModuleTriplets -> Branch ("cut_diff_dxdy", "std::vector<double>", &cut_diff_dxdy);
}


//------------------------------------------------------------
void particule::set_branch_address (TTree* treeModuleTriplets)
//------------------------------------------------------------
{
  treeModuleTriplets -> SetBranchAddress ("event_id", &event_id);
  treeModuleTriplets -> SetBranchAddress ("particle_id", (&particule_id));
  treeModuleTriplets -> SetBranchAddress ("subevent", &subevent);
  treeModuleTriplets -> SetBranchAddress ("barcode", &barcode);
  treeModuleTriplets -> SetBranchAddress ("N_SP", &N_SP);
  treeModuleTriplets -> SetBranchAddress ("pdgID", &pdgID);
  treeModuleTriplets -> SetBranchAddress ("eta", &eta);
  treeModuleTriplets -> SetBranchAddress ("phi", &phi);
  treeModuleTriplets -> SetBranchAddress ("pT", &pT);
  treeModuleTriplets -> SetBranchAddress ("v_x", &v_x);
  treeModuleTriplets -> SetBranchAddress ("v_y", &v_y);
  treeModuleTriplets -> SetBranchAddress ("v_z", &v_z);
  treeModuleTriplets -> SetBranchAddress ("cut_z0", &cut_z0);
  treeModuleTriplets -> SetBranchAddress ("cut_dphi", &cut_dphi);
  treeModuleTriplets -> SetBranchAddress ("cut_phiSlope", &cut_phiSlope);
  treeModuleTriplets -> SetBranchAddress ("cut_deta", &cut_deta);
  treeModuleTriplets -> SetBranchAddress ("cut_diff_dzdr", &cut_diff_dzdr);
  treeModuleTriplets -> SetBranchAddress ("cut_diff_dxdy", &cut_diff_dxdy);
}
