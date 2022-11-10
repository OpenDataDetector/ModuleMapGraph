#ifndef __particles_hpp
#include "particles.hpp"
#endif


//---------------------
particles::particles ()
//---------------------
{
  event_id = new vector<int>;
  particle_id = new vector<int long>;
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
particles::~particles ()
//----------------------
{
  delete event_id;
  delete particle_id;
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


/*
//------------------------------------------------------------
particle& particles::operator [] (long int paticuleID) const
//------------------------------------------------------------
{
  return *this;
}
*/


//---------------------------------------------------
particles& particles::operator = (const particles& p)
//---------------------------------------------------
{
  // do not allocate memory for *this pointers since operator = of class vector does the job
  *event_id = *p.event_id;
  *particle_id = *p.particle_id;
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
bool operator == (const particles& p1, const particles& p2)
//---------------------------------------------------------
{
  bool test = true;

  test *= ((*p1.event_id) == (*p2.event_id));
  if (test) test *= ((*p1.particle_id) == (*p2.particle_id));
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
bool operator != (const particles& p1, const particles& p2)
//---------------------------------------------------------
{
  return !(p1 == p2);
}


//---------------------------------------------------
ostream& operator << (ostream& s, const particles& p)
//---------------------------------------------------
{
  s << "event ID = ";
  for (int i=0; i<(*p.event_id).size(); i++)
    s << (*p.particle_id)[i] << " ";
  cout << endl;

/*
  s << "particle ID = " << p.particle_id[0] << endl;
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
void particles::branch (TTree* treeModuleTriplets)
//------------------------------------------------
{
  treeModuleTriplets -> Branch ("event_id", "std::vector<int>", &event_id);
  treeModuleTriplets -> Branch ("particle_id", "std::vector<int long>", &particle_id);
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
void particles::set_branch_address (TTree* treeModuleTriplets)
//------------------------------------------------------------
{
  treeModuleTriplets -> SetBranchAddress ("event_id", &event_id);
  treeModuleTriplets -> SetBranchAddress ("particle_id", (&particle_id));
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


//------------------------------------------
void particles::save_TTree (string filename)
//------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventParticles = new TTree ("TreeEventParticles", "Tree containing the particles of an event' features");

  //Set up the branches
  branch (treeEventParticles);
  treeEventParticles -> Fill();
  RootFile -> cd ();
  treeEventParticles -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  cout << "particles root file written in " << filename << endl;
}


//------------------------------------------
void particles::read_TTree (string filename)
//------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "READ");
  if (!RootFile) throw invalid_argument ("Cannot open file " + filename);

  TTree* treeEventParticles = (TTree*) RootFile -> Get ("TreeEventParticles");
  set_branch_address (treeEventParticles);
  int nb_entries = treeEventParticles -> GetEntries();

  treeEventParticles -> GetEntry(0);
  int last_subevent = (*subevent)[0];
  subevent_table.push_back (last_subevent);
  for (int i=0; i < (*subevent).size(); i++)
    if ((*subevent)[i] != last_subevent)
      { subevent_table.push_back (i);
        last_subevent = (*subevent)[i];
      }
}


//-------------------------------------
void particles::push_back (particle& p)
//-------------------------------------
{
  bool known_event = false;
  if (!subevent_table.size())
    subevent_table.push_back (p.subevent);
  else
    { for (int i : subevent_table)
        known_event += (p.subevent == (*subevent)[i]);
      if (!known_event) subevent_table.push_back ((*subevent).size());
    }

  (*event_id).push_back (p.event_id);
  (*particle_id).push_back (p.particle_id);
  (*subevent).push_back (p.subevent);
  (*barcode).push_back (p.barcode);
  (*N_SP).push_back (p.N_SP);
  (*pdgID).push_back (p.pdgID);
  (*eta).push_back (p.eta);
  (*phi).push_back (p.phi);
  (*pT).push_back (p.pT);
  (*v_x).push_back (p.v_x);
  (*v_y).push_back (p.v_y);
  (*v_z).push_back (p.v_z);
}


//----------------------------------------
void particles::read_csv (string filename)
//----------------------------------------
{
  ostringstream ss;
  ifstream file (filename);
  if (file.fail()) throw invalid_argument ("Cannot open file " + filename);

  ss << file.rdbuf();
  istringstream sstream (ss.str());
  string record;

  while (getline (sstream, record))
    { istringstream line (record);
//    (*event_id).push_back (record[0]);
      (*particle_id).push_back (record[0]);
      (*subevent).push_back (record[1]);
      (*barcode).push_back (record[2]);
//      (*p_x).push_back (record[3]);
//      (*p_y).push_back (record[4]);
//      (*p_z).push_back (record[5]);
      (*pT).push_back (record[6]);
      (*eta).push_back (record[7]);
//      (*phi).push_back (record[6]; // missing in file
      (*v_x).push_back (record[8]);
      (*v_y).push_back (record[9]);
      (*v_z).push_back (record[10]);
//      (*N_SP).push_back (record[3]);
      (*pdgID).push_back (record[14]);
    }

  file.close ();

/*
exit(0);
  string file_info = "result.particles.txt";
  ifstream file (filename.c_str(), ios::in);
  assert (!file.fail());

  string content;
  file >> content;

  stringstream ss (content);
  vector<string> column_id;
  string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);

  assert (column_id[0] == "particle_id");
  assert (column_id[1] == "subevent");
  assert (column_id[2] == "barcode");
  assert (column_id[3] == "px");
  assert (column_id[4] == "py");
  assert (column_id[5] == "pz");
  assert (column_id[6] == "pt");
  assert (column_id[7] == "eta");
  assert (column_id[8] == "vx");
  assert (column_id[9] == "vy");
  assert (column_id[10] == "vz");
  assert (column_id[14] == "pdgId");

  for (bool eof = false; !eof;)
    { particle part;
      eof = part.read_csv (file);
      if (!eof) push_back (part);
    }

  file.close();
  */
}
