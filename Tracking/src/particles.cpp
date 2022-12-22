#ifndef __particles_hpp
#include "particles.hpp"
#endif


//------------------------
template <class T>
particles<T>::particles ()
//------------------------
{
  event_id = new std::vector<int>;
  particle_id = new std::vector<int long>;
  subevent = new std::vector<int>;
  barcode = new std::vector<int>;
  N_SP = new std::vector<int>;
  pdgID = new std::vector<int>;
  eta = new std::vector<T>;
  phi = new std::vector<T>;
  pT = new std::vector<T>;
  v_x = new std::vector<T>;
  v_y = new std::vector<T>;
  v_z = new std::vector<T>;
  cut_z0 = new std::vector<std::pair<double,double>>;
  cut_dphi = new std::vector<std::pair<double,double>>;
  cut_phiSlope = new std::vector<std::pair<double,double>>;
  cut_deta = new std::vector<std::pair<double,double>>;
  cut_diff_dzdr = new std::vector<double>;
  cut_diff_dxdy = new std::vector<double>;
}


//-------------------------
template <class T>
particles<T>::~particles ()
//-------------------------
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


//------------------------------------------------------------
template <class T>
particles<T>& particles<T>::operator = (const particles<T>& p)
//------------------------------------------------------------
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


//-----------------------------------------------------------------
template <class Tf>
bool operator == (const particles<Tf>& p1, const particles<Tf>& p2)
//-----------------------------------------------------------------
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


//-----------------------------------------------------------------
template <class Tf>
bool operator != (const particles<Tf>& p1, const particles<Tf>& p2)
//-----------------------------------------------------------------
{
  return !(p1 == p2);
}


//-----------------------------------------------------------------
template <class Tf>
std::ostream& operator << (std::ostream& s, const particles<Tf>& p)
//-----------------------------------------------------------------
{
  s << "event ID = ";
  for (int i=0; i<(*p.particle_id).size(); i++)
    s << (*p.particle_id)[i] << " ";
  std::cout << std::endl;

/*
  s << "particle ID = " << p.particle_id[0] << endl;
  s << "subevent = " << p.subevent[1] << endl;
  s << "barcode = " << p.barcode[1] << endl;; 
/*
    std::vector<int> N_SP; //on different modules, e.g split SPs = 1
    std::vector<int> pdgID;
    std::vector<float> eta;
    std::vector<float> phi;
    std::vector<float> pT;
    std::vector<float> v_x;
    std::vector<float> v_y;
    std::vector<float> v_z;

    std::vector<pair<double,double>> cut_z0; //two entries per index: 12 and 23
    std::vector<pair<double,double>> cut_dphi;
    std::vector<pair<double,double>> cut_phiSlope;
    std::vector<pair<double,double>> cut_deta;

    std::vector<double> cut_diff_dzdr;
    std::vector<double> cut_diff_dxdy;
*/

  return s;
}


//---------------------------------------------------
template <class T>
void particles<T>::branch (TTree* treeModuleTriplets)
//---------------------------------------------------
{
  treeModuleTriplets -> Branch ("event_id", "std::vector<int>", &event_id);
  treeModuleTriplets -> Branch ("particle_id", "std::vector<int long>", &particle_id);
  treeModuleTriplets -> Branch ("subevent", "std::vector<int>", &subevent);
  treeModuleTriplets -> Branch ("barcode", "std::vector<int>", &barcode); //PU or HS
  treeModuleTriplets -> Branch ("N_SP", "std::vector<int>", &N_SP); //on different modules, e.g split SPs = 1
  treeModuleTriplets -> Branch ("pdgID", "std::vector<int>", &pdgID);

  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
  treeModuleTriplets -> Branch ("eta", vector_Tname.c_str(), &eta);
  treeModuleTriplets -> Branch ("phi", vector_Tname.c_str(), &phi);
  treeModuleTriplets -> Branch ("pT", vector_Tname.c_str(), &pT);
  treeModuleTriplets -> Branch ("v_x", vector_Tname.c_str(), &v_x);
  treeModuleTriplets -> Branch ("v_y", vector_Tname.c_str(), &v_y);
  treeModuleTriplets -> Branch ("v_z", vector_Tname.c_str(), &v_z);

  treeModuleTriplets -> Branch ("cut_z0", "std::vector<std::pair<double,double>>", &cut_z0); //two entries per index: 12 and 23
  treeModuleTriplets -> Branch ("cut_dphi", "std::vector<std::pair<double,double>>", &cut_dphi);
  treeModuleTriplets -> Branch ("cut_phiSlope", "std::vector<std::pair<double,double>>", &cut_phiSlope);
  treeModuleTriplets -> Branch ("cut_deta", "std::vector<std::pair<double,double>>", &cut_deta);
  treeModuleTriplets -> Branch ("cut_diff_dzdr", "std::vector<double>", &cut_diff_dzdr);
  treeModuleTriplets -> Branch ("cut_diff_dxdy", "std::vector<double>", &cut_diff_dxdy);
}


//---------------------------------------------------------------
template <class T>
void particles<T>::set_branch_address (TTree* treeModuleTriplets)
//---------------------------------------------------------------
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


//--------------------------------------------------
template <class T>
void particles<T>::save_TTree (std::string filename)
//--------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventParticles = new TTree ("TreeEventParticles", "Tree containing the particles of an event' features");

  //Set up the branches
  branch (treeEventParticles);
  treeEventParticles -> Fill();
  RootFile -> cd ();
  treeEventParticles -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  std::cout << "particles root file written in " << filename << std::endl;
}


//--------------------------------------------------
template <class T>
void particles<T>::read_TTree (std::string filename)
//--------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + filename);

  TTree* treeEventParticles = (TTree*) RootFile -> Get ("TreeEventParticles");
  set_branch_address (treeEventParticles);
//  int nb_entries = treeEventParticles -> GetEntries();
  treeEventParticles -> GetEntry(0);
  RootFile -> Close ();

  // build subevent table (events are ordered by increasing order of subevent value - stores in this table the coefficient of first new subevent)
  int last_subevent = (*subevent)[0];
  subevent_table.push_back (last_subevent);
  for (int i=0; i < (*subevent).size(); i++)
    if ((*subevent)[i] != last_subevent)
      { subevent_table.push_back (i);
        last_subevent = (*subevent)[i];
      }
}


//-------------------------------------------------
template <class T>
void particles<T>::push_back (const particle<T>& p)
//-------------------------------------------------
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

/*
  int last_subevent = (*subevent)[0];
  subevent_table.push_back (last_subevent);
  for (int i=0; i < (*subevent).size(); i++)
    if ((*subevent)[i] != last_subevent)
      { subevent_table.push_back (i);
        last_subevent = (*subevent)[i];
      }
*/
}


//------------------------------------------------
template <class T>
void particles<T>::save_csv (std::string filename)
//------------------------------------------------
{
  std::ostringstream ss;
  std::ofstream file (filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + filename);

  int size = (*particle_id).size();
  std::string content = "particle_id,subevent,barcode,pt,eta,vx,vy,vz,pdgId\n";
  std::string delim = ",";
  for (int i=0; i<size; i++)
    { content += (*particle_id)[i] + delim + (*subevent)[i] + delim + (*barcode)[i] + delim + (*pT)[i] + delim + (*eta)[i] + delim;
      content +=  (*v_x)[i] + delim + (*v_y)[i] + delim + (*v_z)[i] + delim + (*pdgID)[i] + delim;
      content += "\n";
    }

  file << content;
  file.close ();
}


//------------------------------------------------
template <class T>
void particles<T>::read_csv (std::string filename)
//------------------------------------------------
{
  std::ifstream file (filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + filename);

  // delete first line = comments
  std::string content;
  file >> content;

  for (bool eof = false; !eof;)
    { particle<T> p;
      eof = p.read_csv (file);
      if (!eof) push_back (p);
    }

  file.close ();
}

/*!
  \brief Reads csv file in one shot
  \param filename csv filename
  \n \n
  read the whole csv file as text and send each line to \ref particle::particle(string) contructor
*/

//-----------------------------------------------------
template <class T>
void particles<T>::read_csv_once (std::string filename)
//-----------------------------------------------------
{
  std::ostringstream ss;
  std::ifstream file (filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + filename);

  // block reading
  ss << file.rdbuf();
  file.close ();

  std::istringstream sstream (ss.str());
  std::string content;
  // delete first line = comments
  getline (sstream, content);
  std::cout << content << std::endl;
  std::cout << "start reading data\n";

  for (;getline (sstream, content);)
    { particle<T> p (content);
      push_back (p);
    }
}