#ifndef __particle_hpp
#include "particle.hpp"
#endif


/*!
  \brief Constructor that analyzes csv text and initializes object data
  \param csv_content string containing object data in csv format
  \n \n
  Analyzes csv string, extracts values from the stream and stores them in the object variables
*/

//---------------------------------------------
template <class T>
particle<T>::particle (std::string csv_content)
//---------------------------------------------
{
  std::stringstream ss (csv_content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);

  std::istringstream (column_id[0]) >> particle_id;
  std::istringstream (column_id[1]) >> subevent;
  std::istringstream (column_id[2]) >> barcode;
  std::istringstream (column_id[3]) >> p_x;
  std::istringstream (column_id[4]) >> p_y;
  std::istringstream (column_id[5]) >> p_z;

  std::vector<int> N_SP; //on different modules, e.g split SPs = 1
  std::vector<float> phi;
  std::istringstream (column_id[6]) >> pT;
  std::istringstream (column_id[7]) >> eta;
  std::istringstream (column_id[8]) >> v_x;
  std::istringstream (column_id[9]) >> v_y;
  std::istringstream (column_id[10]) >> v_z;
  std::istringstream (column_id[14]) >> pdgID;
}


/*!
  \brief Output stream for particle
  \param ostream s output stream
  \param particle p single particle
  \n \n
  overloads operator << for particle (send to ostream particle data informations)
*/

//----------------------------------------------------------------
template <class Tf>
std::ostream& operator << (std::ostream& s, const particle<Tf>& p)
//----------------------------------------------------------------
{
  s << "event ID = " << std::endl;
  s << "particle ID = " << p.particle_id << std::endl;
  s << "subevent = " << p.subevent << std::endl;
  s << "barcode = " << p.barcode << std::endl;
  s << "px = " << p.p_x << std::endl;
  s << "py = " << p.p_y << std::endl;
  s << "pz = " << p.p_z << std::endl;
//    int N_SP; //on different modules, e.g split SPs = 1
  s << "pgdID = " << p.pdgID << std::endl;
//    float eta;
//    float phi;
  s << "pT = " << p.pT << std::endl;
  s << "eta = " << p.eta << std::endl;
  s << "vx = " << p.v_x << std::endl;
  s << "vy = " << p.v_y << std::endl;
  s << "vz = " << p.v_z << std::endl;
  s << std::endl;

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


/*!
  \brief Create TTree branches
  \param TTree treeModuleTriplet TTree pointer
  \n \n
  Builds TTree branches to store particle data in root format
*/

//--------------------------------------------------
template <class T>
void particle<T>::branch (TTree* treeModuleTriplets)
//--------------------------------------------------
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


/*!
  \brief Creates TTree branches from data
  \param TTree treeModuleTriplet TTree pointer
  \n \n
  Builds TTree branch to read particle data in root format
*/

//--------------------------------------------------------------
template <class T>
void particle<T>::set_branch_address (TTree* treeModuleTriplets)
//--------------------------------------------------------------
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


/*!
  \brief Read particle data from csv file
  \param file ifstream name
  \n \n
  Gets line from file and converts csv, extracts and stores data in particle object
*/

//----------------------------------------------
template <class T>
bool particle<T>::read_csv (std::ifstream& file)
//----------------------------------------------
{
  std::string content;
  file >> content;
  if (file.eof()) return true;
  (*this) = particle (content);

  return false; // not the eof
}
