#ifndef __particle_hpp
#include "particle.hpp"
#endif


/*!
  \brief Constructor that analyzes csv text and initializes object data
  \param csv_content string containing object data in csv format
  \n \n
  Analyzes csv string, extracts values from the stream and stores them in the object variables
*/

//----------------------------------------
template <class T>
particle<T>::particle (string csv_content)
//----------------------------------------
{
  stringstream ss (csv_content);
  vector<string> column_id;
  string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);

  istringstream (column_id[0]) >> particle_id;
  istringstream (column_id[1]) >> subevent;
  istringstream (column_id[2]) >> barcode;
  istringstream (column_id[3]) >> p_x;
  istringstream (column_id[4]) >> p_y;
  istringstream (column_id[5]) >> p_z;

  vector<int> N_SP; //on different modules, e.g split SPs = 1
  vector<float> phi;
  istringstream (column_id[6]) >> pT;
  istringstream (column_id[7]) >> eta;
  istringstream (column_id[8]) >> v_x;
  istringstream (column_id[9]) >> v_y;
  istringstream (column_id[10]) >> v_z;
  istringstream (column_id[14]) >> pdgID;
}


/*!
  \brief Output stream for particle
  \param ostream s output stream
  \param particle p single particle
  \n \n
  overloads operator << for particle (send to ostream particle data informations)
*/

//------------------------------------------------------
template <class Tf>
ostream& operator << (ostream& s, const particle<Tf>& p)
//------------------------------------------------------
{
  s << "event ID = " << endl;
  s << "particle ID = " << p.particle_id << endl;
  s << "subevent = " << p.subevent << endl;
  s << "barcode = " << p.barcode << endl;
  s << "px = " << p.p_x << endl;
  s << "py = " << p.p_y << endl;
  s << "pz = " << p.p_z << endl;
//    int N_SP; //on different modules, e.g split SPs = 1
  s << "pgdID = " << p.pdgID << endl;
//    float eta;
//    float phi;
  s << "pT = " << p.pT << endl;
  s << "eta = " << p.eta << endl;
  s << "vx = " << p.v_x << endl;
  s << "vy = " << p.v_y << endl;
  s << "vz = " << p.v_z << endl;
  s << endl;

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

//-----------------------------------------
template <class T>
bool particle<T>::read_csv (ifstream& file)
//-----------------------------------------
{
  string content;
  file >> content;
  if (file.eof()) return true;
  (*this) = particle (content);

  return false; // not the eof
}
