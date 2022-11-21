#ifndef __hits_hpp
#include "hits.hpp"
#endif


//----------------
template <class T>
hits<T>::hits ()
//----------------
{
    hit_id = new vector<int>;
    x = new vector<T>;
    y = new vector<T>;
    z = new vector<T>;
    vx = new vector<T>;
    vy = new vector<T>;
    vz = new vector<T>;
    x_v = new vector<T>;
    y_v = new vector<T>;
    z_v = new vector<T>;
    particle_id = new vector <long int>;
    pt_particle = new vector<T>;
    eta_particle = new vector<T>;
    vx_particle = new vector<T>;
    vy_particle = new vector<T>;
    athena_moduleId = new vector<long int>;
    index = new vector<int>;
    barcode = new vector<long int>;
    subevent = new vector<int>;
    particle_pdgId = new vector<int>;
}


//----------------
template <class T>
hits<T>::~hits ()
//----------------
{
    delete hit_id;
    delete x;
    delete y;
    delete z;
    delete vx;
    delete vy;
    delete vz;
    delete x_v;
    delete y_v;
    delete z_v;
    delete particle_id;
    delete pt_particle;
    delete eta_particle;
    delete vx_particle;
    delete vy_particle;
    delete athena_moduleId;
    delete index;
    delete barcode;
    delete subevent;
    delete particle_pdgId;
}


/*
//------------------------------------------------------------
particle& particles::operator [] (long int paticuleID) const
//------------------------------------------------------------
{
  return *this;
}
*/


//----------------------------------------------
template <class T>
hits<T>& hits<T>::operator = (const hits<T>& ht)
//----------------------------------------------
{
  // do not allocate memory for *this pointers since operator = of class vector does the job
    *hit_id = ht.hit_id;
    *x = ht.x;
    *y = ht.y;
    *z = ht.z;
    *vx = ht.vx;
    *vy = ht.vy;
    *vz = ht.vz;
    *x_v = ht.x_v;
    *y_v = ht.y_v;
    *z_v = ht.z_v;
    *particle_id = ht.particle_id;
    *pt_particle = ht.pt_particle;
    *eta_particle = ht.eta_particle;
    *vx_particle = ht.vx_particle;
    *vy_particle = ht.vy_particle;
    *athena_moduleId = ht.athena_moduleId;
    *index = ht.index;
    *barcode = ht.barcode;
    *subevent = ht.subevent;
    *particle_pdgId = ht.particle_pdgId;

  return *this;
}


//-------------------------------------------------------
template <class Tf>
bool operator == (const hits<Tf>& p1, const hits<Tf>& p2)
//-------------------------------------------------------
{
  bool test = true;
  exit(0);
  // to compute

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


//-------------------------------------------------------
template <class Tf>
bool operator != (const hits<Tf>& p1, const hits<Tf>& p2)
//-------------------------------------------------------
{
  return !(p1 == p2);
}


//-------------------------------------------------------
template <class Tf>
ostream& operator << (ostream& s, const hits<Tf>& p)
//-------------------------------------------------------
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


//----------------------------------------------
template <class T>
void hits<T>::branch (TTree* treeModuleTriplets)
//----------------------------------------------
{
/*
  treeModuleTriplets -> Branch ("event_id", "std::vector<int>", &event_id);
  treeModuleTriplets -> Branch ("particle_id", "std::vector<int long>", &particle_id);
  treeModuleTriplets -> Branch ("subevent", "std::vector<int>", &subevent);
  treeModuleTriplets -> Branch ("barcode", "std::vector<int>", &barcode); //PU or HS
  treeModuleTriplets -> Branch ("N_SP", "std::vector<int>", &N_SP); //on different modules, e.g split SPs = 1
  treeModuleTriplets -> Branch ("pdgID", "std::vector<int>", &pdgID);

  string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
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
  */
}


//----------------------------------------------------------
template <class T>
void hits<T>::set_branch_address (TTree* treeModuleTriplets)
//----------------------------------------------------------
{
/*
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
*/
}


//----------------------------------------
template <class T>
void hits<T>::save_TTree (string filename)
//----------------------------------------
{
/*
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventParticles = new TTree ("TreeEventParticles", "Tree containing the particles of an event' features");

  //Set up the branches
  branch (treeEventParticles);
  treeEventParticles -> Fill();
  RootFile -> cd ();
  treeEventParticles -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  cout << "particles root file written in " << filename << endl;
*/
}


//----------------------------------------
template <class T>
void hits<T>::read_TTree (string filename)
//----------------------------------------
{
  /*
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
      */
}


//----------------------------------
template <class T>
void hits<T>::push_back (hit<T>& ht)
//----------------------------------
{
/*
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


//--------------------------------------
template <class T>
void hits<T>::save_csv (string filename)
//--------------------------------------
{
  ostringstream ss;
  ofstream file (filename);
  if (file.fail()) throw invalid_argument ("Cannot open file " + filename);

  int size = (*particle_id).size();
  string content = "hit_id,x,y,z,particle_id,\n";
  string delim = ",";
  for (int i=0; i<size; i++)
    { content += (*hit_id)[i] + delim + (*x)[i] + delim + (*y)[i] + delim + (*z)[i] + delim + (*particle_id)[i];
//      content +=  (*v_x)[i] + delim + (*v_y)[i] + delim + (*v_z)[i] + delim + (*pdgID)[i] + delim;
      content += "\n";
    }

  file << content;
  file.close ();
}


//--------------------------------------
template <class T>
void hits<T>::read_csv (string filename)
//--------------------------------------
{
  ostringstream ss;
  ifstream file (filename);
  if (file.fail()) throw invalid_argument ("Cannot open file " + filename);

  // delete first line = comments
  string content;
  file >> content;

  for (bool eof = false; !eof;)
    { hit<T> ht;
      eof = ht.read_csv (file);
      if (!eof) push_back (ht);
    }
  file.close ();
}

/*!
  \brief Reads csv file in one shot
  \param filename csv filename
  \n \n
  read the whole csv file as text and send each line to \ref particle::particle(string) contructor
*/

//-------------------------------------------
template <class T>
void hits<T>::read_csv_once (string filename)
//-------------------------------------------
{
  ostringstream ss;
  ifstream file (filename);
  if (file.fail()) throw invalid_argument ("Cannot open file " + filename);

  // block reading
  ss << file.rdbuf();
  file.close ();

  istringstream sstream (ss.str());
  string content;
  // delete first line = comments
  getline (sstream, content);
  cout << content << endl;
  cout << "start reading data\n";

  for (;getline (sstream, content);)
    { hit<T> ht (content);
      push_back (ht);
    }
}