#ifndef __hits_cpp
#define __hits_cpp

#ifndef __hits_hpp
#include "hits.hpp"
#endif

//------------------------------
template <class T>
void hits<T>::create_multimap ()
//------------------------------
{
  for (int i=0; i<hit_id->size(); i++)
    { hit<T> ht ((*hit_id)[i], (*x)[i], (*y)[i], (*z)[i], (*particle_id)[i], (*module_ID)[i]);
      _HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
    }
}


//----------------
template <class T>
hits<T>::hits ()
//----------------
{
    hit_id = new std::vector<int>;
    x = new std::vector<T>;
    y = new std::vector<T>;
    z = new std::vector<T>;
//    vx = new vector<T>;
//    vy = new vector<T>;
//    vz = new vector<T>;
//    x_v = new vector<T>;
//    y_v = new vector<T>;
//    z_v = new vector<T>;
    particle_id = new std::vector <long int>;
//    pt_particle = new vector<T>;
//    eta_particle = new vector<T>;
//    vx_particle = new vector<T>;
//    vy_particle = new vector<T>;
//    athena_moduleId = new vector<long int>;
//    index = new vector<int>;
//    barcode = new vector<long int>;
//    subevent = new vector<int>;
//    particle_pdgId = new vector<int>;
    module_ID = new std::vector <uint64_t>;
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
//    delete vx;
//    delete vy;
//    delete vz;
//    delete x_v;
//    delete y_v;
//    delete z_v;
    delete particle_id;
//    delete pt_particle;
//    delete eta_particle;
//    delete vx_particle;
//    delete vy_particle;
//    delete athena_moduleId;
//    delete index;
//    delete barcode;
//    delete subevent;
//    delete particle_pdgId;
    delete module_ID;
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
    *hit_id = *ht.hit_id;
    *x = *ht.x;
    *y = *ht.y;
    *z = *ht.z;
    //*vx = ht.vx;
    //*vy = ht.vy;
    //*vz = ht.vz;
    //*x_v = ht.x_v;
    //*y_v = ht.y_v;
    //*z_v = ht.z_v;
    *particle_id = *ht.particle_id;
    //*pt_particle = ht.pt_particle;
    //*eta_particle = ht.eta_particle;
    //*vx_particle = ht.vx_particle;
    //*vy_particle = ht.vy_particle;
    //*athena_moduleId = ht.athena_moduleId;
    //*index = ht.index;
    //*barcode = ht.barcode;
    //*subevent = ht.subevent;
    //*particle_pdgId = ht.particle_pdgId;
    *module_ID = *ht.module_ID;

  return *this;
}


//---------------------------------------------------------
template <class Tf>
bool operator == (const hits<Tf>& ht1, const hits<Tf>& ht2)
//---------------------------------------------------------
{
  bool test = true;

  test *= ((*ht1.hit_id) == (*ht2.hit_id));
  if (test) test *= ((*ht1.particle_id) == (*ht2.particle_id));
  if (test) test *= ((*ht1.x) == (*ht2.x));
  if (test) test *= ((*ht1.y) == (*ht2.y));
  if (test) test *= ((*ht1.z) == (*ht2.z));
  if (test) test *= ((*ht1.module_ID) == (*ht2.module_ID));

  return test;
}


//-------------------------------------------------------
template <class Tf>
bool operator != (const hits<Tf>& p1, const hits<Tf>& p2)
//-------------------------------------------------------
{
  return !(p1 == p2);
}


//-------------------------------------------------------------
template <class Tf>
std::ostream& operator << (std::ostream& s, const hits<Tf>& ht)
//-------------------------------------------------------------
{
  s << "event ID = ";
  for (int i=0; i<(*ht.particle_id).size(); i++)
    s << (*ht.particle_id)[i] << " ";
  std::cout << std::endl;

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
  treeModuleTriplets -> Branch ("hit_id", "std::vector<int>", &hit_id);
  treeModuleTriplets -> Branch ("particle_id", "std::vector<long int>", &particle_id);
  
  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
  treeModuleTriplets -> Branch ("x", vector_Tname.c_str(), &x);
  treeModuleTriplets -> Branch ("y", vector_Tname.c_str(), &y);
  treeModuleTriplets -> Branch ("z", vector_Tname.c_str(), &z);
  treeModuleTriplets -> Branch ("ID", "std::vector<uint64_t>", &module_ID);
}


//----------------------------------------------------------
template <class T>
void hits<T>::set_branch_address (TTree* treeModuleTriplets)
//----------------------------------------------------------
{
  treeModuleTriplets -> SetBranchAddress ("hit_id", &hit_id);
  treeModuleTriplets -> SetBranchAddress ("particle_id", (&particle_id));
  treeModuleTriplets -> SetBranchAddress ("x", &x);
  treeModuleTriplets -> SetBranchAddress ("y", &y);
  treeModuleTriplets -> SetBranchAddress ("z", &z);
  treeModuleTriplets -> SetBranchAddress ("ID", &module_ID);
}


//---------------------------------------------
template <class T>
void hits<T>::save_TTree (std::string filename)
//---------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventHits = new TTree ("TreeEventHits", "Tree containing the hits of an event' features");

  // converts multinao of hit into standard type
  std::vector<int> *hit_idl = new std::vector<int>;
  std::vector<T> *xl = new std::vector<T>;
  std::vector<T> *yl = new std::vector<T>;
  std::vector<T> *zl = new std::vector<T>;
  std::vector<uint64_t> *particle_idl = new std::vector<uint64_t>;
  std::vector<uint64_t> *module_IDl = new std::vector<uint64_t>;

  //Set up the branches
  branch (treeEventHits);
  treeEventHits -> Fill();
  RootFile -> cd ();
  treeEventHits -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  std::cout << "hits root file written in " << filename << std::endl;

  delete hit_idl, xl, yl, zl, particle_idl, module_IDl;
}


//---------------------------------------------
template <class T>
void hits<T>::read_TTree (std::string filename)
//---------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + filename);

  TTree* treeEventHits = (TTree*) RootFile -> Get ("TreeEventHits");
  set_branch_address (treeEventHits);
  treeEventHits -> GetEntry(0);

  RootFile -> Close ();
  create_multimap ();
}


//----------------------------------
template <class T>
void hits<T>::push_back (hit<T>& ht)
//----------------------------------
{
  (*hit_id).push_back (ht._hit_id);
  (*particle_id).push_back (ht._particle_id);
  (*x).push_back (ht.x());
  (*y).push_back (ht.y());
  (*z).push_back (ht.z());
  (*module_ID).push_back (ht.module_ID());
}


//-------------------------------------------
template <class T>
void hits<T>::save_csv (std::string filename)
//-------------------------------------------
{
  std::ofstream file (filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + filename);

  std::string content = "hit_id,x,y,z,particle_id,ID \n";
  file << content;

  for (std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<float> > > it = _HitsMap.begin(); it != _HitsMap.end(); it++)
    (it->second).save_csv(file);

  file.close ();
}


//-------------------------------------------
template <class T>
void hits<T>::read_csv (std::string filename)
//-------------------------------------------
{
  std::ifstream file (filename);
  if (file.fail()) throw std::invalid_argument ("Cannot open file " + filename);

  // delete first line = comments
  std::string content;
  file >> content;

  for (bool eof = false; !eof;)
    { hit<T> ht;
      eof = ht.read_csv (file);
      if (!eof) 
        { push_back (ht);
          _HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
        }
    }

  file.close();
}

/*!
  \brief Reads csv file in one shot
  \param filename csv filename
  \n \n
  read the whole csv file as text and send each line to \ref particle::particle(string) contructor
*/

//------------------------------------------------
template <class T>
void hits<T>::read_csv_once (std::string filename)
//------------------------------------------------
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

  for (;getline (sstream, content);)
    { hit<T> ht (content);
      push_back (ht);
      _HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
    }
}


#endif
