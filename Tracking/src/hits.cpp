#ifndef __hits_cpp
#define __hits_cpp

#ifndef __hits_hpp
#include "hits.hpp"
#endif


//----------------
template <class T>
hits<T>::hits ()
//----------------
{
  _size = 0;
}


//----------------------------------------------
template <class T>
hits<T>& hits<T>::operator = (const hits<T>& ht)
//----------------------------------------------
{
  _size = ht._size;
  _HitsMap = ht._HitsMap;

  return *this;
}


//----------------------------------------------
template <class T>
hits<T>& hits<T>::operator += (const hit<T>& ht)
//----------------------------------------------
{
  _size++;
  _HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));

  return *this;
}


//---------------------------------------------------------
template <class Tf>
bool operator == (const hits<Tf>& ht1, const hits<Tf>& ht2)
//---------------------------------------------------------
{
  bool test = true;

/*
  test *= ((*ht1.hit_id) == (*ht2.hit_id));
  if (test) test *= ((*ht1.particle_id) == (*ht2.particle_id));
  if (test) test *= ((*ht1.x) == (*ht2.x));
  if (test) test *= ((*ht1.y) == (*ht2.y));
  if (test) test *= ((*ht1.z) == (*ht2.z));
  if (test) test *= ((*ht1.module_ID) == (*ht2.module_ID));
*/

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
        _HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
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
      _HitsMap.insert (std::pair<int long, hit<T>> (ht.module_ID(), ht));
      _size++;
    }
}


#endif
