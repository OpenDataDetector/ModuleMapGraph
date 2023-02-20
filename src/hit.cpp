/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_SRC_HIT_CPP_
#define TRACKING_SRC_HIT_CPP_

#include "hit.hpp"

//---------------------------------------------------------------------------
template <class T>
hit<T>::hit (const std::map<std::string,int>& index, std::string csv_content)
//---------------------------------------------------------------------------
{
  std::stringstream ss (csv_content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);

  std::istringstream (column_id[index.find("hit_id")->second]) >> _hit_id;
  std::istringstream (column_id[index.find("x")->second]) >> _x;
  std::istringstream (column_id[index.find("y")->second]) >> _y;
  std::istringstream (column_id[index.find("z")->second]) >> _z;
  std::istringstream (column_id[index.find("particle_id")->second]) >> _particle_id;
  std::istringstream (column_id[index.find("ID")->second]) >> _ID;
}


//-----------------------------------------------------------------------------------------------------------------------------------
template <class T>
hit<T>::hit(const uint64_t& hit_id_, const T& x_, const T& y_, const T& z_, const uint64_t& particle_id_, const uint64_t& module_ID_)
//-----------------------------------------------------------------------------------------------------------------------------------
{
  _hit_id = hit_id_;
  _x = x_;
  _y = y_;
  _z = z_;
  _particle_id = particle_id_;
  _ID = module_ID_;
}


//-------------------------------------------------------
template <class Tf>
bool operator == (const hit<Tf>& ht1, const hit<Tf>& ht2)
//-------------------------------------------------------
{
  bool test = ((ht1._hit_id) == (ht2._hit_id));
  if (test) test *= ((ht1._particle_id) == (ht2._particle_id));
  if (test) test *= ((ht1._x) == (ht2._x));
  if (test) test *= ((ht1._y) == (ht2._y));
  if (test) test *= ((ht1._z) == (ht2._z));
  if (test) test *= ((ht1._ID) == (ht2._ID));

  return true; //test;
}


//-------------------------------------------------------
template <class Tf>
bool operator != (const hit<Tf>& ht1, const hit<Tf>& ht2)
//-------------------------------------------------------
{
  return !(ht1 == ht2);
}


//--------------------
template <class T>
void hit<T>::branch ()
//--------------------
{
  _HitTTree -> Branch ("hit_id", &_hit_id);
  _HitTTree -> Branch ("particle_id", &_particle_id);

  _HitTTree -> Branch ("x", &_x);
  _HitTTree -> Branch ("y", &_y);
  _HitTTree -> Branch ("z", &_z);
  _HitTTree -> Branch ("ID", &_ID);
}


//--------------------------------
template <class T>
void hit<T>::set_branch_address ()
//--------------------------------
{
  _HitTTree -> SetBranchAddress ("hit_id", &_hit_id);
  _HitTTree -> SetBranchAddress ("particle_id", &_particle_id);
  _HitTTree -> SetBranchAddress ("x", &_x);
  _HitTTree -> SetBranchAddress ("y", &_y);
  _HitTTree -> SetBranchAddress ("z", &_z);
  _HitTTree -> SetBranchAddress ("ID", &_ID);
}


//-----------------------------------------
template <class T>
void hit<T>::save_csv (std::ofstream& file)
//-----------------------------------------
{
  std::string delim = ",";
  file << _hit_id << delim << _x << delim << _y << delim << _z << delim << _particle_id << delim << _ID << std::endl;
}


//---------------------------------------------------------------------------------
template <class T>
bool hit<T>::read_csv (const std::map<std::string,int>& index, std::ifstream& file)
//---------------------------------------------------------------------------------
{
  //get event_id from filename
  std::string content;
  file >> content;

  if (file.eof()) return true;
  (*this) = hit (index, content);

  return false; // not the eof
}

#endif