#ifndef __hit_hpp
#include "hit.hpp"
#endif

//-----------------------------------
template <class T>
hit<T>::hit (std::string csv_content)
//-----------------------------------
{
  std::stringstream ss (csv_content);
  std::vector<std::string> column_id;
  std::string line;
  char delim = ',';
  for (;getline (ss, line, delim);)
      column_id.push_back (line);

  std::istringstream (column_id[0]) >> _hit_id;
  std::istringstream (column_id[1]) >> _x;
  std::istringstream (column_id[2]) >> _y;
  std::istringstream (column_id[3]) >> _z;
  std::istringstream (column_id[6]) >> _particle_id;
  std::istringstream (column_id[28]) >> _ID;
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

  return test;
}


//-------------------------------------------------------
template <class Tf>
bool operator != (const hit<Tf>& ht1, const hit<Tf>& ht2)
//-------------------------------------------------------
{
  return !(ht1 == ht2);
}


//-----------------------------------------
template <class T>
void hit<T>::save_csv (std::ofstream& file)
//-----------------------------------------
{
  std::string delim = ",";
  file << _hit_id << delim << _x << delim << _y << delim << _z << delim << _particle_id << delim << _ID << std::endl;
}


//-----------------------------------------
template <class T>
bool hit<T>::read_csv (std::ifstream& file)
//-----------------------------------------
{
  std::string content;
  file >> content;
  if (file.eof()) return true;
  (*this) = hit (content);

  return false; // not the eof
}

