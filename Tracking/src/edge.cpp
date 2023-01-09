#ifndef __edge_hpp
#include "edge.hpp"
#endif

//--------------------------------------------------------------------
template <class T>
edge<T>::edge (const T& deta, const T& dphi, const T& dr, const T& dz)
//--------------------------------------------------------------------
{
  _dEta = deta;
  _dPhi = dphi;
  _dr = dr;
  _dz = dz;
}


//---------------------------------------------
template <class T>
edge<T>& edge<T>::operator = (const edge<T>& e)
//---------------------------------------------
{
  _dEta = e._dEta;
  _dPhi = e._dPhi;
  _dr = e._dr;
  _dz = e._dz;

  return (*this);
}
