/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_INCLUDE_EDGE_CPP_
#define TRACKING_INCLUDE_EDGE_CPP_

#include "edge.hpp"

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

#endif