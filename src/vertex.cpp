/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_VERTEX_CPP_
#define TRACKING_VERTEX_CPP_

#include "vertex.hpp"

//-------------------------------------------------------------------
template <class T>
vertex<T>::vertex (const T& r, const T& phi, const T& z, const T& id)
//-------------------------------------------------------------------
{
  _r = r;
  _phi = phi;
  _z = z;
  _hit_id = id;
}

#endif