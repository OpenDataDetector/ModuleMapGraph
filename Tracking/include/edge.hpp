/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022 ROUGIER Charline
 * copyright © 2022 COLLARD Christophe
 * copyright © 2022 Centre National de la Recherche Scientifique
 * copyright © 2022 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_INCLUDE_EDGE_HPP_
#define TRACKING_INCLUDE_EDGE_HPP_

#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __assert_h
#include <assert.h>
#endif

#ifndef __TMath_h
#include <TMath.h>
#endif

//----------------------------------
template <class T>
inline T Phi(const T& x, const T& y)
//----------------------------------
{
  return atan2(y,x); 
}

//--------------------------------
template <class T>
inline T R(const T& x, const T& y)
//--------------------------------
{
  return sqrt (pow(x,2) + pow(y,2)); 
}

//----------------------------------------------
template <class T>
inline T Eta(const T& x, const T& y, const T& z)
//----------------------------------------------
{
  T r = R(x,y);
  T r3 = sqrt(pow(r,2) + pow(z,2));
  T theta = acos(z/r3);

  return -log(tan(theta*0.5));
}

// =============
// Edge features
// =============

//----------------------------------------------------------------
template <class T>
inline T Dphi (const T& x1, const T& y1, const T& x2, const T& y2)
//----------------------------------------------------------------
{
  T phi1 = Phi (x1, y1);
  T phi2 = Phi (x2, y2);
  T dphi = phi2 - phi1;

  if (dphi > TMath::Pi()) dphi -= 2 * TMath::Pi();
  if (dphi < -TMath::Pi()) dphi += 2 * TMath::Pi();

  return dphi;
}

#endif
