/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_INCLUDE_EDGE_HPP_
#define TRACKING_INCLUDE_EDGE_HPP_

#ifndef __cplusplus
#error Must use C++ for the type edge
#endif

#ifndef __assert_h
#include <assert.h>
#endif

#include <iostream>
#include <iomanip>

#ifndef __TMath_h
#include <TMath.h>
#endif

#ifndef __TTree_hits
#include <TTree hits>
#endif

#ifndef __hit
#include <hit>
#endif

template <class T> class graph;

//===========================
template <class T> class edge
//===========================
{
  template<class Tf> friend void graph<Tf>::save (const std::string&, const std::string&);

  private:
    T _dEta;
    T _dPhi;
    T _dr;
    T _dz;

  public:
    edge () {_dEta = _dPhi = _dr = _dz = 0;}
    edge (const T&, const T&, const T&, const T&);
    ~edge () {}

    edge<T>& operator = (const edge<T>&);

//    T& dEta () {return _dEta;}
//    T& dPhi () {return _dPhi;}
//    T& dr () {return _dr;}
//    T& dz () {return _dz;}
};


//----------------------------------
template <class T>
inline T Phi(const T& x, const T& y)
//----------------------------------
{
  return atan2(y,x); 
}

// =============
// Edge features
// =============


//------------------------------------------
template <class T>
inline T Dphi (const T& phi1, const T& phi2)
//------------------------------------------
{
  T dphi = phi2 - phi1;

  if (dphi > TMath::Pi()) dphi -= 2 * TMath::Pi();
  if (dphi < -TMath::Pi()) dphi += 2 * TMath::Pi();

  return dphi;
}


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

//---------------------------------------------
template <class T>
inline T Phi_Slope (const T& dphi, const T& dr)
//---------------------------------------------
{
  T phi_slope = -999;

  if (abs (dr) > 0)
    phi_slope = dphi / dr;
  else
    { // if dr==0 but dphi non null : put float highest value 
      // if dr==0 && dphi == 0 : put 0 (phi do not change) 
      if (dphi > 0)
        phi_slope = std::numeric_limits<T>::max();
      else if (dphi < 0)
        phi_slope = -std::numeric_limits<T>::max();
      else
        phi_slope = 0;
    }

    return phi_slope;
}


//-----------------------------------------------------
template <class T>
inline T Phi_Slope (const hit<T>& h1, const hit<T>& h2)
//-----------------------------------------------------
{
  T dphi = Dphi (h1.x(), h1.y(), h2.x(), h2.y());
  T dr   = h2.R() - h1.R();
  T phi_slope = -999;

  if (abs (dr) > 0)
    phi_slope = dphi / dr;
  else
    { // if dr==0 but dphi non null : put float highest value 
      // if dr==0 && dphi == 0 : put 0 (phi do not change) 
      if (dphi > 0)
        phi_slope = std::numeric_limits<T>::max();
      else if (dphi < 0)
        phi_slope = -std::numeric_limits<T>::max();
      else
        phi_slope = 0;
    }

    return phi_slope;
}

/*
//-----------------------------------------------
template <class T>
inline T Z0 (const hit<T>& h1, const hit<T>& h2)
//-----------------------------------------------
{
  T dz = h2.z() - h1.z();
  T r1 = h1.R();
  T dr = h2.R() - r1;

  T z0 = -999;

  if (abs (dr) > 0)
    z0 = h1.z() - r1 * dz / dr;
  else
    { // if dr==0, put float highest value instead of "inf"
      // +max() if z2 >= z1
      // -max() if z1 < z2 (we assume that in principle r2>r1)
      z0 = (dz>=0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
    }

  return z0;
}


//-------------------------------------------------
template <class T>
inline T Z0 (const T& z1, const T& z2, const T& r1, const T& r2)
//-------------------------------------------------
{
  T dr = r2 - r1;
  T dz = z2 - z1;

  T z0 = -999;

  if (abs (dr) > 0)
    z0 = z1 - r1 * dz / dr;
  else
    { // if dr==0, put float highest value instead of "inf"
      // +max() if z2 >= z1
      // -max() if z1 < z2 (we assume that in principle r2>r1)
      z0 = (dz>=0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
    }

  return z0;
}
*/

//-----------------------------------------------------------------------
template <class T>
inline T Diff_dydx (const hit<T>& h1, const hit<T>& h2, const hit<T>& h3)
//-----------------------------------------------------------------------
{
//////////////////////////////////////////
// !!!!!!!!!! typo dy_12 = y1 - y2 !!!!!!
//////////////////////////////////////////
  T dy_12 = h2.y() - h1.y();
  T dy_23 = h2.y() - h3.y();
  T dx_12 = h1.x() - h2.x();
  T dx_23 = h2.x() - h3.x();

  T diff_dydx= 999;
  if (dx_12 && dx_23)
    diff_dydx = (dy_12 / dx_12) - (dy_23 / dx_23);
  else if (dx_12)
    diff_dydx = ((dy_12 / dx_12) >= 0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else if (dx_23)
    diff_dydx = ((-dy_23 / dx_23) >= 0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else
    diff_dydx = 0;

    return diff_dydx;
}

//----------------------------------------------------------------------------------------
template <class T>
inline T Diff_dydx (const TTree_hits<T>& TTh, const int& h1, const int& h2, const int& h3)
//----------------------------------------------------------------------------------------
{
  T dy_12, dy_23;
  dy_12 = dy_23 = TTh.y(h2);
//////////////////////////////////////////
// !!!!!!!!!! typo dy_12 = y1 - y2 !!!!!!
//////////////////////////////////////////
  dy_12 -= TTh.y(h1);
  dy_23 -= TTh.y(h3);
  T dx_12 = TTh.x(h1) - TTh.x(h2);
  T dx_23 = TTh.x(h2) - TTh.x(h3);

  T diff_dydx= 999;
  if (dx_12 && dx_23)
    diff_dydx = (dy_12 / dx_12) - (dy_23 / dx_23);
  else if (dx_12)
    diff_dydx = ((dy_12 / dx_12) >= 0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else if (dx_23)
    diff_dydx = ((-dy_23 / dx_23) >= 0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else
    diff_dydx = 0;

    return diff_dydx;
}

//-----------------------------------------------------------------------
template <class T>
inline T Diff_dzdr (hit<T>& h1, const hit<T>& h2, const hit<T>& h3)
//-----------------------------------------------------------------------
{
  T dz_12 = h2.z() - h1.z();
  T dz_23 = h3.z() - h2.z();
  T dr_12 = h2.R() - h1.R();
  T dr_23 = h3.R() - h2.R();

  T diff_dzdr = 999;

  if (dr_12 && dr_23)
    diff_dzdr = (dz_12 / dr_12) - (dz_23 / dr_23);
  else if (dr_12)
    diff_dzdr = ((dz_12 / dr_12) >= 0 )? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else if (dr_23)
    diff_dzdr = ((-dz_23 / dr_23) >= 0 )? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else
    diff_dzdr = 0;

    return diff_dzdr;
}

//----------------------------------------------------------------------------------------
template <class T>
inline T Diff_dzdr (const TTree_hits<T>& TTh, const int& h1, const int& h2, const int& h3)
//----------------------------------------------------------------------------------------
{
  T dz_12 = TTh.z(h2) - TTh.z(h1);
  T dz_23 = TTh.z(h3) - TTh.z(h2);
  T dr_12 = TTh.R(h2) - TTh.z(h1);
  T dr_23 = TTh.R(h3) - TTh.z(h2);

  T diff_dzdr = 999;

  if (dr_12 && dr_23)
    diff_dzdr = (dz_12 / dr_12) - (dz_23 / dr_23);
  else if (dr_12)
    diff_dzdr = ((dz_12 / dr_12) >= 0 )? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else if (dr_23)
    diff_dzdr = ((-dz_23 / dr_23) >= 0 )? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else
    diff_dzdr = 0;

    return diff_dzdr;
}

#endif
