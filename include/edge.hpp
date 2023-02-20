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

#include <iostream>
#include <iomanip>

#ifndef __TMath_h
#include <TMath.h>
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
    edge () {}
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

//--------------------------------
template <class T>
inline T R(const T& x, const T& y)
//--------------------------------
{
/*
double x1 = 0;
x1 += x;
double y1 = 0;
y1+=y;
  if (sqrt(x*x + y*y) != sqrt (pow(x,2) + pow(y,2)))
    {
      std::cout << "x = " << std::setprecision(8) << x << std::endl;
      std::cout << "y = " << std::setprecision(8) << y << std::endl;
      std::cout << "x*x + y*y = " << std::setprecision(8) << x*x + y*y << std::endl;
      std::cout << "pow = " << std::setprecision(8) << pow(x,2) + pow(y,2) << std::endl;
      std::cout << "delta = " << x*x + y*y - pow(x,2) - pow(y,2) << std::endl;
      std::cout << "delta = " << x1*x1 + y1*y1 - x*x - y*y << std::endl;
      std::cout << "delta = " << x1*x1 + y1*y1 - pow(x,2) - pow(y,2) << std::endl;
      std::cout << "delta = " << x1*x1 + y1*y1 - pow(x1,2) - pow(y1,2) << std::endl;
      exit(0);
    }
*/

  return sqrt (x*x + y*y);
}

//--------------------------------------------------------------
//template <class T>
//inline T dR (const T& x1, const T& y1, const T& x2, const T& y2)
//--------------------------------------------------------------
//{
//    return R(x2, y2) - R(x1, y1);
//}

//----------------------------------------------
template <class T>
inline T Eta(const T& x, const T& y, const T& z)
//----------------------------------------------
{
  T r = R(x,y);
//  T r3 = sqrt(pow(r,2) + pow(z,2));
  T r3 = sqrt (r*r + z*z);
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

//---------------------------------------------------------------------
template <class T>
inline T phi_slope (const T& x1, const T& y1, const T& x2, const T& y2)
//---------------------------------------------------------------------
{
  T dphi = Dphi (x1, y1, x2, y2);
  T dr   = R(x2,y2) - R(x1,y1);
  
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

//----------------------------------------------------------------------------------------
template <class T>
inline T Z0 (const T& x1, const T& y1, const T& z1, const T& x2, const T& y2, const T& z2)
//----------------------------------------------------------------------------------------
{
  T dz = z2 - z1;
  T r1 = R(x1,y1);
  T dr = R(x2,y2) - r1;

  T z0 = -999;

  if (abs (dr) > 0 )
    z0 = z1 - r1 * dz / dr;
  else
    { // if dr==0, put float highest value instead of "inf"
      // +max() if z2 >= z1
      // -max() if z1 < z2 (we assume that in principle r2>r1)
      z0 = (dz>=0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
    }

  return z0;
}

//-----------------------------------------------
template <class T>
inline T Z0 (const hit<T>& h1, const hit<T>& h2)
//-----------------------------------------------
{
  T dz = h2.z() - h1.z();
  T r1 = R (h1.x(), h1.y());
  T dr = R (h2.x(), h2.y()) - r1;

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

//-----------------------------------------------------------------------------------------------
template <class T>
inline T Diff_dydx (const T& x1, const T& x2, const T& x3, const T& y1, const T& y2, const T& y3)
//-----------------------------------------------------------------------------------------------
{
  T dy_12 = y2 - y1;
  T dy_23 = y2 - y3;
  T dx_12 = x1 - x2;
  T dx_23 = x2 - x3;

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

//---------------------------------------------------------------------------------
template <class T>
inline T Diff_dzdr (const T& dz_12, const T& dz_23, const T& dr_12, const T& dr_23)
//---------------------------------------------------------------------------------
{
  T diff_dzdr = 999;

  if (dr_12 && dr_23)
    diff_dzdr = (dz_12 / dr_12) - (dz_23 / dr_23);
  else if (dr_12)
    diff_dzdr= ((dz_12 / dr_12) >=0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else if (dr_23)
    diff_dzdr= ((-dz_23 / dr_23) >=0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
  else
    diff_dzdr = 0;

    return diff_dzdr;
}

//--------------------------------------------------------------------------------------------------------------------------------------
template <class T>
inline T Diff_dzdr (const T& x1, const T& x2, const T& x3, const T& y1, const T& y2, const T& y3, const T& z1, const T& z2, const T& z3)
//--------------------------------------------------------------------------------------------------------------------------------------
{
  T dz_12 = z2 - z1;
  T dz_23 = z3 - z2;
  T dr_12 = R (x2, y2) - R (x1, y1);
  T dr_23 = R (x3, y3) - R(x2, y2);
  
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
