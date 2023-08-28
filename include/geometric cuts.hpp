/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 ROUGIER Charline
 * copyright © 2023 COLLARD Christophe
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type geometric cuts
#endif

#ifndef __geometric_cuts_hpp
#define __geometric_cuts_hpp


#ifndef __iostream
#include <iostream>
#endif

#ifndef __TTree_hits
#include <TTree hits>
#endif

#ifndef __edge
#include <edge>
#endif


//=====================================
template <class T> class geometric_cuts
//=====================================
{
  private:
    T _z0;
    T _dphi;
    T _phi_slope;
    T _deta;

  public:
    geometric_cuts () {}
    geometric_cuts (T, T, T, T);
    geometric_cuts (const TTree_hits<T>&, const int&, const int&);
    ~geometric_cuts () {}

  inline const T& z0 () const {return _z0;}
  inline const T& d_phi () const {return _dphi;}
  inline const T& phi_slope () const {return _phi_slope;}
  inline const T& d_eta () const {return _deta;}

  bool check_cut_values ();
};

#endif
