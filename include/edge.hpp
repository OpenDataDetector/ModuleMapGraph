/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type edge
#endif

#include <assert.h>
#include <iostream>
#include <iomanip>
#include <TMath.h>
#include <TTree hits>
#include <hit>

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
