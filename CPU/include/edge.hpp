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
#include <TTree_hits>
#include <hit>
#include <strip_hit_pair>
#include <strip_module_DB>

template <class T> class graph;

//===========================
template <class T> class edge
//===========================
{
  friend void graph<T>::save (const std::string&, const std::string&, const bool&);

  private:
    bool _extra_features;
    T _dEta;
    T _dPhi;
    T _dr;
    T _dz;
    // do not store those data here - access via _strip_hit_pair methods ?
    T _new_hit_in_x, _new_hit_in_y, _new_hit_in_z;
    T _new_hit_out_x, _new_hit_out_y, _new_hit_out_z;
    T _new_dEta, _new_dPhi, _new_dr, _new_dz, _new_PhiSlope, _new_rPhiSlope;
    bool _pass_strip_range;
    strip_hit_pair<data_type2, data_type1> _strip_hit_pair;

  public:
    edge () {_dEta = _dPhi = _dr = _dz = 0;}
    edge (const T&, const T&, const T&, const T&);
    ~edge () {}

    edge<T>& operator = (const edge<T>&);
    void barrel_strip_hit (const TTree_hits<T>&, const int&, const int&, strip_module_DB<data_type2>&);

    T& dEta () {return _dEta;}
    const T dEta () const {return _dEta;}
    T& dPhi () {return _dPhi;}
    const T dPhi () const {return _dPhi;}
    T& dr () {return _dr;}
    const T dr () const {return _dr;}
    T& dz () {return _dz;}
    const T dz () const {return _dz;}

    const T& new_hit_in_x () const {return _new_hit_in_x;}
    const T& new_hit_in_y () const {return _new_hit_in_y;}
    const T& new_hit_in_z () const {return _new_hit_in_z;}
    const T& new_hit_out_x () const {return _new_hit_out_x;}
    const T& new_hit_out_y () const {return _new_hit_out_y;}
    const T& new_hit_out_z () const {return _new_hit_out_z;}
    const bool& pass_strip_range () const {return _pass_strip_range;}
    const T& new_dEta () const {return _new_dEta;}
    const T& new_dPhi () const {return _new_dPhi;}
    const T& new_dr () const {return _new_dr;}
    const T& new_dz () const {return _new_dz;}
    const T& new_phi_slope () const {return _new_PhiSlope;}
    const T& new_r_phi_slope () const {return _new_rPhiSlope;}
};
