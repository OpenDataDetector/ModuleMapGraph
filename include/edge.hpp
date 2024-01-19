/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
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

template <class DT> class graph;

//============================
template <class DT> class edge
//============================
{
  template<class DTf> friend void graph<DTf>::save (const std::string&, const std::string&, const bool&);

  private:
    bool _extra_features;
    DT _dEta;
    DT _dPhi;
    DT _dr;
    DT _dz;
    // do not store those data here - access via _strip_hit_pair methods ?
    DT _new_hit_in_x, _new_hit_in_y, _new_hit_in_z;
    DT _new_hit_out_x, _new_hit_out_y, _new_hit_out_z;
    DT _new_dEta, _new_dPhi, _new_dr, _new_dz, _new_PhiSlope, _new_rPhiSlope;
    bool _pass_strip_range;
    strip_hit_pair<data_type2, data_type1> _strip_hit_pair;

  public:
    edge () {_dEta = _dPhi = _dr = _dz = 0;}
    edge (const DT&, const DT&, const DT&, const DT&);
    ~edge () {}

    edge<DT>& operator = (const edge<DT>&);
    template <class T> void barrel_strip_hit (const TTree_hits<T,DT>&, const int&, const int&, strip_module_DB<DT>&);

    DT& dEta () {return _dEta;}
    DT& dPhi () {return _dPhi;}
    DT& dr () {return _dr;}
    DT& dz () {return _dz;}
    const DT& new_hit_in_x () {return _new_hit_in_x;}
    const DT& new_hit_in_y () {return _new_hit_in_y;}
    const DT& new_hit_in_z () {return _new_hit_in_z;}
    const DT& new_hit_out_x () {return _new_hit_out_x;}
    const DT& new_hit_out_y () {return _new_hit_out_y;}
    const DT& new_hit_out_z () {return _new_hit_out_z;}
    const bool& pass_strip_range () {return _pass_strip_range;}
    const DT& new_dEta () {return _new_dEta;}
    const DT& new_dPhi () {return _new_dPhi;}
    const DT& new_dr () {return _new_dr;}
    const DT& new_dz () {return _new_dz;}
    const DT& new_phi_slope () {return _new_PhiSlope;}
    const DT& new_r_phi_slope () {return _new_rPhiSlope;}
};
