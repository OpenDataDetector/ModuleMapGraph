/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 TORRES Heberth
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type strip hits pair
#endif

#include <parameters>
#include <iostream>
#include <functional>
#include <TTree_hits>
#include <tuple>
#include <TVector3.h>
#include <TROOT.h>
#include <strip_module_DB>

#include <iomanip>
#include "colors.hpp"

//==================
template <class T>
class strip_hit_pair
//==================
{
  private:
//    const TTree_hits<T>* hits;
    const TTree_hits<T>* _TThits;
    int _hit_in, _hit_out;
    T _Perp_in, _Perp_out;
    T _eta_in, _eta_out;
    T _theta, _alpha_in, _alpha_out;
    std::vector<T> _new_spoint_in;
    std::vector<T> _new_spoint_out;
    bool _pass_strip_range;

    data_type2 perp (const int&);
    data_type2 perp (const std::vector<T>&);
    data_type2 norm2_cluster1 (const int&);
    data_type2 norm2 (const std::vector<T>&);
    T Eta (const int&);
    data_type2 Phi (const int&);
    data_type2 Phi (const std::vector<T>&);
    T delta_phi (const T&, const T&);
    T delta_phi (const std::vector<T>&, const std::vector<T>&);
    std::vector<T> rotate_z_axis (const std::vector<T>&, const T&);
    std::vector<T> rotate_z_axis (const T&, const T&, const T&, const T&);
    T barrel_strip_module_tilt (const char&);
    T get_edge_theta (const std::vector<T>&, const T&);
    std::tuple<T, T> get_edge_alphas (const T&); //TVector3 hitIn, TVector3 hitOut);
    std::tuple<T, T> get_edge_alphas (const std::vector<T>&, const std::vector<T>&, const T&);
    std::vector<T> hit_local_position (const std::vector<T>&, const std::vector<T>&, const T&, const T&);
    std::vector<T> hit_global_position (const std::vector<T>&, const int&, const T&, const T&, const T&);
//  double StripZRangeCut(char hardware, char barrel_endcap, char layer_disk);
//    bool PassStripZRange(Hit& hitIn, Hit& hitOut, TVector3& newSPIn, TVector3& newSPOut);

  public:
    strip_hit_pair ();
    strip_hit_pair (const TTree_hits<T>&, const int&, const int&, strip_module_DB<T>&);
    void reconstruction ();

    T eta (const std::vector<T>&);
    T eta (const TVector3&);
    T d_eta ();
    data_type2 d_phi ();
    inline T d_r () {return _Perp_out - _Perp_in;}
    inline T sum_Perp () {return _Perp_in + _Perp_out;}
    T theta () {return _theta;}
    T alpha_in () {return _alpha_in;}
    T alpha_out () {return _alpha_out;}
    const std::vector<T>& new_hit_in () {return _new_spoint_in;}
    const std::vector<T>& new_hit_out () {return _new_spoint_out;}
};
