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

#include <iostream>
#include <TTree_hits>
#include <tuple>
#include <TVector3.h>
#include <TROOT.h>

//==================
template <class T>
class strip_hit_pair
//==================
{
  private:
//    const TTree_hits<T>* hits;
    const TTree_hits<T>* _TThits;
    int hit_in;
    int hit_out;
    T _Perp;

    T Phi (const int&);
    T cot (const T&);
    T barrel_strip_module_tilt (const char&);
    T get_edge_theta (const std::vector<T>&);
    std::tuple<T, T> get_edge_alphas (const int&, const int&); //TVector3 hitIn, TVector3 hitOut);
    std::vector<T> hit_local_position (TVector3 cl1, TVector3 cl2, double alpha, double theta);
    std::vector<T> hit_global_positionb (const std::vector<T>&, const int&, const int&, const T&, const T&, const T&);
//  double StripZRangeCut(char hardware, char barrel_endcap, char layer_disk);
//  bool PassStripZRange(Hit& hitIn, Hit& hitOut, TVector3& newSPIn, TVector3& newSPOut);

  public:
    strip_hit_pair (const TTree_hits<T>&, const int&, const int&); // StripHitPair::Hit hitIn, StripHitPair::Hit hitOut);
    void reconstruction ();

//  struct Hit {
//    char hardware, barrel_endcap, layer_disk;
//    TVector3 spoint, cluster1, cluster2, module;

//    Hit(char _hardware, char _barrel_endcap, char _layer_disk,
//	TVector3 _spoint, TVector3 _cluster1, TVector3 _cluster2, TVector3 _module) {
//      hardware = _hardware;
//      barrel_endcap = _barrel_endcap;
//      layer_disk = _layer_disk;
//      spoint = _spoint;
//      cluster1 = _cluster1;
//      cluster2 = _cluster2;
//      module = _module;
//    };
//  };

//  double theta, alphaIn, alphaOut;
//  TVector3 newSpointIn, newSpointOut;
//  bool passStripRange;
};
