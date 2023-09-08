/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 ROUGIER Charline
 * copyright © 2023 COLLARD Christophe
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "geometric_cuts.hpp"


//---------------------------------------------------------------------
template<class T>
geometric_cuts<T>::geometric_cuts (T z0_, T dphi, T phi_slope_, T deta)
//---------------------------------------------------------------------
{
  _z0 = z0_;
  _dphi = dphi;
  _phi_slope = phi_slope_;
  _deta = deta;
}

//---------------------------------------------------------------------------------------------
template<class T>
geometric_cuts<T>::geometric_cuts (const TTree_hits<T>& TThits, const int& it1, const int& it2)
//---------------------------------------------------------------------------------------------
{
  int pos = TThits.location();

  TThits.get(it1);
  T R1 = TThits.R();
  T x1 = TThits.x();
  T y1 = TThits.y();
  T z1 = TThits.z();
  T eta1 = TThits.Eta();
  T phi1 = TThits.Phi();
//  char hardware1 = (TThits.hardware() == "PIXEL") ? 1 : 2;

  TThits.get(it2);
  T R2 = TThits.R();
  T x2 = TThits.x();
  T y2 = TThits.y();
  T z2 = TThits.z();
  T eta2 = TThits.Eta();
  T phi2 = TThits.Phi();
//  char hardware2 = (TThits.hardware() == "PIXEL") ? 1 : 2;

  T dr   = R2 - R1;
  int in, out = in = it1;
  if (dr > 0) out = it2;
  else in = it2;

  strip_hit_pair<T> pair (TThits, it1, it2);
  strip_module_DB<T> StripModuleDB ("stripModules_v00_2023-06-07.root");
  std::vector<T> in_module  = StripModuleDB.get_module_position (in, TThits.hardware(in), TThits.barrel_endcap(in), TThits.layer_disk(in), TThits.eta_module(in), TThits.phi_module(in));
  std::vector<T> out_module = StripModuleDB.get_module_position (out, TThits.hardware(out), TThits.barrel_endcap(out), TThits.layer_disk(out), TThits.eta_module(out), TThits.phi_module(out));

//  strip_hit_pair (in_hardware, const char& in_barrel_endcap, const char& in_layer_disk,
//			   const double& in_spoint_x, const double& in_spoint_y, const double& in_spoint_z,
//			   const double& in_cluster1_x, const double& in_cluster1_y, const double& in_cluster1_z,
//			   const double& in_cluster2_x, const double& in_cluster2_y, const double& in_cluster2_z,
//			   const double& in_module_x, const double& in_module_y, const double& in_module_z,
//			   const char& out_hardware, const char& out_barrel_endcap, const char& out_layer_disk,
//			   const double& out_spoint_x, const double& out_spoint_y, const double& out_spoint_z,
//			   const double& out_cluster1_x, const double& out_cluster1_y, const double& out_cluster1_z,
//			   const double& out_cluster2_x, const double& out_cluster2_y, const double& out_cluster2_z,
//			   const double& out_module_x, const double& out_module_y, const double& out_module_z)

//  strip_hit_pair pair ();
//  pair.reconstruction();

//  if (R1 > R2) -> R2 = in
//    pair = new StripHitPair (StripHitPair::Hit (in_hardware, in_barrel_endcap, in_layer_disk,
//				      in_spoint, in_cluster1, in_cluster2, in_module),
//		    StripHitPair::Hit(out_hardware, out_barrel_endcap, out_layer_disk,
//				      out_spoint, out_cluster1, out_cluster2, out_module));

  T dz = z2 - z1;
  _deta = eta1 - eta2;
  _dphi = phi2 - phi1;
  if (_dphi > TMath::Pi()) _dphi -= 2 * TMath::Pi();
  else if (_dphi < -TMath::Pi()) _dphi += 2 * TMath::Pi();

  if (std::abs (dr) > 0) {
    _phi_slope = _dphi / dr;
    _z0 = z1 - R1 * dz / dr;
  }
  else
    { _z0 = (dz>=0) ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::max();
      // if dr==0 but dphi non null : put float highest value 
      // if dr==0 && dphi == 0 : put 0 (phi do not change) 
      if (_dphi > 0)
        _phi_slope = std::numeric_limits<T>::max();
      else if (_dphi < 0)
        _phi_slope = -std::numeric_limits<T>::max();
      else
        _phi_slope = 0;
    }

  TThits.get (pos);
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator == (const geometric_cuts<Tf>& ct1, const geometric_cuts<Tf>& ct2)
//-----------------------------------------------------------------------------
{
  return (ct1._z0 == ct2._z0) && (ct1._dphi == ct2._dphi) && (ct1._phi_slope == ct2._phi_slope) && (ct1._deta == ct2._deta);
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator != (const geometric_cuts<Tf>& ct1, const geometric_cuts<Tf>& ct2)
//-----------------------------------------------------------------------------
{
  return !(ct1==ct2);
}


//-----------------------------------------------------------------------
template <class Tf>
std::ostream& operator << (std::ostream& s, const geometric_cuts<Tf>& ct)
//-----------------------------------------------------------------------
{
  s << "z0 = " << ct._z0 << std::endl;
  s << "Dphi = " << ct._dphi << std::endl;
  s << "Phi Slope = " << ct._phi_slope << std::endl;
  s << "Deta = " << ct._deta << std::endl;

  return s;
}


//-----------------------------------------
template<class T>
bool geometric_cuts<T>::check_cut_values ()
//-----------------------------------------
{
  if (isnan (_z0)) {
    std::cout << "Error: z0 Not A Number, you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (_dphi)) {
    std::cout << "Error: dphi Not A Number, you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (_phi_slope)) {
    std::cout << "Error: phi_slope Not A Number, you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan(_deta)) {
    std::cout << "Error: deta Not A Number, you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isinf (_z0)) {
    std::cout << "Error: z0 is infinite, you cannot add the link to the module map. " << std::endl;
    return false;
  }

  if (isinf (_dphi)) {
    std::cout << "Error: dphi is infinite, you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isinf (_phi_slope)) {
    std::cout << "Error: phi_slope is infinite, you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isinf(_deta)) {
    std::cout << "Error: deta is infinite, you cannot add the link to the module map." << std::endl;
    return false;
  }

  return true;
}
