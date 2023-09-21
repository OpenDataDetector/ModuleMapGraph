/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "edge.hpp"

//--------------------------------------------------------------------
template <class T>
edge<T>::edge (const T& deta, const T& dphi, const T& dr, const T& dz)
//--------------------------------------------------------------------
{
  _dEta = deta;
  _dPhi = dphi;
  _dr = dr;
  _dz = dz;
}


//---------------------------------------------
template <class T>
edge<T>& edge<T>::operator = (const edge<T>& e)
//---------------------------------------------
{
  _dEta = e._dEta;
  _dPhi = e._dPhi;
  _dr = e._dr;
  _dz = e._dz;
  _new_hit_in_x = e._new_hit_in_x;
  _new_hit_in_y = e._new_hit_in_y;
  _new_hit_in_z = e._new_hit_in_z;
  _new_hit_out_x = e._new_hit_out_x;
  _new_hit_out_y = e._new_hit_out_y;
  _new_hit_out_z = e._new_hit_out_z;
  _pass_strip_range = e._pass_strip_range;
  _new_dEta = e._new_dEta;
  _new_dPhi = e._new_dPhi;
  _new_dr = e._new_dr;
  _new_dz = e._new_dz;
  _new_PhiSlope = e._new_PhiSlope;
  _new_rPhiSlope = e._new_rPhiSlope;

  return (*this);
}

//-----------------------------------------------------------------------------------------------------------------------------
template <class T>
void edge<T>::barrel_strip_hit (const TTree_hits<T>& TThits, const int& it1, const int& it2, strip_module_DB<T>& StripModuleDB)
//-----------------------------------------------------------------------------------------------------------------------------
{
  int in, out = in = it1;
  if (TThits.R(it1) > TThits.R(it2))
    in = it2;
  else
    out = it2;

  std::vector<T> in_module  = StripModuleDB.get_module_position (in, TThits); //StripModuleDB.get_module_position (in, TThits.hardware(in), TThits.barrel_endcap(in), TThits.layer_disk(in), TThits.eta_module(in), TThits.phi_module(in));
  std::vector<T> out_module = StripModuleDB.get_module_position (out, TThits); //.hardware(out), TThits.barrel_endcap(out), TThits.layer_disk(out), TThits.eta_module(out), TThits.phi_module(out));0
  char hdw_in = (TThits.hardware(in)=="PIXEL") ? 0: 1;
  char hdw_out = (TThits.hardware(out)=="PIXEL") ? 0: 1;

//  strip_hit_pair<T> strip_pair_test (TThits, it1, it2);
//  exit(0);

  StripHitPair strip_pair (hdw_in, TThits.barrel_endcap(in), TThits.layer_disk(in),
         TThits.x(in), TThits.y(in), TThits.z(in),
			   TThits.x_cluster1(in), TThits.y_cluster1(in), TThits.z_cluster1(in),
			   TThits.x_cluster2(in), TThits.y_cluster2(in), TThits.z_cluster2(in),
			   in_module.at(0), in_module.at(1), in_module.at(2),
			   hdw_out, TThits.barrel_endcap(out), TThits.layer_disk(out),
			   TThits.x(out), TThits.y(out), TThits.z(out),
			   TThits.x_cluster1(out), TThits.y_cluster1(out), TThits.z_cluster1(out),
			   TThits.x_cluster2(out), TThits.y_cluster2(out), TThits.z_cluster2(out),
			   out_module.at(0), out_module.at(1), out_module.at(2));

  _new_hit_in_x = strip_pair.NewSpointInX();
  _new_hit_in_y = strip_pair.NewSpointInY();
  _new_hit_in_z = strip_pair.NewSpointInZ();
  _new_hit_out_x = strip_pair.NewSpointOutX();
  _new_hit_out_y = strip_pair.NewSpointOutY();
  _new_hit_out_z = strip_pair.NewSpointOutZ();
  _pass_strip_range = strip_pair.PassStripRange();

  TVector3 new_in (_new_hit_in_x, _new_hit_in_y, _new_hit_in_z);
  TVector3 new_out (_new_hit_out_x, _new_hit_out_y, _new_hit_out_z);
  _new_dEta = new_out.Eta() - new_in.Eta();
  _new_dPhi = new_out.DeltaPhi (new_in) / TMath::Pi();
  _new_dr = (new_out.Perp() - new_in.Perp()) * 0.001;
  _new_dz = (new_out.z() - new_in.z()) * 0.001;
  _new_PhiSlope = (_new_dr != 0.) ? _new_dPhi / _new_dr:0.;
  if (_new_PhiSlope<-1000.) _new_PhiSlope = -1000.;
  else if (_new_PhiSlope>1000.) _new_PhiSlope = 1000.;
  _new_rPhiSlope = _new_PhiSlope*(new_in.Perp()+new_out.Perp())/2.;
  if (_new_rPhiSlope<-1000.) _new_rPhiSlope = -1000.;
  else if (_new_rPhiSlope>1000.) _new_rPhiSlope = 1000.;
}
