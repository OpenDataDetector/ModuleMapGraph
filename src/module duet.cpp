/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __module_duet_hpp
#include "module duet.hpp"
#endif

//----------------------------
template <class T>
module_duet<T>::module_duet ()
//----------------------------
{
  _z0_max = -999;
  _z0_min = 999;
  _dphi_max = -999;
  _dphi_min = 999;
  _phi_slope_max = -999;
  _phi_slope_min = 999;
  _deta_max = -999;
  _deta_min = 999;
}


//-----------------------------------------------------------------------
template <class Tf>
bool operator == (const module_duet<Tf>& mt1, const module_duet<Tf>& mt2)
//-----------------------------------------------------------------------
{
  bool test = (mt1._z0_max == mt2._z0_max)  &&  (mt1._z0_min == mt2._z0_min)  &&  (mt1._dphi_max == mt2._dphi_max)  &&  (mt1._dphi_min == mt2._dphi_min)  &&
          (mt1._phi_slope_max == mt2._phi_slope_max)  &&  (mt1._phi_slope_min == mt2._phi_slope_min)  &&  (mt1._deta_max == mt2._deta_max)  &&  (mt1._deta_min == mt2._deta_min);


//  test *= (mt1.diff_dzdr_max == mt2.diff_dzdr_max)  &&  (mt1.diff_dzdr_min == mt2.diff_dzdr_min)  &&  (mt1.diff_dydx_max == mt2.diff_dydx_max)  &&  (mt1.diff_dydx_min == mt2.diff_dydx_min);

  return test;
}


//-----------------------------------------------------------------------
template <class Tf>
bool operator != (const module_duet<Tf>& md1, const module_duet<Tf>& md2)
//-----------------------------------------------------------------------
{
  return !(md1 == md2);
}


//--------------------------------------------------------------------
template <class Tf>
std::ostream& operator << (std::ostream& s, const module_duet<Tf>& md)
//--------------------------------------------------------------------
{
//  s << "occurence # " << mt.occurence << std::endl;
  s << "z0 max 12 = " << md._z0_max << std::endl;
  s << "z0 min 12 = " << md._z0_min << std::endl;
  s << "d_phi max 12 = " << md._dphi_max << std::endl;
  s << "d_phi min 12 = " << md._dphi_min << std::endl;
  s << "phi slope max 12 = " << md._phi_slope_max << std::endl;
  s << "phi slope min 12 = " << md._phi_slope_min << std::endl;
  s << "delta max 12 = " << md._deta_max << std::endl;
  s << "delta min 12 = " << md._deta_min << std::endl;
//  s << "diff dz dr max = " << mt.diff_dzdr_max << std::endl;
//  s << "diff dz dr min = " << mt.diff_dzdr_min << std::endl;
//  s << "diff dy dx max = " << mt.diff_dydx_max << std::endl;
//  s << "diff dy dx max = " << mt.diff_dydx_min << std::endl;

//  s << mt.ModuleDuet_particlesInfo;

  return s;
}


//------------------------------------------------------------------------------
template <class T>
void module_duet<T>::branch (TTree* treeModuleDuets, const std::string& modules)
//------------------------------------------------------------------------------
{
//  treeModuleDuets -> Branch ("Occurence", &occurence, "Occurence/i");
  treeModuleDuets -> Branch ((std::string("z0max_")+modules).c_str(), &_z0_max, "_z0max/D");
  treeModuleDuets -> Branch ((std::string("z0min_")+modules).c_str(), &_z0_min, "_z0min/D");
  treeModuleDuets -> Branch ((std::string("dphimax_")+modules).c_str(), &_dphi_max, "_dphimax/D");
  treeModuleDuets -> Branch ((std::string("dphimin_")+modules).c_str(), &_dphi_min, "_dphimin/D");
  treeModuleDuets -> Branch ((std::string("phiSlopemax_")+modules).c_str(), &_phi_slope_max, "_phi_slope_max/D");
  treeModuleDuets -> Branch ((std::string("phiSlopemin_")+modules).c_str(), &_phi_slope_min, "_phi_slope_min/D");
  treeModuleDuets -> Branch ((std::string("detamax_")+modules).c_str(), &_deta_max, "_detamax/D");
  treeModuleDuets -> Branch ((std::string("detamin_")+modules).c_str(), &_deta_min, "_detamin/D");
//  treeModuleDuets -> Branch ("diff_dzdr_max", &diff_dzdr_max, "diff_dzdr_max/D");
//  treeModuleDuets -> Branch ("diff_dzdr_min", &diff_dzdr_min, "diff_dzdr_min/D");
//  treeModuleDuets -> Branch ("diff_dydx_max", &diff_dydx_max, "diff_dydx_max/D");
//  treeModuleDuets -> Branch ("diff_dydx_min", &diff_dydx_min, "diff_dydx_min/D");

//  ModuleDuet_particlesInfo.branch (treeModuleDuets);
}


//------------------------------------------------------------------------------------------
template <class T>
void module_duet<T>::set_branch_address (TTree* treeModuleDuets, const std::string& modules)
//------------------------------------------------------------------------------------------
{
//  treeModuleDuets -> SetBranchAddress ("Occurence", &occurence);
  treeModuleDuets -> SetBranchAddress ((std::string("z0max_")+modules).c_str(), &_z0_max);
  treeModuleDuets -> SetBranchAddress ((std::string("z0min_")+modules).c_str(), &_z0_min);
  treeModuleDuets -> SetBranchAddress ((std::string("dphimax_")+modules).c_str(), &_dphi_max);
  treeModuleDuets -> SetBranchAddress ((std::string("dphimin_")+modules).c_str(), &_dphi_min);
  treeModuleDuets -> SetBranchAddress ((std::string("phiSlopemax_")+modules).c_str(), &_phi_slope_max);
  treeModuleDuets -> SetBranchAddress ((std::string("phiSlopemin_")+modules).c_str(), &_phi_slope_min);
  treeModuleDuets -> SetBranchAddress ((std::string("detamax_")+modules).c_str(), &_deta_max);
  treeModuleDuets -> SetBranchAddress ((std::string("detamin_")+modules).c_str(), &_deta_min);
//  treeModuleDuets -> SetBranchAddress ("diff_dzdr_max", &diff_dzdr_max);
//  treeModuleDuets -> SetBranchAddress ("diff_dzdr_min", &diff_dzdr_min);
//  treeModuleDuets -> SetBranchAddress ("diff_dydx_max", &diff_dydx_max);
//  treeModuleDuets -> SetBranchAddress ("diff_dydx_min", &diff_dydx_min);

//  ModuleDuet_particlesInfo.set_branch_address (treeModuleDuets);
}
