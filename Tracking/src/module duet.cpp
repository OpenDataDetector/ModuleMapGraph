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
  bool test = (mt1._z0_max == mt2._z0_max)  &&  (mt1._z0_min == mt2._z0_min)  &&  (mt1.dphi_max == mt2.dphi_max)  &&  (mt1.dphi_min == mt2.dphi_min)  &&
          (mt1._phi_slope_max == mt2._phi_slope_max)  &&  (mt1._phi_slope_min == mt2._phi_slope_min)  &&  (mt1._deta_max == mt2._deta_max)  &&  (mt1._deta_min == mt2._deta_min);


//  test *= (mt1.diff_dzdr_max == mt2.diff_dzdr_max)  &&  (mt1.diff_dzdr_min == mt2.diff_dzdr_min)  &&  (mt1.diff_dydx_max == mt2.diff_dydx_max)  &&  (mt1.diff_dydx_min == mt2.diff_dydx_min);

  return test;
}


//-----------------------------------------------------------------------
template <class Tf>
bool operator != (const module_duet<Tf>& mt1, const module_duet<Tf>& mt2)
//-----------------------------------------------------------------------
{
  return !(mt1 == mt2);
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


//--------------------------------------------------
template <class T>
void module_duet<T>::branch (TTree* treeModuleDuets)
//--------------------------------------------------
{
//  treeModuleDuets -> Branch ("Occurence", &occurence, "Occurence/i");
  treeModuleDuets -> Branch ("z0max_12", &_z0_max, "z0max_12/D");
  treeModuleDuets -> Branch ("z0min_12", &_z0_min, "z0min_12/D");
  treeModuleDuets -> Branch ("dphimax_12", &dphi_max, "dphimax_12/D");
  treeModuleDuets -> Branch ("dphimin_12", &dphi_min, "dphimin_12/D");
  treeModuleDuets -> Branch ("phiSlopemax_12", &_phi_slope_max, "phiSlopemax_12/D");
  treeModuleDuets -> Branch ("phiSlopemin_12", &_phi_slope_min, "phiSlopemin_12/D");
  treeModuleDuets -> Branch ("detamax_12", &_deta_max, "detamax_12/D");
  treeModuleDuets -> Branch ("detamin_12", &_deta_min, "detamin_12/D");
//  treeModuleDuets -> Branch ("diff_dzdr_max", &diff_dzdr_max, "diff_dzdr_max/D");
//  treeModuleDuets -> Branch ("diff_dzdr_min", &diff_dzdr_min, "diff_dzdr_min/D");
//  treeModuleDuets -> Branch ("diff_dydx_max", &diff_dydx_max, "diff_dydx_max/D");
//  treeModuleDuets -> Branch ("diff_dydx_min", &diff_dydx_min, "diff_dydx_min/D");

//  ModuleDuet_particlesInfo.branch (treeModuleDuets);
}


//--------------------------------------------------------------
template <class T>
void module_duet<T>::set_branch_address (TTree* treeModuleDuets, const std::vector<std::string>& root_names)
//--------------------------------------------------------------
{
//  treeModuleDuets -> SetBranchAddress ("Occurence", &occurence);
  treeModuleDuets -> SetBranchAddress ("z0max", &_z0_max);
  treeModuleDuets -> SetBranchAddress ("z0min", &_z0_min);
  treeModuleDuets -> SetBranchAddress ("dphimax", &_dphi_max);
  treeModuleDuets -> SetBranchAddress ("dphimin", &_dphi_min);
  treeModuleDuets -> SetBranchAddress ("phiSlopemax", &_phi_slope_max);
  treeModuleDuets -> SetBranchAddress ("phiSlopemin", &_phi_slope_min);
  treeModuleDuets -> SetBranchAddress ("detamax", &_deta_max);
  treeModuleDuets -> SetBranchAddress ("detamin_12", &_deta_min);
//  treeModuleDuets -> SetBranchAddress ("diff_dzdr_max", &diff_dzdr_max);
//  treeModuleDuets -> SetBranchAddress ("diff_dzdr_min", &diff_dzdr_min);
//  treeModuleDuets -> SetBranchAddress ("diff_dydx_max", &diff_dydx_max);
//  treeModuleDuets -> SetBranchAddress ("diff_dydx_min", &diff_dydx_min);

//  ModuleDuet_particlesInfo.set_branch_address (treeModuleDuets);
}
