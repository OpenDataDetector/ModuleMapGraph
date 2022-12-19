#ifndef __module_triplet_hpp
#include "module triplet.hpp"
#endif

//----------------------------------
template <class T>
module_triplet<T>::module_triplet ()
//----------------------------------
{
  occurence = 0;
  _z0_max_12 = -999;
  _z0_min_12 = 999;
  _dphi_max_12 = -999;
  _dphi_min_12 = 999;
  _phi_slope_max_12 = -999;
  _phi_slope_min_12 = 999;
  _deta_max_12 = -999;
  _deta_min_12 = 999;
  z0_max_23 = -999;
  z0_min_23 = 999;
  dphi_max_23 = -999;
  dphi_min_23 = 999;
  phi_Slope_max_23 = -999;
  phi_Slope_min_23 = 999;
  deta_max_23 = -999;
  deta_min_23 = 999;
  diff_dzdr_max = -999;
  diff_dzdr_min = 999;
  diff_dydx_max = -999;
  diff_dydx_min = 999;
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator == (const module_triplet<Tf>& mt1, const module_triplet<Tf>& mt2)
//-----------------------------------------------------------------------------
{
  bool test = (mt1.occurence == mt2.occurence);

  test *= (mt1._z0_max_12 == mt2._z0_max_12)  &&  (mt1._z0_min_12 == mt2._z0_min_12)  &&  (mt1.dphi_max_12 == mt2.dphi_max_12)  &&  (mt1.dphi_min_12 == mt2.dphi_min_12)  &&
          (mt1._phi_slope_max_12 == mt2._phi_slope_max_12)  &&  (mt1._phi_slope_min_12 == mt2._phi_slope_min_12)  &&  (mt1._deta_max_12 == mt2._deta_max_12)  &&  (mt1._deta_min_12 == mt2._deta_min_12);

  test *= (mt1.z0_max_23 == mt2.z0_max_23)  &&  (mt1.z0_min_23 == mt2.z0_min_23)  &&  (mt1.dphi_max_23 == mt2.dphi_max_23)  &&  (mt1.dphi_min_23 == mt2.dphi_min_23)  &&
          (mt1.phi_Slope_max_23 == mt2.phi_Slope_max_23)  &&  (mt1.phi_Slope_min_23 == mt2.phi_Slope_min_23)  &&  (mt1.deta_max_23 == mt2.deta_max_23)  &&  (mt1.deta_min_23 == mt2.deta_min_23);

  test *= (mt1.diff_dzdr_max == mt2.diff_dzdr_max)  &&  (mt1.diff_dzdr_min == mt2.diff_dzdr_min)  &&  (mt1.diff_dydx_max == mt2.diff_dydx_max)  &&  (mt1.diff_dydx_min == mt2.diff_dydx_min);

  if (test)
    test *= (mt1.ModuleTriplet_particlesInfo == mt2.ModuleTriplet_particlesInfo);

  return test;
}


//-----------------------------------------------------------------------------
template <class Tf>
bool operator != (const module_triplet<Tf>& mt1, const module_triplet<Tf>& mt2)
//-----------------------------------------------------------------------------
{
  return !(mt1 == mt2);
}


//-----------------------------------------------------------------------
template <class Tf>
std::ostream& operator << (std::ostream& s, const module_triplet<Tf>& mt)
//-----------------------------------------------------------------------
{
  s << "occurence # " << mt.occurence << std::endl;
  s << "z0 max 12 = " << mt._z0_max_12 << std::endl;
  s << "z0 min 12 = " << mt._z0_min_12 << std::endl;
  s << "d_phi max 12 = " << mt._dphi_max_12 << std::endl;
  s << "d_phi min 12 = " << mt._dphi_min_12 << std::endl;
  s << "phi slope max 12 = " << mt._phi_slope_max_12 << std::endl;
  s << "phi slope min 12 = " << mt._phi_slope_min_12 << std::endl;
  s << "delta max 12 = " << mt._deta_max_12 << std::endl;
  s << "delta min 12 = " << mt._deta_min_12 << std::endl;
  s << "z0 max 23 = " << mt.z0_max_23 << std::endl;
  s << "z0 min 23 = " << mt.z0_min_23 << std::endl;
  s << "d_phi max 23 = " << mt.dphi_max_23 << std::endl;
  s << "d_phi min 23 = " << mt.dphi_min_23 << std::endl;
  s << "phi slope max 23 = " << mt.phi_Slope_max_23 << std::endl;
  s << "phi slope min 23 = " << mt.phi_Slope_min_23 << std::endl;
  s << "delta max 23 = " << mt.deta_max_23 << std::endl;
  s << "delta min 23 = " << mt.deta_min_23 << std::endl;
  s << "diff dz dr max = " << mt.diff_dzdr_max << std::endl;
  s << "diff dz dr min = " << mt.diff_dzdr_min << std::endl;
  s << "diff dy dx max = " << mt.diff_dydx_max << std::endl;
  s << "diff dy dx max = " << mt.diff_dydx_min << std::endl;

  s << mt.ModuleTriplet_particlesInfo;

  return s;
}


//--------------------------------------------------------
template <class T>
void module_triplet<T>::branch (TTree* treeModuleTriplets)
//--------------------------------------------------------
{
  treeModuleTriplets -> Branch ("Occurence", &occurence, "Occurence/i");
  treeModuleTriplets -> Branch ("z0max_12", &_z0_max_12, "z0max_12/D");
  treeModuleTriplets -> Branch ("z0min_12", &_z0_min_12, "z0min_12/D");
  treeModuleTriplets -> Branch ("dphimax_12", &dphi_max_12, "dphimax_12/D");
  treeModuleTriplets -> Branch ("dphimin_12", &dphi_min_12, "dphimin_12/D");
  treeModuleTriplets -> Branch ("phiSlopemax_12", &_phi_slope_max_12, "phiSlopemax_12/D");
  treeModuleTriplets -> Branch ("phiSlopemin_12", &_phi_slope_min_12, "phiSlopemin_12/D");
  treeModuleTriplets -> Branch ("detamax_12", &_deta_max_12, "detamax_12/D");
  treeModuleTriplets -> Branch ("detamin_12", &_deta_min_12, "detamin_12/D");
  treeModuleTriplets -> Branch ("z0max_23", &z0_max_23, "z0max_23/D");
  treeModuleTriplets -> Branch ("z0min_23", &z0_min_23, "z0min_23/D");
  treeModuleTriplets -> Branch ("dphimax_23", &dphi_max_23, "dphimax_23/D");
  treeModuleTriplets -> Branch ("dphimin_23", &dphi_min_23, "dphimin_23/D");
  treeModuleTriplets -> Branch ("phiSlopemax_23", &phi_Slope_max_23, "phiSlopemax_23/D");
  treeModuleTriplets -> Branch ("phiSlopemin_23", &phi_Slope_min_23, "phiSlopemin_23/D");
  treeModuleTriplets -> Branch ("detamax_23", &deta_max_23, "detamax_23/D");
  treeModuleTriplets -> Branch ("detamin_23", &deta_min_23, "detamin_23/D");
  treeModuleTriplets -> Branch ("diff_dzdr_max", &diff_dzdr_max, "diff_dzdr_max/D");
  treeModuleTriplets -> Branch ("diff_dzdr_min", &diff_dzdr_min, "diff_dzdr_min/D");
  treeModuleTriplets -> Branch ("diff_dydx_max", &diff_dydx_max, "diff_dydx_max/D");
  treeModuleTriplets -> Branch ("diff_dydx_min", &diff_dydx_min, "diff_dydx_min/D");

  ModuleTriplet_particlesInfo.branch (treeModuleTriplets);
}


//--------------------------------------------------------------------
template <class T>
void module_triplet<T>::set_branch_address (TTree* treeModuleTriplets)
//--------------------------------------------------------------------
{
  treeModuleTriplets -> SetBranchAddress ("Occurence", &occurence);
//  MD12.set_branch_address (treeModuleTriplets, "12");
  treeModuleTriplets -> SetBranchAddress ("z0max_12", &_z0_max_12);
  treeModuleTriplets -> SetBranchAddress ("z0min_12", &_z0_min_12);
  treeModuleTriplets -> SetBranchAddress ("dphimax_12", &_dphi_max_12);
  treeModuleTriplets -> SetBranchAddress ("dphimin_12", &_dphi_min_12);
  treeModuleTriplets -> SetBranchAddress ("phiSlopemax_12", &_phi_slope_max_12);
  treeModuleTriplets -> SetBranchAddress ("phiSlopemin_12", &_phi_slope_min_12);
  treeModuleTriplets -> SetBranchAddress ("detamax_12", &_deta_max_12);
  treeModuleTriplets -> SetBranchAddress ("detamin_12", &_deta_min_12);
  treeModuleTriplets -> SetBranchAddress ("z0max_23", &z0_max_23);
  treeModuleTriplets -> SetBranchAddress ("z0min_23", &z0_min_23);
  treeModuleTriplets -> SetBranchAddress ("dphimax_23", &dphi_max_23);
  treeModuleTriplets -> SetBranchAddress ("dphimin_23", &dphi_min_23);
  treeModuleTriplets -> SetBranchAddress ("phiSlopemax_23", &phi_Slope_max_23);
  treeModuleTriplets -> SetBranchAddress ("phiSlopemin_23", &phi_Slope_min_23);
  treeModuleTriplets -> SetBranchAddress ("detamax_23", &deta_max_23);
  treeModuleTriplets -> SetBranchAddress ("detamin_23", &deta_min_23);
  treeModuleTriplets -> SetBranchAddress ("diff_dzdr_max", &diff_dzdr_max);
  treeModuleTriplets -> SetBranchAddress ("diff_dzdr_min", &diff_dzdr_min);
  treeModuleTriplets -> SetBranchAddress ("diff_dydx_max", &diff_dydx_max);
  treeModuleTriplets -> SetBranchAddress ("diff_dydx_min", &diff_dydx_min);

  ModuleTriplet_particlesInfo.set_branch_address (treeModuleTriplets);
}
