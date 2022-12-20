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
  test *= (mt1._MD12 == mt2._MD12);
  test *= (mt1._MD23 == mt2._MD23);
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
  s << mt._MD1;
  s << mt._MD2;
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
  _MD12.branch (treeModuleTriplets, "12");
  _MD23.branch (treeModuleTriplets, "23");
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
  _MD12.set_branch_address (treeModuleTriplets, "12");
  _MD23.set_branch_address (treeModuleTriplets, "23");
  treeModuleTriplets -> SetBranchAddress ("diff_dzdr_max", &diff_dzdr_max);
  treeModuleTriplets -> SetBranchAddress ("diff_dzdr_min", &diff_dzdr_min);
  treeModuleTriplets -> SetBranchAddress ("diff_dydx_max", &diff_dydx_max);
  treeModuleTriplets -> SetBranchAddress ("diff_dydx_min", &diff_dydx_min);

  ModuleTriplet_particlesInfo.set_branch_address (treeModuleTriplets);
}
