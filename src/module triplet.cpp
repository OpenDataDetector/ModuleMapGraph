/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __module_triplet_hpp
#include "module triplet.hpp"
#endif

//------------------------------------
template <class T, class U>
module_triplet<T,U>::module_triplet ()
//------------------------------------
{
  occurence = 0;
  _diff_dzdr_min = 999;
  _diff_dzdr_max = -999;
  _diff_dydx_min = 999;
  _diff_dydx_max = -999;
}


//-----------------------------------------------------------------------------------
template <class Tf, class Uf>
bool operator == (const module_triplet<Tf,Uf>& mt1, const module_triplet<Tf,Uf>& mt2)
//-----------------------------------------------------------------------------------
{
  bool test = (mt1.occurence == mt2.occurence);
  test *= (mt1._MD12 == mt2._MD12);
  test *= (mt1._MD23 == mt2._MD23);
  test *= (mt1._diff_dzdr_max == mt2._diff_dzdr_max)  &&  (mt1._diff_dzdr_min == mt2._diff_dzdr_min)  &&  (mt1._diff_dydx_max == mt2._diff_dydx_max)  &&  (mt1._diff_dydx_min == mt2._diff_dydx_min);

  if (test)
    test *= (mt1.ModuleTriplet_particlesInfo == mt2.ModuleTriplet_particlesInfo);

  return test;
}


//-----------------------------------------------------------------------------------
template <class Tf, class Uf>
bool operator != (const module_triplet<Tf,Uf>& mt1, const module_triplet<Tf,Uf>& mt2)
//-----------------------------------------------------------------------------------
{
  return !(mt1 == mt2);
}


//--------------------------------------------------------------------------
template <class Tf, class Uf>
std::ostream& operator << (std::ostream& s, const module_triplet<Tf,Uf>& mt)
//--------------------------------------------------------------------------
{
  s << "occurence # " << mt.occurence << std::endl;
  s << mt._MD12;
  s << mt._MD23;
  s << "diff dy dx max = " << mt._diff_dydx_min << std::endl;
  s << "diff dy dx max = " << mt._diff_dydx_max << std::endl;
  s << "diff dz dr min = " << mt._diff_dzdr_min << std::endl;
  s << "diff dz dr max = " << mt._diff_dzdr_max << std::endl;

  s << mt.ModuleTriplet_particlesInfo;

  return s;
}


//-----------------------------------------------------------
template <class T, class Uf>
void module_triplet<T,Uf>::branch (TTree* treeModuleTriplets)
//-----------------------------------------------------------
{
  treeModuleTriplets -> Branch ("Occurence", &occurence, "Occurence/i");
  _MD12.branch (treeModuleTriplets, "12");
  _MD23.branch (treeModuleTriplets, "23");
  treeModuleTriplets -> Branch ("diff_dzdr_max", &_diff_dzdr_max, "_diff_dzdr_max/D");
  treeModuleTriplets -> Branch ("diff_dzdr_min", &_diff_dzdr_min, "_diff_dzdr_min/D");
  treeModuleTriplets -> Branch ("diff_dydx_max", &_diff_dydx_max, "_diff_dydx_max/D");
  treeModuleTriplets -> Branch ("diff_dydx_min", &_diff_dydx_min, "_diff_dydx_min/D");

  ModuleTriplet_particlesInfo.branch (treeModuleTriplets);
}


//-----------------------------------------------------------------------
template <class T, class Uf>
void module_triplet<T,Uf>::set_branch_address (TTree* treeModuleTriplets)
//-----------------------------------------------------------------------
{
  treeModuleTriplets -> SetBranchAddress ("Occurence", &occurence);
  _MD12.set_branch_address (treeModuleTriplets, "12");
  _MD23.set_branch_address (treeModuleTriplets, "23");
  treeModuleTriplets -> SetBranchAddress ("diff_dzdr_max", &_diff_dzdr_max);
  treeModuleTriplets -> SetBranchAddress ("diff_dzdr_min", &_diff_dzdr_min);
  treeModuleTriplets -> SetBranchAddress ("diff_dydx_max", &_diff_dydx_max);
  treeModuleTriplets -> SetBranchAddress ("diff_dydx_min", &_diff_dydx_min);

  ModuleTriplet_particlesInfo.set_branch_address (treeModuleTriplets);
}


//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T, class U>
bool add_triplet_occurence (const int mod1, const int mod2, const int mod3, const geometric_cuts<T>& cuts12, const geometric_cuts<T>& cuts23, const particle<T>& p, U diff_dydx, U diff_dzdr)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  if (isnan (cuts12.z0()) || isnan (cuts23.z0())) {
    std::cout << "Error : z0 Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (cuts12.d_phi()) || isnan (cuts23.d_phi())) {
    std::cout << "Error : dphi Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (cuts12.phiSlope()) || isnan (cuts23.phiSlope())) {
    std::cout << "Error : phiSlope Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (cuts12.d_eta()) || isnan (cuts23.d_eta())) {
    std::cout << "Error : deta Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

/*
  if (isnan (diff_dydx)) {
        std::cout<<"Error : diff_dydx Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isnan(diff_dzdr)){
        std::cout<<"Error : diff_dzdr Not A Number , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(z0_12) || isinf(z0_23) ){
        std::cout<<"Error : z0 is infinite , you cannot add the link to the module map. "<<std::endl;
        return false;
    }
    if( isinf(dphi_12) || isinf(dphi_23)){
        std::cout<<"Error : dphi is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(phiSlope_12) || isinf(phiSlope_23)){
        std::cout<<"Error : phiSlope is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
    if( isinf(deta_12) || isinf(deta_23) ){
        std::cout<<"Error : deta is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dzdr) ){
        std::cout<<"Error : diff_dzdr is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }

    if( isinf(diff_dydx)){
        std::cout<<"Error : diff_dydx is infinite , you cannot add the link to the module map."<<std::endl;
        return false;
    }
*/
}