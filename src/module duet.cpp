/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_MODULE_DUET_CPP_
#define TRACKING_MODULE_DUET_CPP_

#include "module duet.hpp"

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


//---------------------------------------------------------
template <class T>
module_duet<T>::module_duet (const geometric_cuts<float>& cuts)
//---------------------------------------------------------
{
  _z0_min = _z0_max = cuts.z0();
  _dphi_min = _dphi_max = cuts.d_phi();
  _phi_slope_min = _phi_slope_max = cuts.phi_slope();
  _deta_min = _deta_max = cuts.d_eta();
}


//-----------------------------------------------------------------------
template <class Tf>
bool operator == (const module_duet<Tf>& mt1, const module_duet<Tf>& mt2)
//-----------------------------------------------------------------------
{
  bool test = (mt1._z0_max == mt2._z0_max)  && (mt1._z0_min == mt2._z0_min)  &&  (mt1._dphi_max == mt2._dphi_max)  &&  (mt1._dphi_min == mt2._dphi_min)  &&
              (mt1._phi_slope_max == mt2._phi_slope_max)  &&  (mt1._phi_slope_min == mt2._phi_slope_min)  &&  (mt1._deta_max == mt2._deta_max)  &&  (mt1._deta_min == mt2._deta_min);

//bool test = (mt1._z0_max == mt2._z0_max)  && (mt1._z0_min == mt2._z0_min)  &&  (mt1._dphi_max == mt2._dphi_max)  &&  (mt1._dphi_min == mt2._dphi_min);
//if (!test){
// std::cout << mt1._dphi_max << " / " << mt2._dphi_max << " | " << mt1._dphi_min << " / " << mt2._dphi_min << std::endl;
// exit(0);
//}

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

  return s;
}


//------------------------------------------------------------------------------
template <class T>
void module_duet<T>::branch (TTree* treeModuleDuets, const std::string& modules)
//------------------------------------------------------------------------------
{
//  treeModuleDuets -> Branch ("Occurence", &occurence, "Occurence/i");
  treeModuleDuets -> Branch ((std::string("z0max_")+modules).c_str(), &_z0_max);
  treeModuleDuets -> Branch ((std::string("z0min_")+modules).c_str(), &_z0_min);
  treeModuleDuets -> Branch ((std::string("dphimax_")+modules).c_str(), &_dphi_max);
  treeModuleDuets -> Branch ((std::string("dphimin_")+modules).c_str(), &_dphi_min);
  treeModuleDuets -> Branch ((std::string("phiSlopemax_")+modules).c_str(), &_phi_slope_max);
  treeModuleDuets -> Branch ((std::string("phiSlopemin_")+modules).c_str(), &_phi_slope_min);
  treeModuleDuets -> Branch ((std::string("detamax_")+modules).c_str(), &_deta_max);
  treeModuleDuets -> Branch ((std::string("detamin_")+modules).c_str(), &_deta_min);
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
}


//----------------------------------------------------------------
template <class T>
bool module_duet<T>::add_occurence (const geometric_cuts<T>& cuts)
//----------------------------------------------------------------
{
  if (isnan (cuts.z0())) {
    std::cout << "Error : z0 Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (cuts.d_phi())) {
    std::cout << "Error : dphi Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (cuts.phi_slope())) {
    std::cout << "Error : phiSlope Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isnan (cuts.d_eta())) {
    std::cout << "Error : deta Not A Number , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isinf (cuts.z0())) {
    std::cout << "Error : z0 is infinite , you cannot add the link to the module map. " << std::endl;
    return false;
  }

  if (isinf (cuts.d_phi())) {
    std::cout << "Error : dphi is infinite , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isinf (cuts.phi_slope())) {
    std::cout << "Error : phiSlope is infinite , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (isinf (cuts.d_eta())) {
    std::cout << "Error : deta is infinite , you cannot add the link to the module map." << std::endl;
    return false;
  }

  if (_z0_max < cuts.z0()) _z0_max = cuts.z0();
  if (_z0_min > cuts.z0()) _z0_min = cuts.z0();

  if (_dphi_max < cuts.d_phi()) _dphi_max = cuts.d_phi();
  if (_dphi_min > cuts.d_phi()) _dphi_min = cuts.d_phi();

  if (_phi_slope_max < cuts.phi_slope()) _phi_slope_max = cuts.phi_slope();
  if (_phi_slope_min > cuts.phi_slope()) _phi_slope_min = cuts.phi_slope();

  if (_deta_max < cuts.d_eta()) _deta_max = cuts.d_eta();
  if (_deta_min > cuts.d_eta()) _deta_min = cuts.d_eta();

  return true;
}


#endif
