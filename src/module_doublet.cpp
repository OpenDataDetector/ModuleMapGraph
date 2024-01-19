/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "module_doublet.hpp"

//-----------------------------------
template <class DT>
module_doublet<DT>::module_doublet ()
//-----------------------------------
{
  _cuts_min = geometric_cuts<DT> (-999, -999, -999, -999);
  _cuts_max = geometric_cuts<DT> (999, 999, 999, 999);
}


//-----------------------------------------------------------------
template <class DT>
module_doublet<DT>::module_doublet (const geometric_cuts<DT>& cuts)
//-----------------------------------------------------------------
{
  _cuts_min = _cuts_max = cuts;
}


//-------------------------------------------------------------------------------
template <class DTf>
bool operator == (const module_doublet<DTf>& mt1, const module_doublet<DTf>& mt2)
//-------------------------------------------------------------------------------
{
  return (mt1._cuts_min == mt2._cuts_min) && (mt1._cuts_max == mt2._cuts_max);
}


//-------------------------------------------------------------------------------
template <class DTf>
bool operator != (const module_doublet<DTf>& md1, const module_doublet<DTf>& md2)
//-------------------------------------------------------------------------------
{
  return !(md1 == md2);
}


//------------------------------------------------------------------------
template <class DTf>
std::ostream& operator << (std::ostream& s, const module_doublet<DTf>& md)
//------------------------------------------------------------------------
{
//  s << "occurence # " << mt.occurence << std::endl;
  s << "z0 max 12 = " << md._cuts_max.z0() << std::endl;
  s << "z0 min 12 = " << md._cuts_min.z0() << std::endl;
  s << "d_phi max 12 = " << md._cuts_max.d_phi() << std::endl;
  s << "d_phi min 12 = " << md._cuts_min.d_phi() << std::endl;
  s << "phi slope max 12 = " << md._cuts_max.phi_slope() << std::endl;
  s << "phi slope min 12 = " << md._cuts_min.phi_slope() << std::endl;
  s << "delta max 12 = " << md._cuts_max.d_eta() << std::endl;
  s << "delta min 12 = " << md._cuts_min.d_eta() << std::endl;

  return s;
}


//-------------------------------------------------------------------------------------
template <class DT>
void module_doublet<DT>::branch (TTree* treeModuleDoublets, const std::string& modules)
//-------------------------------------------------------------------------------------
{
  _cuts_min.branch (treeModuleDoublets, modules, "min");
  _cuts_max.branch (treeModuleDoublets, modules, "max");
}


//-------------------------------------------------------------------------------------------------
template <class DT>
void module_doublet<DT>::set_branch_address (TTree* treeModuleDoublets, const std::string& modules)
//-------------------------------------------------------------------------------------------------
{
  _cuts_min.set_branch_address (treeModuleDoublets, modules, "min");
  _cuts_max.set_branch_address (treeModuleDoublets, modules, "max");
}


//---------------------------------------------------------------------
template <class DT>
bool module_doublet<DT>::add_occurence (const geometric_cuts<DT>& cuts)
//---------------------------------------------------------------------
{
  if (!cuts.check_cut_values()) return false;
  _cuts_min.min (cuts);
  _cuts_max.max (cuts);

  return true;
}


//------------------------------------------------------------------------------
template <class DT>
void module_doublet<DT>::add_occurence (const module_doublet<DT>& ModuleDoublet)
//------------------------------------------------------------------------------
{
  _cuts_min.min (ModuleDoublet._cuts_min);
  _cuts_max.max (ModuleDoublet._cuts_max);
}
