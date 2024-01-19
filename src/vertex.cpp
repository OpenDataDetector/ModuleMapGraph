/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023,2024 COLLARD Christophe
 * copyright © 2022,2023,2024 Centre National de la Recherche Scientifique
 * copyright © 2022,2023,2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#include "vertex.hpp"

//------------------------------------------------------------------------
template <class DT>
vertex<DT>::vertex (const DT& r, const DT& phi, const DT& z, const DT& id)
//------------------------------------------------------------------------
{
  _r = r;
  _phi = phi;
  _z = z;
  _hit_id = id;
}

//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class DT>
vertex<DT>::vertex (const DT& r, const DT& phi, const DT& z, const DT& eta, const DT& r_cluster1, const DT& phi_cluster1, const DT& z_cluster1, const DT& eta_cluster1, const DT& r_cluster2, const DT& phi_cluster2, const DT& z_cluster2, const DT& eta_cluster2, const DT& id)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  _r = r;
  _phi = phi;
  _z = z;
  _eta = eta;
  _r_cluster1 = r_cluster1;
  _phi_cluster1 = phi_cluster1;
  _z_cluster1 = z_cluster1;
  _eta_cluster1 = eta_cluster1;
  _r_cluster2 = r_cluster2;
  _phi_cluster2 = phi_cluster2;
  _z_cluster2 = z_cluster2;
  _eta_cluster2 = eta_cluster2;
  _hit_id = id;
}
