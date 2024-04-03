/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024 COLLARD Christophe
 * copyright © 2024 Centre National de la Recherche Scientifique
 * copyright © 2024 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
__device__ void hits_geometric_cuts (const data_type1& R1, const data_type1& R2, const data_type1& z1, const data_type1 z2, const data_type1& eta1, const data_type1& eta2, const data_type1& phi1, const data_type1& phi2,
                                     const data_type2& pi, const data_type1& max, data_type1& z0, data_type1& phi_slope, data_type1& deta, data_type1& dphi)
//-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  data_type1 dr = R2 - R1;
  data_type1 dz = z2 - z1;
  deta = eta1 - eta2;
  dphi = phi2 - phi1;

  if (dphi > pi) dphi -= (data_type2) 2 * pi;
  else if (dphi < -pi) dphi += (data_type2) 2 * pi;

  if (dr) {
    phi_slope = dphi / dr;
    z0 = z1 - R1 * dz / dr;
  }
  else {
    z0 = (dz < 0) ? -max : max;
    phi_slope = (dphi < 0) ? -max : max;
  }
}

//---------------------------------------------------------------------------------------------------------------------------------------------
__device__ bool apply_geometric_cuts (int i, const data_type1& z0, const data_type1& phi_slope, const data_type1& deta, const data_type1& dphi,
                                      data_type1 *z0_min, data_type1 *z0_max, data_type1 *deta_min, data_type1 *deta_max,
                                      data_type1 *phi_slope_min, data_type1 *phi_slope_max, data_type1 *dphi_min, data_type1 *dphi_max)
//---------------------------------------------------------------------------------------------------------------------------------------------
{
  bool accept = (z0_min[i] <= z0) * (dphi_min[i] <= dphi) * (phi_slope_min[i] <= phi_slope) * (deta_min[i] <= deta);
  accept *= (z0 <= z0_max[i]) * (dphi <= dphi_max[i]) * (phi_slope <= phi_slope_max[i]) * (deta <= deta_max[i]);

  return accept;
}

//-------------------------------------------------------------------------------------------------------------------------------------------
__device__ data_type1 Diff_dydx (data_type1 *x, data_type1 *y, data_type1 *z, const int& it1, const int& it2, const int& it3, data_type1 max)
//-------------------------------------------------------------------------------------------------------------------------------------------
{
  data_type1 dy_12 = y[it2] - y[it1];
  data_type1 dy_23 = y[it2] - y[it3];
  data_type1 dx_12 = x[it1] - x[it2];
  data_type1 dx_23 = x[it2] - x[it3];

  data_type1 diff_dydx;

  if (dx_12 && dx_23)
    diff_dydx = (dy_12 / dx_12) - (dy_23 / dx_23);
  else if (dx_12)
    diff_dydx = (dy_12 * dx_12 > 0) ? max : -max;
  else if (dx_23)
    diff_dydx = (dy_23 * dx_23 < 0) ? max : -max;
  else
    diff_dydx = 0;

    return diff_dydx;
}

//----------------------------------------------------------------------------------------------------------------------------
__device__ data_type1 Diff_dzdr (data_type1 *R, data_type1 *z, const int& it1, const int& it2, const int& it3, data_type1 max)
//----------------------------------------------------------------------------------------------------------------------------
{
  data_type1 dz_12 = z[it2] - z[it1];
  data_type1 dz_23 = z[it3] - z[it2];
  data_type1 dr_12 = R[it2] - R[it1];
  data_type1 dr_23 = R[it3] - R[it2];

  data_type1 diff_dzdr;

  if (dr_12 && dr_23)
    diff_dzdr = (dz_12 / dr_12) - (dz_23 / dr_23);
  else if (dr_12)
    diff_dzdr = (dz_12 * dr_12 >= 0) ? max : -max;
  else if (dr_23)
    diff_dzdr = (dz_23 * dr_23 < 0) ? max : -max;
  else
    diff_dzdr = 0;

    return diff_dzdr;
}
