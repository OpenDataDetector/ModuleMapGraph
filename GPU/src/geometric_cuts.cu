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

//-------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void doublet_cuts (int nb_doublets, int *modules1, int *modules2, data_type1 *R, data_type1 *z, data_type1 *eta, data_type1 *phi,
                              data_type1 *z0_min, data_type1 *z0_max, data_type1 *deta_min, data_type1 *deta_max,
                              data_type1 *phi_slope_min, data_type1 *phi_slope_max, data_type1 *dphi_min, data_type1 *dphi_max,
                              int *indices, data_type1 pi, data_type1 max, int *M1_SP, int *M2_SP, int* sorted_M2_SP, int *nb_edges, int max_edges)
//-------------------------------------------------------------------------------------------------------------------------------------------------
{
  // loop over module1 SP
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  int module2 = modules2[i];
  int shift = i * max_edges;
  int edges = shift;

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    data_type1 phi_SP1 = phi[k];
    data_type1 eta_SP1 = eta[k];
    data_type1 R_SP1 = R[k];
    data_type1 z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      data_type1 z0, phi_slope, deta, dphi;
      hits_geometric_cuts (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, max, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max)) {
        M1_SP[edges] = k;
        M2_SP[edges] = l;
        edges++;
      }
    }
  }

//  nb_edges[i+1] = edges-shift;
//  if (!nb_edges[i+1]) return;
  nb_edges[i] = edges-shift;
  if (!nb_edges[i]) return;

  for (int p=shift; p<edges; p++)
    sorted_M2_SP[p] = p;

  quick_sort (M2_SP, sorted_M2_SP, shift, edges);
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
__global__ void triplet_cuts (int nb_triplets, int *modules12_map, int *modules23_map, data_type1 *x, data_type1 *y, data_type1 *z, data_type1 *R, data_type1 *eta, data_type1 *phi,
                              data_type1 *MD12_z0_min, data_type1 *MD12_z0_max, data_type1 *MD12_deta_min, data_type1 *MD12_deta_max,
                              data_type1 *MD12_phi_slope_min, data_type1 *MD12_phi_slope_max, data_type1 *MD12_dphi_min, data_type1 *MD12_dphi_max,
                              data_type1 *MD23_z0_min, data_type1 *MD23_z0_max, data_type1 *MD23_deta_min, data_type1 *MD23_deta_max,
                              data_type1 *MD23_phi_slope_min, data_type1 *MD23_phi_slope_max, data_type1 *MD23_dphi_min, data_type1 *MD23_dphi_max,
                              data_type1 *diff_dydx_min, data_type1 *diff_dydx_max, data_type1 *diff_dzdr_min, data_type1 *diff_dzdr_max,
                              data_type1 pi, data_type1 max, int *M1_SP, int *M2_SP, int* sorted_M2_SP, int* edge_indices, int max_edges, int *vertices, int *edge_tag)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_triplets) return;

  int module12 = modules12_map[i];
  int module23 = modules23_map[i];

  int nb_hits_M12 = edge_indices[module12 + 1] - edge_indices[module12];
  int nb_hits_M23 = edge_indices[module23 + 1] - edge_indices[module23];

  bool hits_on_modules = nb_hits_M12 * nb_hits_M23;
  if (!hits_on_modules) return;

  int shift12 = module12 * max_edges;
  int shift23 = module23 * max_edges;

  int edge_shift12 = edge_indices[module12] - shift12;
  int edge_shift23 = edge_indices[module23] - shift23;

  int q = shift23;
  int last12 = shift12 + nb_hits_M12 - 1;
  int ind23 = shift23 + nb_hits_M23;
  for (int k=shift12; k<=last12; k++) {
    int p = sorted_M2_SP[k];
    int SP1 = M1_SP[p];
    int SP2 = M2_SP[p];
    bool next_ind = false;
    if (k < last12) next_ind = (SP2 != (M2_SP[sorted_M2_SP[k+1]]));

    data_type1 z0, phi_slope, deta, dphi;
    hits_geometric_cuts (R[SP1], R[SP2], z[SP1], z[SP2], eta[SP1], eta[SP2], phi[SP1], phi[SP2], pi, max, z0, phi_slope, deta, dphi);
    if (!apply_geometric_cuts (i, z0, phi_slope, deta, dphi, MD12_z0_min, MD12_z0_max, MD12_deta_min, MD12_deta_max, MD12_phi_slope_min, MD12_phi_slope_max, MD12_dphi_min, MD12_dphi_max)) continue;

    int l = q;
    for (; l<ind23 && SP2 != M1_SP[l]; l++); // search first hit indice on M23_1 = M12_2

    bool new_elt = false;
    for (; l<ind23 && SP2 == M1_SP[l]; l++) {
      int SP3 = M2_SP[l];
      hits_geometric_cuts (R[SP2], R[SP3], z[SP2], z[SP3], eta[SP2], eta[SP3], phi[SP2], phi[SP3], pi, max, z0, phi_slope, deta, dphi);
      if (!apply_geometric_cuts (i, z0, phi_slope, deta, dphi, MD23_z0_min, MD23_z0_max, MD23_deta_min, MD23_deta_max, MD23_phi_slope_min, MD23_phi_slope_max, MD23_dphi_min, MD23_dphi_max)) continue;

      data_type1 diff_dydx = Diff_dydx (x, y, z, SP1, SP2, SP3, max);
      if (!((diff_dydx >= diff_dydx_min[i]) * (diff_dydx <= diff_dydx_max[i]))) continue;

      data_type1 diff_dzdr = Diff_dzdr (R, z, SP1, SP2, SP3, max);
      if (! ((diff_dzdr >= diff_dzdr_min[i]) * (diff_dzdr <= diff_dzdr_max[i]))) continue;

      vertices[SP1] = vertices[SP2] = vertices[SP3] = true;
      edge_tag[edge_shift12+p] = edge_tag[edge_shift23+l] = true;
      new_elt = true;
    }
    if (next_ind && new_elt) q = l;
  }
}
