/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2024,2025 COLLARD Christophe
 * copyright © 2024,2025 Centre National de la Recherche Scientifique
 * copyright © 2024,2025 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__device__ void hits_geometric_cuts_debug (const T& R1, const T& R2, const T& z1, const T z2, const T& eta1, const T& eta2, const T& phi1, const T& phi2, const data_type2& pi, const T& max, T& z0, T& phi_slope, T& deta, T& dphi, int ivertex, int overtex)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  T dr = R2 - R1;
  T dz = z2 - z1;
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

//---------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void hits_geometric_cuts (T *z0, T *phi_slope, T *deta, T *dphi, int *SPi, int *SPo, T *R, T *z, T *eta, T *phi, data_type2 pi, int nb_doublets)
//---------------------------------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int SP1 = SPi[i];
  int SP2 = SPo[i];
  data_type2 R1 = R[SP1];
  T R2 = R[SP2];
  T z1 = z[SP1];
  T z2 = z[SP2];

  data_type2 dr = R2 - R1;
  data_type2 dz = z2 - z1;
  deta[i] = eta[SP1] - eta[SP2];
  data_type2 dphi_loc = phi[SP2] - phi[SP1];
  T pipi = 2 * pi;

  if (dphi_loc > pi) dphi_loc -= pipi;
  else if (dphi_loc < -pi) dphi_loc += pipi;
  dphi[i] = dphi_loc;

  if (dr) {
    phi_slope[i] = dphi_loc / dr;
    z0[i] = z1 - R1 * dz / dr;
  }
  else {
    z0[i] = 0;
    phi_slope[i] = 0;
  }

}

//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__device__ void hits_geometric_cuts (const T& R1, const T& R2, const T& z1, const T z2, const T& eta1, const T& eta2, const T& phi1, const T& phi2, const data_type2& pi, T& z0, T& phi_slope, T& deta, T& dphi)
//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  data_type2 dr = R2 - R1;
  data_type2 dz = z2 - z1;
  deta = eta1 - eta2;
  dphi = phi2 - phi1;

  if (dphi > pi) dphi -= 2 * pi;
  else if (dphi < -pi) dphi += 2 * pi;

  if (dr) {
    phi_slope = dphi / dr;
    z0 = z1 - (data_type2) R1 * dz / dr;
  }
  else {
    z0 = 0;
    phi_slope = 0;
  }
}

//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__device__ bool apply_geometric_cuts_test (int i, const T& z0, const T& phi_slope, const T& deta, const T& dphi, T *z0_min, T *z0_max, T *deta_min, T *deta_max, T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max, int ivertex, int overtex)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  bool accept = (z0_min[i] <= z0) * (dphi_min[i] <= dphi) * (phi_slope_min[i] <= phi_slope) * (deta_min[i] <= deta);
  accept *= (z0 <= z0_max[i]) * (dphi <= dphi_max[i]) * (phi_slope <= phi_slope_max[i]) * (deta <= deta_max[i]);

  return accept;
}

//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__device__ bool apply_geometric_cuts (int i, const T& z0, const T& phi_slope, const T& deta, const T& dphi, T *z0_min, T *z0_max, T *deta_min, T *deta_max, T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  bool accept = (z0_min[i] <= z0) * (dphi_min[i] <= dphi) * (phi_slope_min[i] <= phi_slope) * (deta_min[i] <= deta);
  accept *= (z0 <= z0_max[i]) * (dphi <= dphi_max[i]) * (phi_slope <= phi_slope_max[i]) * (deta <= deta_max[i]);

  return accept;
}

//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__device__ bool apply_geometric_cuts (const T& z0, const T& phi_slope, const T& deta, const T& dphi,
                                      const T& z0_min, const T& z0_max, const T& deta_min, const T& deta_max,
                                      const T& phi_slope_min, const T& phi_slope_max, const T& dphi_min, const T& dphi_max)
//-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  bool accept = (z0_min <= z0) * (dphi_min <= dphi) * (phi_slope_min <= phi_slope) * (deta_min <= deta);
  accept *= (z0 <= z0_max) * (dphi <= dphi_max) * (phi_slope <= phi_slope_max) * (deta <= deta_max);

  return accept;
}

//---------------------------------------------------------------------------------------
template <class T>
__device__ T Diff_dydx (T *x, T *y, T *z, const int& it1, const int& it2, const int& it3)
//---------------------------------------------------------------------------------------
{
  data_type2 dy_12 = y[it2] - y[it1];
  data_type2 dy_23 = y[it2] - y[it3];
  data_type2 dx_12 = x[it1] - x[it2];
  data_type2 dx_23 = x[it2] - x[it3];

  data_type2 diff_dydx = 0;

  if (dx_12 && dx_23)
    diff_dydx = (dy_12 / dx_12) - (dy_23 / dx_23);
  else if (dx_12)
    diff_dydx = dy_12 / dx_12; // force dy_23/dx_23 to 0
  else if (dx_23)
    diff_dydx = -dy_23 / dx_23; // force dy_12/dx_12 to 0

  return (T) diff_dydx;
}

//---------------------------------------------------------------------------------
template <class T>
__device__ T Diff_dzdr (T *R, T *z, const int& it1, const int& it2, const int& it3)
//---------------------------------------------------------------------------------
{
  data_type2 dz_12 = z[it2] - z[it1];
  data_type2 dz_23 = z[it3] - z[it2];
  data_type2 dr_12 = R[it2] - R[it1];
  data_type2 dr_23 = R[it3] - R[it2];

  T diff_dzdr = 0;

  if (dr_12 && dr_23)
    diff_dzdr = (dz_12 / dr_12) - (dz_23 / dr_23);
  else if (dr_12)
    diff_dzdr = dz_12 / dr_12; // force dz_23/dr_23 to 0
  else if (dr_23)
    diff_dzdr = -dz_23 / dr_23; // force dz_12/dr_12 to 0

  return diff_dzdr;
}

//-----------------------------------------------------------------------------------------------------
template <class T>
__global__ void count_edges (int *nb_edges, bool *mask, int nb_doublets, int *modules1, int *modules2, T *R, T *z, T *eta, T *phi,
                              T *z0_min, T *z0_max, T *deta_min, T *deta_max,
                              T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max,
                              int *indices, T pi)
//-----------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  int module2 = modules2[i];
  int edges = 0;

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    T phi_SP1 = phi[k];
    T eta_SP1 = eta[k];
    T R_SP1 = R[k];
    T z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      T z0, phi_slope, deta, dphi;
      hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max))
        edges++;
    }
  }

  nb_edges[i] = edges;
  mask[i] = (edges != 0);
}

//-----------------------------------------------------------------------------------------------------
template <class T>
__global__ void count_edges (int *nb_edges, int nb_doublets, int *modules1, int *modules2, T *R, T *z, T *eta, T *phi,
                              T *z0_min, T *z0_max, T *deta_min, T *deta_max,
                              T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max,
                              int *indices, T pi)
//-----------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  int module2 = modules2[i];
  int edges = 0;

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    T phi_SP1 = phi[k];
    T eta_SP1 = eta[k];
    T R_SP1 = R[k];
    T z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      T z0, phi_slope, deta, dphi;
      hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max))
        edges++;
    }
  }

  nb_edges[i] = edges;
}

//-----------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void doublet_cuts (int *M1_SP, int *M2_SP, bool* active_doublets, int nb_active_doublets, 
                              int *modules1, int *modules2, T *R, T *z, T *eta, T *phi,
                              T *z0_min, T *z0_max, T *deta_min, T *deta_max, T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max,
                              int *indices, T pi, int *nb_edges)
//-----------------------------------------------------------------------------------------------------------------------------------------
{
  // loop over module1 SP
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_active_doublets) return;
  if (!active_doublets[i]) return;
//  int j = active_doublets[i];

  int module1 = modules1[i];
  int module2 = modules2[i];
  int edges = nb_edges[i];

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    T phi_SP1 = phi[k];
    T eta_SP1 = eta[k];
    T R_SP1 = R[k];
    T z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      T z0, phi_slope, deta, dphi;
      hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max)) {
        M1_SP[edges] = k;
        M2_SP[edges] = l;
        edges++;
      }
    }
  }
}

//-----------------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void doublet_cuts (int *M1_SP, int *M2_SP,
                              int* active_doublets, int nb_active_doublets,
                              int *modules1, int *modules2, T *R, T *z, T *eta, T *phi,
                              T *z0_min, T *z0_max, T *deta_min, T *deta_max, T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max,
                              int *indices, T pi, int *nb_edges)
//-----------------------------------------------------------------------------------------------------------------------------------------
{
  // loop over module1 SP
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_active_doublets) return;
  int j = active_doublets[i];

  int module1 = modules1[i];
  int module2 = modules2[i];
  int edges = nb_edges[i];

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    T phi_SP1 = phi[k];
    T eta_SP1 = eta[k];
    T R_SP1 = R[k];
    T z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      T z0, phi_slope, deta, dphi;
      hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (j, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max)) {
        M1_SP[edges] = k;
        M2_SP[edges] = l;
        edges++;
      }
    }
  }
}

//------------------------------------------------------------------------------------------------------
template <class T>
__global__ void doublet_cuts (int *M1_SP, int *M2_SP,
                              int nb_doublets, int *modules1, int *modules2, T *R, T *z, T *eta, T *phi,
                              T *z0_min, T *z0_max, T *deta_min, T *deta_max,
                              T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max,
                              int *indices, T pi, int *nb_edges)
//------------------------------------------------------------------------------------------------------
{
  // loop over module1 SP
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  int module2 = modules2[i];
  int edges = nb_edges[i];

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    T phi_SP1 = phi[k];
    T eta_SP1 = eta[k];
    T R_SP1 = R[k];
    T z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      T z0, phi_slope, deta, dphi;
      hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max)) {
        M1_SP[edges] = k;
        M2_SP[edges] = l;
        edges++;
      }
    }
  }
}

//------------------------------------------------------------------------------------------------------
template <class T>
__global__ void doublet_cuts (int nb_doublets, int *modules1, int *modules2, T *R, T *z, T *eta, T *phi,
                              T *z0_min, T *z0_max, T *deta_min, T *deta_max,
                              T *phi_slope_min, T *phi_slope_max, T *dphi_min, T *dphi_max,
                              int *indices, T pi, int *M1_SP, int *M2_SP, int *nb_edges, int max_edges)
//------------------------------------------------------------------------------------------------------
{
  // loop over module1 SP
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  int module2 = modules2[i];
  int shift = i * max_edges;
  int edges = shift;

  for (int k = indices[module1]; k < indices[module1+1]; k++) {
    T phi_SP1 = phi[k];
    T eta_SP1 = eta[k];
    T R_SP1 = R[k];
    T z_SP1 = z[k];

    for (int l = indices[module2]; l < indices[module2+1]; l++) {
      T z0, phi_slope, deta, dphi;
      hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi);

      if (apply_geometric_cuts (i, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max)) {
        M1_SP[edges] = k;
        M2_SP[edges] = l;
        edges++;
      }
    }
  }

  if (edges-shift >= max_edges) printf ("\033[31m WARNING: max edges reached, increase max_edges to %d \033[0m \n", edges-shift);
  nb_edges[i] = edges-shift;
}

//-------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void triplet_cuts (int nb_triplets, int *modules12_map, int *modules23_map, T *x, T *y, T *z, T *R,
                              T *z0, T *phi_slope, T *deta, T *dphi,
                              T *MD12_z0_min, T *MD12_z0_max, T *MD12_deta_min, T *MD12_deta_max,
                              T *MD12_phi_slope_min, T *MD12_phi_slope_max, T *MD12_dphi_min, T *MD12_dphi_max,
                              T *MD23_z0_min, T *MD23_z0_max, T *MD23_deta_min, T *MD23_deta_max,
                              T *MD23_phi_slope_min, T *MD23_phi_slope_max, T *MD23_dphi_min, T *MD23_dphi_max,
                              T *diff_dydx_min, T *diff_dydx_max, T *diff_dzdr_min, T *diff_dzdr_max,
                              T pi, int *M1_SP, int *M2_SP, int* sorted_M2_SP, int* edge_indices, bool *vertices, bool *edge_tag)
//-------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_triplets) return;

  int module12 = modules12_map[i];
  int module23 = modules23_map[i];

  int shift12 = edge_indices[module12];
  int shift23 = edge_indices[module23];

  int nb_hits_M12 = edge_indices[module12 + 1] - shift12;
  int nb_hits_M23 = edge_indices[module23 + 1] - shift23;

  bool hits_on_modules = nb_hits_M12 && nb_hits_M23;
  if (!hits_on_modules) return;

  int last12 = shift12 + nb_hits_M12 - 1;
  int ind23 = shift23 + nb_hits_M23;

  T z0_min12 = MD12_z0_min[i]; T deta_min12 = MD12_deta_min[i]; T phi_slope_min12 = MD12_phi_slope_min[i]; T dphi_min12 = MD12_dphi_min[i];
  T z0_max12 = MD12_z0_max[i]; T deta_max12 = MD12_deta_max[i]; T phi_slope_max12 = MD12_phi_slope_max[i]; T dphi_max12 = MD12_dphi_max[i];
  
  T z0_min23 = MD23_z0_min[i]; T deta_min23 = MD23_deta_min[i]; T phi_slope_min23 = MD23_phi_slope_min[i]; T dphi_min23 = MD23_dphi_min[i];
  T z0_max23 = MD23_z0_max[i]; T deta_max23 = MD23_deta_max[i]; T phi_slope_max23 = MD23_phi_slope_max[i]; T dphi_max23 = MD23_dphi_max[i];

  T diff_dy_dx_min = diff_dydx_min[i];
  T diff_dy_dx_max = diff_dydx_max[i];
  T diff_dz_dr_min = diff_dzdr_min[i];
  T diff_dz_dr_max = diff_dzdr_max[i];

  for (int k=shift12; k<=last12; k++) {
    int p = sorted_M2_SP[k];
    int SP1 = M1_SP[p];
    int SP2 = M2_SP[p];
    bool next_ind = false;

    if (k < last12) next_ind = (SP2 != (M2_SP[sorted_M2_SP[k+1]]));

    if (!apply_geometric_cuts (z0[p], phi_slope[p], deta[p], dphi[p], z0_min12, z0_max12, deta_min12, deta_max12, phi_slope_min12, phi_slope_max12, dphi_min12, dphi_max12)) continue;

    int l = shift23;
    for (; l<ind23 && SP2 != M1_SP[l]; l++); // search first hit indice on M23_1 = M12_2

    bool new_elt = false;

    for (; l<ind23 && SP2 == M1_SP[l]; l++) {
      int SP3 = M2_SP[l];
      if (!apply_geometric_cuts (z0[l], phi_slope[l], deta[l], dphi[l], z0_min23, z0_max23, deta_min23, deta_max23, phi_slope_min23, phi_slope_max23, dphi_min23, dphi_max23)) continue;

      T diff_dydx = Diff_dydx (x, y, z, SP1, SP2, SP3);
      if (diff_dydx < diff_dy_dx_min || diff_dydx > diff_dy_dx_max) continue;

      T diff_dzdr = Diff_dzdr (R, z, SP1, SP2, SP3);
      if (diff_dzdr < diff_dz_dr_min || diff_dzdr > diff_dz_dr_max) continue;
      vertices[SP3] = true;
      edge_tag[l] = true;
      new_elt = true;
    }

    if (new_elt) {
      edge_tag[p] = true;
      vertices[SP1] = true;
      vertices[SP2] = true;
    }
    if (next_ind && new_elt) shift23 = l;
  }
}

//-------------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void triplet_cuts (bool *vertices, bool *edge_tag, int* active_triplets, int nb_triplets, int *modules12_map, int *modules23_map, T *x, T *y, T *z, T *R,
                              T *z0, T *phi_slope, T *deta, T *dphi,
                              T *MD12_z0_min, T *MD12_z0_max, T *MD12_deta_min, T *MD12_deta_max,
                              T *MD12_phi_slope_min, T *MD12_phi_slope_max, T *MD12_dphi_min, T *MD12_dphi_max,
                              T *MD23_z0_min, T *MD23_z0_max, T *MD23_deta_min, T *MD23_deta_max,
                              T *MD23_phi_slope_min, T *MD23_phi_slope_max, T *MD23_dphi_min, T *MD23_dphi_max,
                              T *diff_dydx_min, T *diff_dydx_max, T *diff_dzdr_min, T *diff_dzdr_max,
                              T pi, int *M1_SP, int *M2_SP, int* sorted_M2_SP, int* edge_indices)
//-------------------------------------------------------------------------------------------------------------------------------
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_triplets) return;

  int j = active_triplets[i];

  int module12 = modules12_map[j];
  int module23 = modules23_map[j];

  int shift12 = edge_indices[module12];
  int shift23 = edge_indices[module23];

  int nb_hits_M12 = edge_indices[module12 + 1] - shift12;
  int nb_hits_M23 = edge_indices[module23 + 1] - shift23;

  int last12 = shift12 + nb_hits_M12 - 1;
  int ind23 = shift23 + nb_hits_M23;

  T z0_min12 = MD12_z0_min[j]; T deta_min12 = MD12_deta_min[j]; T phi_slope_min12 = MD12_phi_slope_min[j]; T dphi_min12 = MD12_dphi_min[j];
  T z0_max12 = MD12_z0_max[j]; T deta_max12 = MD12_deta_max[j]; T phi_slope_max12 = MD12_phi_slope_max[j]; T dphi_max12 = MD12_dphi_max[j];
  
  T z0_min23 = MD23_z0_min[j]; T deta_min23 = MD23_deta_min[j]; T phi_slope_min23 = MD23_phi_slope_min[j]; T dphi_min23 = MD23_dphi_min[j];
  T z0_max23 = MD23_z0_max[j]; T deta_max23 = MD23_deta_max[j]; T phi_slope_max23 = MD23_phi_slope_max[j]; T dphi_max23 = MD23_dphi_max[j];

  T diff_dy_dx_min = diff_dydx_min[j];
  T diff_dy_dx_max = diff_dydx_max[j];
  T diff_dz_dr_min = diff_dzdr_min[j];
  T diff_dz_dr_max = diff_dzdr_max[j];

  for (int k=shift12; k<=last12; k++) {
    int p = sorted_M2_SP[k];
    int SP1 = M1_SP[p];
    int SP2 = M2_SP[p];
    bool next_ind = false;

    if (k < last12) next_ind = (SP2 != (M2_SP[sorted_M2_SP[k+1]]));

    if (!apply_geometric_cuts (z0[p], phi_slope[p], deta[p], dphi[p], z0_min12, z0_max12, deta_min12, deta_max12, phi_slope_min12, phi_slope_max12, dphi_min12, dphi_max12)) continue;

    int l = shift23;
    for (; l<ind23 && SP2 != M1_SP[l]; l++); // search first hit indice on M23_1 = M12_2

    bool new_elt = false;

    for (; l<ind23 && SP2 == M1_SP[l]; l++) {
      int SP3 = M2_SP[l];
      if (!apply_geometric_cuts (z0[l], phi_slope[l], deta[l], dphi[l], z0_min23, z0_max23, deta_min23, deta_max23, phi_slope_min23, phi_slope_max23, dphi_min23, dphi_max23)) continue;

      T diff_dydx = Diff_dydx (x, y, z, SP1, SP2, SP3);
      if (diff_dydx < diff_dy_dx_min || diff_dydx > diff_dy_dx_max) continue;

      T diff_dzdr = Diff_dzdr (R, z, SP1, SP2, SP3);
      if (diff_dzdr < diff_dz_dr_min || diff_dzdr > diff_dz_dr_max) continue;
      vertices[SP3] = true;
      edge_tag[l] = true;
      new_elt = true;
    }

    if (new_elt) {
      edge_tag[p] = true;
      vertices[SP1] = true;
      vertices[SP2] = true;
    }
    if (next_ind && new_elt) shift23 = l;
  }
}
