/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2024,2025 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 *
 * contributors:
 * 2025 HUTH Benjamin
 **********************************************************************/

#include <CUDA_geometric_cuts>

// This file contains device functions and kernels to implement the geometetric cuts
// in with an additional loop unrolling

/// Assume we have an query value i in the range (left, right),
/// and a prefix sum, also in this range.
/// This function finds the lower bound idx of the step in the prefix sum that
/// contains i
//------------------------------------------------------------------------------
__device__ void locateInPrefixSumBisect(int left, int right, int i, int &result,
                                        const int *prefix_sum) {
//------------------------------------------------------------------------------
  while (left <= right) {
    int mid = left + (right - left) / 2;
    if (i >= prefix_sum[mid] && i < prefix_sum[mid + 1]) {
      result = mid;
      break;
    }
    if (i < prefix_sum[mid]) {
      right = mid - 1;
    } else {
      left = mid + 1;
    }
  }
}

//-----------------------------------------------------------------------------------------------------
__global__ void count_src_hits_per_doublet (int *nb_src_hits_per_doublet,
                                            int nb_doublets, const int *modules1, const int *indices) {
//-----------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nb_doublets) return;

  int module1 = modules1[i];
  nb_src_hits_per_doublet[i] = indices[module1 + 1] - indices[module1];
}

// Device function that includes the logic for the loop-unrolled doublet cut
// Can be supplied with a function that is executed for each selected doublet
// Used to implement the counting and the cut kernel without code duplication
//-------------------------------------------------------------------------------------
template <typename T, typename F>
__device__ void doublet_cut_loop_unroll_impl (int i, int sum_nb_src_hits_per_doublet,
                                   int nb_doublets, const int *doublet_offsets,
                                   const int *modules1, const int *modules2,
                                   const T *R, const T *z, const T *eta,
                                   const T *phi, T *z0_min, T *z0_max,
                                   T *deta_min, T *deta_max, T *phi_slope_min,
                                   T *phi_slope_max, T *dphi_min, T *dphi_max,
                                   const int *indices, F &&function, T pi, T epsilon) {
//-------------------------------------------------------------------------------------
  // Since doublet_offsets should be the prefix sum of the
  // number of space points per doublet, we can construct the doublet index
  int doublet_idx = 0;
  locateInPrefixSumBisect(0, nb_doublets, i, doublet_idx, doublet_offsets);

  const int module1 = modules1[doublet_idx];
  const int module2 = modules2[doublet_idx];

  // we can reconstruct the SP1 index from start-index of SPs for module1,
  // and the difference between the current i and the start of the doublet
  // Note that several doublets can have the same module1
  const int k = indices[module1] + (i - doublet_offsets[doublet_idx]);

  T phi_SP1 = phi[k];
  T eta_SP1 = eta[k];
  T R_SP1 = R[k];
  T z_SP1 = z[k];

  for (int l = indices[module2]; l < indices[module2 + 1]; l++) {
    T z0, phi_slope, deta, dphi;
    hits_geometric_cuts<T> (R_SP1, R[l], z_SP1, z[l], eta_SP1, eta[l], phi_SP1, phi[l], pi, z0, phi_slope, deta, dphi, epsilon);

    if (apply_geometric_cuts (doublet_idx, z0, phi_slope, deta, dphi, z0_min, z0_max, deta_min, deta_max, phi_slope_min, phi_slope_max, dphi_min, dphi_max))
      function(k, l);
  }
}

/// Kernel that implements the edge counting for loop-unrolled style
//------------------------------------------------------------------------------------------------------------------------
template <class T>
__global__ void count_doublet_edges_loop_unroll (int *nb_edges_per_src_hit,
                                                int sum_nb_src_hits_per_doublet, int nb_doublets,
                                                const int *doublet_offsets, const int *modules1, const int *modules2,
                                                const T *R, const T *z, const T *eta, const T *phi, T *z0_min, T *z0_max,
                                                T *deta_min, T *deta_max, T *phi_slope_min, T *phi_slope_max, T *dphi_min,
                                                T *dphi_max, const int *indices, T pi, T epsilon) {
//------------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= sum_nb_src_hits_per_doublet)
    return;

  int edges = 0;
  doublet_cut_loop_unroll_impl<T>(i, sum_nb_src_hits_per_doublet, nb_doublets,
                                  doublet_offsets, modules1, modules2, R, z, eta, phi,
                                  z0_min, z0_max, deta_min, deta_max, phi_slope_min,
                                  phi_slope_max, dphi_min, dphi_max, indices,
                                  [&] __device__(int, int) { edges++;}, pi, epsilon);

  nb_edges_per_src_hit[i] = edges;
}

/// Kernel that implements the edge building for loop-unrolled style
//------------------------------------------------------------------------------
template <class T>
__global__ void build_doublet_edges_loop_unroll(
    int sum_nb_src_hits_per_doublet, int nb_doublets,
    const int *doublet_offsets, const int *modules1, const int *modules2,
    const T *R, const T *z, const T *eta, const T *phi, T *z0_min, T *z0_max,
    T *deta_min, T *deta_max, T *phi_slope_min, T *phi_slope_max, T *dphi_min,
    T *dphi_max, const int *indices, int *reduced_M1_hits, int *reduced_M2_hits,
    int *edge_sum, T pi, T epsilon) {
//------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= sum_nb_src_hits_per_doublet) {
    return;
  }

  int edges = 0;
  doublet_cut_loop_unroll_impl<T>(i, sum_nb_src_hits_per_doublet, nb_doublets,
                                  doublet_offsets, modules1, modules2, R, z, eta, phi,
                                  z0_min, z0_max, deta_min, deta_max, phi_slope_min,
                                  phi_slope_max, dphi_min, dphi_max, indices,
                                  [&] __device__(int k, int l) {
                                    reduced_M1_hits[edge_sum[i] + edges] = k;
                                    reduced_M2_hits[edge_sum[i] + edges] = l;
                                    edges++;
                                  }, pi, epsilon);
}

//------------------------------------------------------------------------------------------------------------------------------
__global__ void doublet_edge_sum (int *edge_sum, int nb_doublets, const int *doublet_offsets, const int *nb_edges_per_src_hit) {
//------------------------------------------------------------------------------------------------------------------------------
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  // Note that we want to get the maximum element es well
  if (i >= nb_doublets + 1) {
    return;
  }

  // Since nb_edges_per_src_hit is already a prefix sum, we can just copy the
  // elements on the boundary positions
  edge_sum[i] = nb_edges_per_src_hit[doublet_offsets[i]];
}
