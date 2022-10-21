// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

/// @file
/// @brief Plain structs that each define one row in a TrackML csv file

#pragma once

#include <cstdint>

#include <dfe/dfe_namedtuple.hpp>

namespace ActsExamples {

struct ParticleDataAthena {
  /// Event-unique particle identifier.
  int long particle_id;
  /// Particle type number a.k.a. PDG particle number.
  int32_t pdgId;
  /// Production position components in mm.
  float vx, vy, vz;
  /// Momentum components in MeV.
  float px, py, pz,pt;
  /// Charge in e.
  float charge;
  /// radius
  float radius;
  //eta
  float eta;
  //subevent
  int subevent;
  int long barcode;
  //
  int vProdNIn;
  int vProdNOut;
  int vProdBarcode;
  int vProdStatus;

  DFE_NAMEDTUPLE(ParticleDataAthena, particle_id, pdgId, vx, vy, vz,
                 px, py, pz,pt, charge, radius,eta,subevent,barcode,vProdNIn,vProdNOut,vProdBarcode,vProdStatus);
};

struct HitDataAthena {
  /// Event-unique hit identifier. Each value can appear at most once.
  uint64_t hit_id;
  /// Hit surface identifier. Not available in the TrackML datasets.
  float x, y, z;
  /// cluster id
  //int cluster_id;
  /// Event-unique particle identifier.
  int long particle_id;
  ///pixel or strip
  std::string hardware;
  /// barrel or endcpas
  int long barrel_endcap;
  ///layer disk
  int long layer_disk;
  ///eta module
  int long eta_module;
  ///phi module
  int long phi_module;
  /// angle
  //float eta_angle_1, phi_angle_1;
  // ID
  unsigned int long ID;
  //float norm_x, norm_y, norm_z; to add 
  int long particle_id_1, particle_id_2;

  DFE_NAMEDTUPLE(HitDataAthena, hit_id, x, y, z, particle_id, hardware, barrel_endcap, layer_disk, eta_module, phi_module, ID, particle_id_1, particle_id_2);
};
}  // namespace ActsExamples
