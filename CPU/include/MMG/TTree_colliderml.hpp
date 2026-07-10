/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2026 HUTH Benjamin
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

//======================================================
class TTree_colliderml {
//======================================================
public:
    // dataset_split_csv: path to a CSV with columns event_id,dataset.
    // dataset: only keep events whose dataset value matches this string.
    // Pass empty dataset_split_csv to disable filtering.
    TTree_colliderml(const std::string& hits_parquet_path,
                     const std::string& particles_parquet_path,
                     bool use_true_measurements = false,
                     bool skip_long_strips = false,
                     const std::string& dataset_split_csv = "",
                     const std::string& dataset = "trainset");

    int  n_events() const { return static_cast<int>(_event_ids.size()); }
    void GetEntry(int event_idx);

    // Current-event data — populated by GetEntry()
    uint32_t event_number;

    // Space points
    int nSP;
    std::vector<float>    SPx, SPy, SPz;
    std::vector<uint64_t> SP_particle_id;
    std::vector<uint32_t> SP_surface_id;
    std::vector<uint8_t>  SP_detector;   // 0 = pixel, 8 = strip
    std::vector<uint8_t>  SP_volume_id;
    std::vector<uint16_t> SP_layer_id;

    // Particles
    int nPart;
    std::vector<uint64_t> Part_particle_id;
    std::vector<int64_t>  Part_pdg_id;
    std::vector<float>    Part_px, Part_py, Part_pz;
    std::vector<float>    Part_vx, Part_vy, Part_vz;
    std::vector<bool>     Part_primary;

private:
    struct StoredHits {
        std::vector<float>    x, y, z;
        std::vector<uint64_t> particle_id;
        std::vector<uint32_t> surface_id;
        std::vector<uint8_t>  detector;
        std::vector<uint8_t>  volume_id;
        std::vector<uint16_t> layer_id;
    };

    struct StoredParticles {
        std::vector<uint64_t> particle_id;
        std::vector<int64_t>  pdg_id;
        std::vector<float>    px, py, pz;
        std::vector<float>    vx, vy, vz;
        std::vector<bool>     primary;
    };

    std::vector<uint32_t>              _event_ids;
    std::map<uint32_t, StoredHits>       _hits_by_event;
    std::map<uint32_t, StoredParticles>  _particles_by_event;

    void read_hits(const std::string& path, bool use_true_measurements, bool skip_long_strips);
    void read_particles(const std::string& path);
};
