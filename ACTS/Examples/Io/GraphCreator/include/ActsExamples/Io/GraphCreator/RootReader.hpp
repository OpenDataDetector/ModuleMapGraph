// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.
#pragma once
#include "ActsExamples/Framework/IReader.hpp"
#include <Acts/Utilities/Logger.hpp>
#include <TFile.h>
#include <TTree.h>

namespace ActsExamples {

    class RootReader final : public IReader {
        public:
            struct Config {
                /// Where to read input files from.
                std::string inputDir;
            };

            RootReader(const Config& cfg, Acts::Logging::Level lvl);
            std::string name() const final override;
            ProcessCode read(const ActsExamples::AlgorithmContext& ctx) final override;
            std::pair<size_t, size_t> availableEvents() const final override;

        private:
            Config m_cfg;
            std::unique_ptr<const Acts::Logger> m_logger;
            const Acts::Logger& logger() const { return *m_logger; }

            std::pair<size_t, size_t> m_eventsRange;
            std::pair<size_t, size_t> determineEventFilesRange(const std::string& dir, const std::string& name);

            TFile *input_particles;
            TTree *ParticlesTree;
            TFile *input_clusters;
            TTree *clustersTree;
            //PARTICLES INITIAL
            /// Event identifier.
            uint32_t m_eventId;
            /// Event-unique particle identifier a.k.a barcode.
            uint64_t m_particleId;
            /*
            /// Particle type a.k.a. PDG particle number
            int32_t m_particleType;
            /// Production process type, i.e. what generated the particle.
            uint32_t m_process;
            /// Production position components in mm.
            float m_vx, m_vy, m_vz;
            // Production time in ns.
            float m_vt;
            /// Momentum components in GeV.
            float m_px, m_py, m_pz;
            /// Mass in GeV.
            float m_m;
            /// Charge in e.
            float m_q;
            // Derived kinematic quantities
            /// Direction pseudo-rapidity.
            float m_eta;
            /// Direction angle in the transverse plane.
            float m_phi;
            */
            /// Transverse momentum in GeV.
            float m_pt;
            /*
            // Decoded particle identifier; see Barcode definition for details.
            uint32_t m_vertexPrimary;
            uint32_t m_vertexSecondary;
            uint32_t m_particle;
            uint32_t m_generation;
            uint32_t m_subParticle;
            */
            //CLUSTERS

            int m_eventNr;                   ///< the event number of
            int m_volumeID;                  ///< volume identifier
            int m_layerID;                   ///< layer identifier
            int m_surfaceID;                 ///< surface identifier
            float m_x;                       ///< global x
            float m_y;                       ///< global y
            float m_z;                       ///< global z
            float m_t;                       ///< global t
            /*
            float m_lx;                      ///< local lx
            float m_ly;                      ///< local ly
            float m_cov_lx;                  ///< local covariance lx
            float m_cov_ly;                  ///< local covariance ly
            std::vector<int> m_cell_IDx;     ///< cell ID in lx
            std::vector<int> m_cell_IDy;     ///< cell ID in ly
            std::vector<float> m_cell_lx;    ///< local cell position x
            std::vector<float> m_cell_ly;    ///< local cell position y
            std::vector<float> m_cell_data;  ///< local cell position y

            // (optional) the truth position
            std::vector<float> m_t_gx;  ///< truth position global x
            std::vector<float> m_t_gy;  ///< truth position global y
            std::vector<float> m_t_gz;  ///< truth position global z
            std::vector<float> m_t_gt;  ///< truth time t
            std::vector<float> m_t_lx;  ///< truth position local x
            std::vector<float> m_t_ly;  ///< truth position local y
            std::vector<unsigned long>
            m_t_barcode;  ///< associated truth particle barcode
            */
    };

}



