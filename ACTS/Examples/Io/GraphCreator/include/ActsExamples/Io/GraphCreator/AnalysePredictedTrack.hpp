// This file is part of the Acts project.
//
// Copyright (C) 2017-2018 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#pragma once

#include <Acts/Utilities/Logger.hpp>
#include "ActsExamples/Framework/IWriter.hpp"
#include "ActsExamples/Io/Csv/CsvPredictedTrackReader.hpp"
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <TH2F.h>

namespace ActsExamples {

    class AnalysePredictedTrack : public IWriter {
        public:

            struct Config {
                std::string inputDir;
                std::string outputDir;
                float minPt;
                long unsigned int minNHits;
            };

            /// Construct the module links writer.
            ///
            /// @param cfg is the configuration object
            /// @param lvl is the logging level
            AnalysePredictedTrack(const Config& cfg, Acts::Logging::Level lvl);
            std::string name() const final override;
            ProcessCode write(const AlgorithmContext& context) final override;
            ProcessCode endRun() final override;

            struct m_track_truthAssociation {
                int long main_pid{-1}; //main pid of the track
                float appearance_percent{-1.}; //percent of the main pid in the track
                std::vector<int> list_hits_track; //list of hits of the track
                std::vector< long int> list_pids_track; //list of pids of the track
                int shared_hit{-1}; //hit id of the shared hit if any
                bool shared{false};
                std::vector<int> split_cluster; //list of hit belonging to the same module
                int choose_one_splitCluster{-1}; //hit id of the hit "chosen" among the split cluster
                //matching particle informations
                int track_number{-1}; //this is to know the number of track of each particle
                int long particle_id_particleMatched{-1};
                float vx_particleMatched{0.};
                float vy_particleMatched{0.};
                float vz_particleMatched{0.};
                float pt_particleMatched{0.};
                float eta_particleMatched{0.};
                std::vector<int> list_hits_particleMatched;
                int long barcode_particleMatched{0};
                //matchin quality criteria
                float percent_hit_miss{0.};
                bool is_perfectMatching{false};
                int diff_len_track_particle{100};
            };

            struct CompareParticleId {
                // support transparent comparision between identifiers and full objects
                using is_transparent = void;
                template <typename T>
                constexpr bool operator()(const T& left, const T& right) const {
                    return left.main_pid > right.main_pid;
                }
                template <typename T>
                constexpr bool operator()(int long left_pid, const T& right) const {
                    return left_pid < right.main_pid;
                }
                template <typename T>
                constexpr bool operator()(const T& left, int long right_pid) const {
                    return left.main_pid < right_pid;
                }
            };

        private:
            Config m_cfg;
            std::unique_ptr<const Acts::Logger> m_logger;

            //Float_t x[20]  = {0.,0.5,1.,2.0,3.,4.,6.,10.,20.,30.,100.};
            //Float_t y[32] = {-4.,-3.5,-3.,-2.5,-2.,-1.5,-1.,-0.5,0.,0.5,1.,1.5,2.,2.5,3.,3.5,4.};
            //TH2D *th2d_ptvseta=new TH2D("th2d_ptvseta","th2d_ptvseta",10,x,16,y);
            //TH1D *th1d_pt=new TH1D("th1d_pt","th1d_pt",100,0,200);
            //TH1D *th1d_eta=new TH1D("th1d_eta","th1d_eta",50,-5,5);
            //TH1D *th1d_phi=new TH1D("th1d_phi","th1d_phi",40,-4,4);

            const Acts::Logger& logger() const { return *m_logger; }
            void getMainPid(const ActsExamples::CsvPredictedTrackReader::Track track,  ActsExamples::AnalysePredictedTrack::m_track_truthAssociation& track_truthAssociation) const;
            int getNumberCommonHit(std::vector<std::vector<int>> hitsParticle, ActsExamples::AnalysePredictedTrack::m_track_truthAssociation& track_truthAssociation);

    };
}
