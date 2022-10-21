// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/RootReader.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include <boost/filesystem.hpp>
#include <TFile.h>
#include <TTree.h>

//Function to deal with event id pool
std::pair<size_t, size_t> ActsExamples::RootReader::determineEventFilesRange(const std::string& dir, const std::string& name){


    using boost::filesystem::current_path;
    using boost::filesystem::directory_iterator;
    using boost::filesystem::path;

    ACTS_LOCAL_LOGGER(
        Acts::getDefaultLogger("EventFilesRange", Acts::Logging::VERBOSE));

    // ensure directory path is valid
    auto dir_path = dir.empty() ? current_path() : path(dir);
    if (not exists(dir_path)) {
        throw std::runtime_error("'" + dir_path.native() + "' does not exists");
    }
    if (not is_directory(dir_path)) {
        throw std::runtime_error("'" + dir_path.native() + "' is not a directory");
    }

    // invalid default range that allows simple restriction later on
    size_t eventMin = SIZE_MAX;
    size_t eventMax = 0;


    // filter matching event files from the directory listing
    //std::string filename;
    //std::regex re("^event([0-9]+)-" + name + "$");
    //std::cmatch match;
    /*
    for (const auto& f : directory_iterator(dir_path)) {

        if ((not exists(f.status())) or (not is_regular_file(f.status()))) {
            continue;
        }

        // keep a copy so the match can refer to the underlying const char*
        filename = f.path().filename().native();
        if (std::regex_match(filename.c_str(), match, re)) {
            ACTS_VERBOSE("Matching file " << filename);

            // first sub_match is the whole string, second should be the event number
            size_t event = 0;
            auto ret = std::from_chars(match[1].first, match[1].second, event);
            if (ret.ptr == match[1].first) {
                throw std::runtime_error("Could not extract event number from filename");
            }
            // enlarge available event range
            eventMin = std::min(eventMin, event);
            eventMax = std::max(eventMax, event);
        }
    }
    */  
    eventMin=0;
    eventMax=999;
    std::cout<<"######\n#####\nRANGE IS HARDCODED\n######\n#####"<<std::endl;
    ACTS_VERBOSE("Detected event range [" << eventMin << "," << eventMax << "]");

    // should only occur if no files matched and the initial values persisted.
    if (eventMax < eventMin) {
        return std::make_pair(0u, 0u);
    }
    return std::make_pair(eventMin, eventMax + 1);
}




ActsExamples::RootReader::RootReader(
    const ActsExamples::RootReader::Config& cfg,
    Acts::Logging::Level lvl)
    : m_cfg(cfg),
    m_logger(Acts::getDefaultLogger("RootReader", lvl)),
    m_eventsRange(ActsExamples::RootReader::determineEventFilesRange(cfg.inputDir, "particles_initial.root")) {

    //To do: check here if all events have all needed files

    //clusters
    auto path_RootClustersFile = joinPaths(m_cfg.inputDir, "clusters.root");
    input_clusters = TFile::Open(path_RootClustersFile.c_str(),"READ");
    clustersTree = (TTree*)input_clusters->Get("clusters");
    clustersTree->SetBranchAddress("event_nr", &m_eventNr);
    clustersTree->SetBranchAddress("volume_id", &m_volumeID);
    clustersTree->SetBranchAddress("layer_id", &m_layerID);
    clustersTree->SetBranchAddress("surface_id", &m_surfaceID);
    clustersTree->SetBranchAddress("g_x", &m_x);//global
    clustersTree->SetBranchAddress("g_y", &m_y);//global
    clustersTree->SetBranchAddress("g_z", &m_z);//global
    clustersTree->SetBranchAddress("g_t", &m_t);
    //clustersTree->SetBranchAddress("l_x", &m_lx);
    //clustersTree->SetBranchAddress("l_y", &m_ly);
    //clustersTree->SetBranchAddress("cov_l_x", &m_cov_lx);
    //clustersTree->SetBranchAddress("cov_l_y", &m_cov_ly);
    //clustersTree->SetBranchAddress("cell_ID_x", &m_cell_IDx);
    //clustersTree->SetBranchAddress("cell_ID_y", &m_cell_IDy);
    //clustersTree->SetBranchAddress("cell_l_x", &m_cell_lx);
    //clustersTree->SetBranchAddress("cell_l_y", &m_cell_ly);
    //clustersTree->SetBranchAddress("cell_data", &m_cell_data);
    //clustersTree->SetBranchAddress("truth_g_x", &m_t_gx);
    //clustersTree->SetBranchAddress("truth_g_y", &m_t_gy);
    //clustersTree->SetBranchAddress("truth_g_z", &m_t_gz);
    //clustersTree->SetBranchAddress("truth_g_t", &m_t_gt);
    //clustersTree->SetBranchAddress("truth_l_x", &m_t_lx);
    //clustersTree->SetBranchAddress("truth_l_y", &m_t_ly);
    //clustersTree->SetBranchAddress("truth_barcode", &m_t_barcode);

    //particles_initial
    auto path_RootParticlesFile = joinPaths(m_cfg.inputDir, "particles_initial.root");
    input_particles = TFile::Open(path_RootParticlesFile.c_str(),"READ");
    ParticlesTree = (TTree*)input_particles->Get("particles");
    ParticlesTree->SetBranchAddress("event_id", &m_eventId);
    ParticlesTree->SetBranchAddress("particle_id", &m_particleId);
    //ParticlesTree->SetBranchAddress("particle_type", &m_particleType);
    //ParticlesTree->SetBranchAddress("process", &m_process);
    //ParticlesTree->SetBranchAddress("vx", &m_vx);
    //ParticlesTree->SetBranchAddress("vy", &m_vy);
    //ParticlesTree->SetBranchAddress("vz", &m_vz);
    //ParticlesTree->SetBranchAddress("vt", &m_vt);
    //ParticlesTree->SetBranchAddress("px", &m_px);
    //ParticlesTree->SetBranchAddress("py", &m_py);
    //ParticlesTree->SetBranchAddress("pz", &m_pz);
    //ParticlesTree->SetBranchAddress("m", &m_m);
    //ParticlesTree->SetBranchAddress("q", &m_q);
    //ParticlesTree->SetBranchAddress("eta", &m_eta);
    //ParticlesTree->SetBranchAddress("phi", &m_phi);
    ParticlesTree->SetBranchAddress("pt", &m_pt);
    //ParticlesTree->SetBranchAddress("vertex_primary", &m_vertexPrimary);
    //ParticlesTree->SetBranchAddress("vertex_secondary", &m_vertexSecondary);
    //ParticlesTree->SetBranchAddress("particle", &m_particle);
    //ParticlesTree->SetBranchAddress("generation", &m_generation);
    //ParticlesTree->SetBranchAddress("sub_particle", &m_subParticle);

    }


std::string ActsExamples::RootReader::name()
    const {
  return "RootReader";
}

std::pair<size_t, size_t> ActsExamples::RootReader::availableEvents() const {
  return m_eventsRange;
}

ActsExamples::ProcessCode ActsExamples::RootReader::read(const ActsExamples::AlgorithmContext& ctx) {

    
    for (int i=0; i<ParticlesTree->GetEntries(); i++) {

        ParticlesTree->GetEntry(i);
        //std::cout<<m_pt<<std::endl;


    }




    return ActsExamples::ProcessCode::SUCCESS;
    }

