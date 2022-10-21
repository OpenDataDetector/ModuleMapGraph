// This file is part of the Acts project.
//
// Copyright (C) 2017-2018 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#pragma once

//#include <Acts/Geometry/TrackingGeometry.hpp>
//#include <Acts/Geometry/GeometryIdentifier.hpp>
#include <Acts/Utilities/Logger.hpp>
#include "ActsExamples/Framework/IWriter.hpp"
#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"
#include <limits>
#include<vector>
//#include <boost/bimap.hpp>
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>

namespace ActsExamples {

class EfficiencyMM : public IWriter {
 public:
  
  struct Config {
    std::string inputDir;
    // Where to place output files.
    std::string outputDir;
    std::string outputRootName;
    //input of the root Module map
    std::string inputModuleMap;
    //for true flag
    float minPt;
    long unsigned int minNHits;
  };
  
  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  EfficiencyMM(const Config& cfg, Acts::Logging::Level lvl);
  ~EfficiencyMM();
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;

    std::unique_ptr<const Acts::Logger> m_logger;

    // Module Mao
    TFile* m_mmFile;
    ModuleMap* m_modMap;

    // Counters
    unsigned int m_n_edges_true = 0;    // # all true edges in the events
    unsigned int m_n_edges_inMM = 0;    // # true edges corresponding to module connections present in the module map
    unsigned int m_n_edges_notInMM = 0; // # true edges corresponding to module connections absent in the module map
    unsigned int m_n_edges_pass = 0;    // # true edges passing the preselection (connection in the MM + pass the cuts)
    unsigned int m_n_edges_fail = 0;    // # true edges rejecetd by the preselection (connection in the MM but rejected by cuts)


    // Histos
    TFile *m_RootFile_MMefficiency;
    TH1D *th1d_pt;
    TH1D *th1d_eta;
    TH1D *th1d_phi;

    TH1D *th1d_pt_pass;
    TH1D *th1d_eta_pass;
    TH1D *th1d_phi_pass;

    TH1D *th1d_pt_connection;
    TH1D *th1d_eta_connection;
    TH1D *th1d_phi_connection;

    std::vector<TH1D*> m_hists;

      
    const Acts::Logger& logger() const { return *m_logger; }
};
}
