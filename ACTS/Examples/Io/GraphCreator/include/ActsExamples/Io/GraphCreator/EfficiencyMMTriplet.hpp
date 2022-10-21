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
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Io/GraphCreator/ModuleMapTriplet.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include <limits>
#include<vector>
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>

namespace ActsExamples {

class EfficiencyMMTriplet : public IWriter {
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
    int cutPdgId;
    int maxEventId;
    int minEventId;
  };
  
  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  EfficiencyMMTriplet(const Config& cfg, Acts::Logging::Level lvl);
  ~EfficiencyMMTriplet();
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;

    std::unique_ptr<const Acts::Logger> m_logger;

    // Module Mao
    TFile* m_mmFile;
    ModuleMapTriplet m_modMap;
/*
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
    TH1D *th1d_pt_zoom;
    TH2D *th2d_r_z;

    TH1D *th1d_pt_pass;
    TH1D *th1d_eta_pass;
    TH1D *th1d_phi_pass;
    TH1D *th1d_pt_zoom_pass;
    TH2D *th2d_r_z_pass;

    TH1D *th1d_pt_connection;
    TH1D *th1d_eta_connection;
    TH1D *th1d_phi_connection;
    TH1D *th1d_pt_zoom_connection;

    TH2D *th2d_z_r_Notpass;
    TH2D *th2d_z_r_UnknowConnections;   

    TH2D *th2d_x_y_Notpass;
    TH2D *th2d_x_y_UnknowConnections;    

    int m_WaitedTrueEdges[1001] = {};
    int m_TrueEdges_pass[1001] = {};


    std::vector<TH1D*> m_hists;

    struct m_Links{
        int hitIds;
        float x;
        float y;
        float z;
        double dphi;
        double deta;
        double dy;
        double dx;
        double dz;
        double dr;
        CsvHitReader_athenaDataCsv_graphCreation::Hitinformation hitInfo;
    };
*/
      
    const Acts::Logger& logger() const { return *m_logger; }
};
}
