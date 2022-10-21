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
#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"
#include "ActsExamples/Io/GraphCreator/GraphsReader.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <map>

namespace Acts {
  class TrackingVolume;
}

namespace ActsExamples {

class PerEdgePerformances : public IWriter {
 public:
  
  struct Config {
    /// The tracking geometry that is used to build the list of modules.
    /// Where to place output files.
    std::string outputDir;
    std::string inputDir;
    
  };

  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  PerEdgePerformances(const Config& cfg, Acts::Logging::Level lvl);
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;
    std::unique_ptr<const Acts::Logger> m_logger;

    int n_event=2000;

    //1D
    TH1D th1d_pt_predicted[2000]; 
    TString th1d_pt_string_predicted="th1d_pt_predicted";
    TH1D th1d_pt_predictedEtaInf2[2000]; 
    TString th1d_pt_string_predictedEtaInf2="th1d_pt_predictedEtaInf2";
    TH1D th1d_pt_predictedEtaSup2[2000]; 
    TString th1d_pt_string_predictedEtaSup2="th1d_pt_predictedEtaSup2";
    TH1D th1d_eta_predicted[2000]; 
    TString th1d_eta_string_predicted="th1d_eta_predicted";
    TH1D th1d_phi_predicted[2000]; 
    TString th1d_phi_string_predicted="th1d_phi_predicted";
    TH1D th1d_r_predicted[2000]; 
    TString th1d_r_string_predicted="th1d_r_predicted";

    TH1D th1d_eta_predictedFP[2000]; 
    TString th1d_eta_string_predictedFP="th1d_eta_predictedFP";
    TH1D th1d_phi_predictedFP[2000]; 
    TString th1d_phi_string_predictedFP="th1d_phi_predictedFP";
    TH1D th1d_r_predictedFP[2000]; 
    TString th1d_r_string_predictedFP="th1d_r_predictedFP";

    TH1D th1d_pt_solution[2000]; 
    TString th1d_pt_string_solution="th1d_pt_solution";
    TH1D th1d_pt_solutionEtaInf2[2000]; 
    TString th1d_pt_string_solutionEtaInf2="th1d_pt_solutionEtaInf2";
    TH1D th1d_pt_solutionEtaSup2[2000]; 
    TString th1d_pt_string_solutionEtaSup2="th1d_pt_solutionEtaSup2";
    TH1D th1d_eta_solution[2000]; 
    TString th1d_eta_string_solution="th1d_eta_solution";
    TH1D th1d_phi_solution[2000]; 
    TString th1d_phi_string_solution="th1d_phi_solution";
    TH1D th1d_r_solution[2000]; 
    TString th1d_r_string_solution="th1d_r_solution";

    TH1D th1d_solution_score[2000]; 
    TString th1d_solution_score_string="th1d_solution_score";
    TH1D th1d_fake_score[2000]; 
    TString th1d_fake_score_string="th1d_fake_score";
    TH1D th1d_masked_score[2000]; 
    TString th1d_masked_score_string="th1d_masked_score";

    TH1D th1d_TPR[2000]; 
    TString th1d_TPR_string="th1d_TPR";

    TH1D th1d_FPR[2000]; 
    TString th1d_FPR_string="th1d_FPR";

    
    TH2D *th2d_r_z_dropBin;

    //2D
    TH2D th2d_r_vs_z_predicted[2000]; 
    TString th2d_r_vs_z_string_predicted="th2d_r_vs_z_predicted";
    TH2D th2d_phi_vs_z_predicted[2000]; 
    TString th2d_phi_vs_z_string_predicted="th2d_phi_vs_z_predicted";

    TH2D th2d_pt_vs_eta_predicted[2000]; 
    TString th2d_pt_vs_eta_string_predicted="th2d_pt_vs_eta_predicted";

    TH2D th2d_r_vs_z_predictedFP[2000]; 
    TString th2d_r_vs_z_string_predictedFP="th2d_r_vs_z_predictedFP";
    TH2D th2d_phi_vs_z_predictedFP[2000]; 
    TString th2d_phi_vs_z_string_predictedFP="th2d_phi_vs_z_predictedFP";

    TH2D th2d_r_vs_z_solution[2000]; 
    TString th2d_r_vs_z_string_solution="th2d_r_vs_z_solution";
    TH2D th2d_phi_vs_z_solution[2000]; 
    TString th2d_phi_vs_z_string_solution="th2d_phi_vs_z_solution";

    TH2D th2d_pt_vs_eta_solution[2000]; 
    TString th2d_pt_vs_eta_string_solution="th2d_pt_vs_eta_solution";
    


    std::map<int,std::vector<int>> m_results_threading;

    bool is_target_particles(const AlgorithmContext& ctx, int long PID, float pt);
    bool is_non_target_particles(const AlgorithmContext& ctx, int long PID, float pt);
    bool is_SuperNon_target_particles(const AlgorithmContext& ctx,  int long PID,float radius, float eta);
    bool is_ghost(const AlgorithmContext& ctx, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation source, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation target);
        
    
    const Acts::Logger& logger() const { return *m_logger; }
};
}
