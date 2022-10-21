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
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <TH2F.h>

namespace ActsExamples {

class EDAgraph : public IWriter {
 public:
  
  struct Config {
    std::string inputDir;
    // Where to place output files.
    std::string outputDir;
    //for true flag
    float minPt;
    long unsigned int minNHits;
  };
  
  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  EDAgraph(const Config& cfg, Acts::Logging::Level lvl);
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;
    std::unique_ptr<const Acts::Logger> m_logger;

    Float_t x[20]  = {0.,0.5,1.,2.0,3.,4.,6.,10.,20.,30.,100.};
    Float_t y[32] = {-4.,-3.5,-3.,-2.5,-2.,-1.5,-1.,-0.5,0.,0.5,1.,1.5,2.,2.5,3.,3.5,4.};
    TH2D *th2d_ptvseta=new TH2D("th2d_ptvseta","th2d_ptvseta",10,x,16,y);
    TH1D *th1d_pt=new TH1D("th1d_pt","th1d_pt",100,0,200);
    TH1D *th1d_eta=new TH1D("th1d_eta","th1d_eta",50,-5,5);
    TH1D *th1d_phi=new TH1D("th1d_phi","th1d_phi",40,-4,4);
      
    const Acts::Logger& logger() const { return *m_logger; }
};
}
