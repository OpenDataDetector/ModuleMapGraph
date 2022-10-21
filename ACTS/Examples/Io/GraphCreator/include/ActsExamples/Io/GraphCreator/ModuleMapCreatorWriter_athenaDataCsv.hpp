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
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <map>

namespace Acts {
  class TrackingVolume;
}

namespace ActsExamples {

class ModuleMapCreatorWriter_athenaDataCsv : public IWriter {
 public:
  
  struct Config {
    /// The tracking geometry that is used to build the list of modules.
    /// Where to place output files.
    std::string outputDir;
    std::string inputDir;
    std::string rootName;
    /// Cuts on the generated particles
    float minPt;
    long unsigned int minNHits;
    //flag to give cuts on geometric parameters
    bool giveCutsValues;
    // flag to save module connecion features
    bool saveModuleLinksTree;
  };

  
  
  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  ModuleMapCreatorWriter_athenaDataCsv(const Config& cfg, Acts::Logging::Level lvl);
  ~ModuleMapCreatorWriter_athenaDataCsv();
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;
    std::unique_ptr<const Acts::Logger> m_logger;

    //ModuleMap map
    ModuleMap m_modMap;
        
    TFile *m_RootFile;
    
    // For output TTree
    TTree *m_treeModuleLinks;
    int long m_tree_module1, m_tree_module2;
    double m_z0;
    double m_phislope;
    double m_deta;
    double m_dphi;
    double m_pt;
    double m_r1, m_r2;
    double m_z1, m_z2;
    double m_eta1, m_eta2;
    double m_phi1, m_phi2;
    int long m_barcode;
    long unsigned int m_nHits;
          
    const Acts::Logger& logger() const { return *m_logger; }
};
}
