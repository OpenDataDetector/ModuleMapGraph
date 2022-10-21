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
#include "ActsExamples/Io/GraphCreator/ModuleMapTriplet.hpp"
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <map>

namespace Acts {
  class TrackingVolume;
}

namespace ActsExamples {

class ModuleMapTripletCreatorWriter : public IWriter {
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
    // flag to not follow electron
    bool not_follow_electron;
  };

  
  
  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  ModuleMapTripletCreatorWriter(const Config& cfg, Acts::Logging::Level lvl);
  ~ModuleMapTripletCreatorWriter();
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;
    std::unique_ptr<const Acts::Logger> m_logger;

    //ModuleMap map
    ModuleMapTriplet m_modMap;
        
    TFile *m_RootFile;
    double m_pt;
    //double m_r1, m_r2;
    //double m_z1, m_z2;
    //double m_eta1, m_eta2;
    //double m_phi1, m_phi2;
    int long m_barcode;
    long unsigned int m_nHits;
          
    const Acts::Logger& logger() const { return *m_logger; }
};
}
