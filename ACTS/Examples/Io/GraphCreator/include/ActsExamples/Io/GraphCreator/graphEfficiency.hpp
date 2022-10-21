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

class graphEfficiency : public IWriter {
 public:
  
  struct Config {
    /// The tracking geometry that is used to build the list of modules.
    /// Where to place output files.
    std::string outputDir;
    std::string inputDir;
    bool isModuleMap;
    bool isMetricLearning;
    
  };

  /// Construct the module links writer.
  ///
  /// @param cfg is the configuration object
  /// @param lvl is the logging level
  graphEfficiency(const Config& cfg, Acts::Logging::Level lvl);
  std::string name() const final override;
  ProcessCode write(const AlgorithmContext& context) final override;
  ProcessCode endRun() final override;

  private:
    Config m_cfg;
    std::unique_ptr<const Acts::Logger> m_logger;

    std::vector<int> m_numberEvent;

    Float_t ptBin[36]  = {0.,0.2,0.4,0.6,0.8,1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,15.,20.,40.,100.};
    
    int levelCuts[63] = { // primaries not electrons
                        0,1,2, //3SP without pT cut
                        30,31,32,33,34,35, //3SP with pT cut
                        40,41,42,43,44,45, //4SP with pT cut
                        50,51,52,53,54,55, //5SP with pT cut
                        60,61,62,63,64,65, //6SP with pT cut
                        70,71,72,73,74,75, //7SP with pT cut
                        80,81,82,83,84,85, //8SP with pT cut
                        90,91,92,93,94,95, //9SP with pT cut
                        100,101,102,103,104,105, //10SP with pT cut
                        110,111,112,113,114,115, //11SP with pT cut
                        120,121,122,123,124,125, //12SP with pT cut
                };

    
    const Acts::Logger& logger() const { return *m_logger; }
};
}
