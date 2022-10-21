// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include <memory>
#include "ActsExamples/Framework/Sequencer.hpp"

#include "ActsExamples/Io/Csv/CsvOptionsReader.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Options/CommonOptions.hpp"
#include "ActsExamples/Utilities/Options.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"
#include "ActsExamples/Io/GraphCreator/EfficiencyMMTriplet.hpp"


//using namespace Acts::UnitLiterals;
using namespace ActsExamples;


int main(int argc, char* argv[]) {
  // setup and parse options
//  auto desc = Options::makeDefaultOptions();
//  Options::addSequencerOptions(desc);
  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_sequencer_options (desc);
  Options::addInputOptions(desc);
  Options::addGraphCreationOptions(desc);
  Options::addOutputOptions(desc,OutputFormat::Root);

  auto vm = Options::parse(desc, argc, argv);
  if (vm.empty()) {
    return EXIT_FAILURE;
  }

  Sequencer sequencer(Options::readSequencerConfig(vm));

  // Read some standard options
  auto logLevel = Options::readLogLevel(vm);
  auto inputDir = vm["input-dir"].as<std::string>();
  auto outputDir = ensureWritableDirectory(vm["output-dir"].as<std::string>());
  
    // Read hits collection
    auto hitReader = Options::readCsvHitReaderConfig_athenaDataCsv(vm);
    hitReader.outputHitsPID = "hits_PID";
    hitReader.outputPIDpt = "PIDpt";
    hitReader.outputPIDbarcode = "PIDbarcode";
    hitReader.outputPDGIdpid = "PIDpdg";
    hitReader.outputHitIdHits = "Hits";
    sequencer.addReader(
    std::make_shared<CsvHitReader_athenaDataCsv>(hitReader, logLevel));
    
    //GraphCreator
    auto inputModuleMap = vm["input-module-map"].template as<std::string>();
    auto minPt = vm["min-pt-cut"].as<float>();
    auto minNHits = vm["min-nhits"].as<long unsigned int>();
    auto outputRootName = vm["output-root-name"].template as<std::string>();
    auto cutPdgId = vm["only-this-pdgID"].template as<int>();
    
    auto minEventId = vm["minEventId"].template as<int>();
    auto maxEventId = vm["maxEventId"].template as<int>();
    // Build graphs
    
    EfficiencyMMTriplet::Config EfficiencyMMTripletConfig;
    EfficiencyMMTripletConfig.inputDir = inputDir;
    EfficiencyMMTripletConfig.outputDir = outputDir;
    EfficiencyMMTripletConfig.inputModuleMap = inputModuleMap;
    EfficiencyMMTripletConfig.minNHits = minNHits;
    EfficiencyMMTripletConfig.minPt = minPt;
    EfficiencyMMTripletConfig.minEventId = minEventId;
    EfficiencyMMTripletConfig.maxEventId = maxEventId;
    EfficiencyMMTripletConfig.outputRootName = outputRootName;
    EfficiencyMMTripletConfig.cutPdgId = cutPdgId;
    sequencer.addWriter(
        std::make_shared<EfficiencyMMTriplet>(EfficiencyMMTripletConfig, logLevel));
    
  
  return sequencer.run();
}
