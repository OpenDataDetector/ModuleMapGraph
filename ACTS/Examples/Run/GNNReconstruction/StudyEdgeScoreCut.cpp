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
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"
#include "ActsExamples/Io/GraphCreator/GraphsReader.hpp"
#include "ActsExamples/Io/GraphCreator/ClassificationCutStudy.hpp"

#include "ActsExamples/Options/CommonOptions.hpp"
#include "ActsExamples/Utilities/Options.hpp"
#include "ActsExamples/Utilities/Paths.hpp"

#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"



//using namespace Acts::UnitLiterals;
using namespace ActsExamples;

int main(int argc, char* argv[]) {
  //GenericDetector detector;

  // setup and parse options
//  auto desc = Options::makeDefaultOptions();
//  Options::addSequencerOptions(desc);
  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_sequencer_options (desc);
 // Options::addGeometryOptions(desc);
  //Options::addMaterialOptions(desc);
  Options::addInputOptions(desc);
  Options::addGraphCreationOptions(desc);
  Options::addOutputOptions(desc,OutputFormat::Root);

  //detector.addOptions(desc);

  auto vm = Options::parse(desc, argc, argv);
  if (vm.empty()) {
    return EXIT_FAILURE;
  }

  Sequencer sequencer(Options::readSequencerConfig(vm));

  // Read some standard options
  auto logLevel = Options::readLogLevel(vm);
  auto inputDir = vm["input-dir"].as<std::string>();
  auto inputGraphs = vm["input-graph"].as<std::string>();
  auto outputDir = ensureWritableDirectory(vm["output-dir"].as<std::string>());

  

    // Read graphs collection
    GraphsReader::Config GraphsReaderConfig;
    GraphsReaderConfig.inputDir = inputGraphs;
    GraphsReaderConfig.outputDir = outputDir;
    GraphsReaderConfig.inputGraphs = "predictedGraphs";
    sequencer.addReader(
    std::make_shared<GraphsReader>(GraphsReaderConfig, logLevel));

   // Read hits collection
    auto hitReader = Options::readCsvHitReaderConfig_athenaDataCsv(vm);
    hitReader.outputHitsPID = "hits_PID";
    hitReader.outputPIDpt = "PIDpt";
    hitReader.outputPIDbarcode = "PIDbarcode";
    hitReader.outputPDGIdpid = "PIDpdg";
    hitReader.outputHitIdHits = "Hits";
    
    sequencer.addReader(
    std::make_shared<CsvHitReader_athenaDataCsv>(hitReader, logLevel));


    

    ClassificationCutStudy::Config ClassificationCutStudyConfig;
    ClassificationCutStudyConfig.inputDir = inputDir;
    ClassificationCutStudyConfig.outputDir = outputDir;
    
    sequencer.addWriter(
        std::make_shared<ClassificationCutStudy>(ClassificationCutStudyConfig, logLevel));

  return sequencer.run();
}
