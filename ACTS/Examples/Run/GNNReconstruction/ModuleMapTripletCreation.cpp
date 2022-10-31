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
#include "ActsExamples/Io/Csv/CsvParticleReader.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"

#include "ActsExamples/Options/CommonOptions.hpp"
#include "ActsExamples/Utilities/Options.hpp"
#include "ActsExamples/Utilities/Paths.hpp"

#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"
#include "ActsExamples/Io/GraphCreator/ModuleMapTripletCreatorWriter.hpp"



//using namespace Acts::UnitLiterals;
using namespace ActsExamples;

int main(int argc, char* argv[]) {
  //GenericDetector detector;

  // setup and parse options
  //common_options options;
  //options.add_output_options (output_format::Root);

 // boost::program_options::options_description desc = Options::makeDefaultOptions();
 // Options::addSequencerOptions(desc);
 exit(0);
  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_sequencer_options (desc);
  my_common_options.add_input_options (desc);
  Options::addGraphCreationOptions(desc);
  Options::addOutputOptions(desc,OutputFormat::Root);
 // options descriptor;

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

    //Module Map Creator
    auto minPt = vm["min-pt-cut"].as<float>();
    auto minNHits = vm["min-nhits"].as<long unsigned int>();
    auto rootName = vm["root-filename"].as<std::string>();
    auto giveCutsValues = vm["give-cut-values"].as<bool>();
    auto not_follow_electron= vm["not-follow-electron"].as<bool>();

    // Module map creator script
    ModuleMapTripletCreatorWriter::Config ModuleMapWriterConfig;
    ModuleMapWriterConfig.inputDir=inputDir;
    ModuleMapWriterConfig.minPt = minPt;
    ModuleMapWriterConfig.outputDir = outputDir;
    ModuleMapWriterConfig.minNHits = minNHits;
    ModuleMapWriterConfig.rootName = rootName;
    ModuleMapWriterConfig.giveCutsValues = giveCutsValues;
    ModuleMapWriterConfig.not_follow_electron = not_follow_electron;

    sequencer.addWriter(
        std::make_shared<ModuleMapTripletCreatorWriter>(ModuleMapWriterConfig, logLevel));

  return sequencer.run();
}
