// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include <memory>
#include "ActsExamples/Framework/Sequencer.hpp"

#include "ActsExamples/Io/Csv/CsvHitReader.hpp"

#include "ActsExamples/Io/Csv/CsvOptionsReader.hpp"
#include "ActsExamples/Io/Csv/CsvParticleReader.hpp"
#include "ActsExamples/Io/Csv/CsvPlanarClusterReader.hpp"


//#include "ActsExamples/Io/Csv/CsvHitReader_graphCreation.hpp"

#include "ActsExamples/GenericDetector/GenericDetector.hpp"
//#include "ACTFW/DD4hepDetector/DD4hepDetector.hpp"
#include "ActsExamples/Geometry/CommonGeometry.hpp"


#include "ActsExamples/Options/CommonOptions.hpp"
#include "ActsExamples/Utilities/Options.hpp"
#include "ActsExamples/Utilities/Paths.hpp"

#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"

#include "ActsExamples/Io/GraphCreator/ModuleMapCreatorWriter.hpp"
#include "ActsExamples/Io/GraphCreator/GraphCreatorWriter.hpp"


//using namespace Acts::UnitLiterals;
using namespace ActsExamples;

int main(int argc, char* argv[]) {
  GenericDetector detector;

  // setup and parse options
  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_sequencer_options (desc);
  my_common_options.add_geometry_options (desc);
  my_common_options.add_material_options (desc);
  my_common_options.add_input_options (desc);
  Options::addGraphCreationOptions(desc);
  Options::addOutputOptions(desc,OutputFormat::Root);

  detector.addOptions(desc);

  auto vm = Options::parse(desc, argc, argv);
  if (vm.empty()) {
    return EXIT_FAILURE;
  }

  Sequencer sequencer(Options::readSequencerConfig(vm));

  // Read some standard options
  auto logLevel = Options::readLogLevel(vm);
  auto inputDir = vm["input-dir"].as<std::string>();
  auto outputDir = ensureWritableDirectory(vm["output-dir"].as<std::string>());
  auto maporgraph = vm["MapOrGraph"].as<std::string>();
 
  

  bool map = false;
  bool graph = false;
  if(maporgraph=="ModuleMap") map= true;
  if(maporgraph=="Graph") graph= true;
  if (map) {
    // Read some standard options
  auto logLevel = Options::readLogLevel(vm);
  auto inputDir = vm["input-dir"].as<std::string>();
  //auto inputReco = vm["inputReco"].as<std::string>();
  auto outputDir = ensureWritableDirectory(vm["output-dir"].as<std::string>());
  //auto rnd =
  //    std::make_shared<RandomNumbers>(Options::readRandomNumbersConfig(vm));

  // Setup detector geometry
  auto geometry = Geometry::build(vm, detector);
  auto trackingGeometry = geometry.first;
  // Add context decorators
  for (auto cdr : geometry.second) {
    sequencer.addContextDecorator(cdr);
  }
  // Setup the magnetic field
  //auto magneticField = Options::readBField(vm);

  // Read particles (initial states) and clusters from CSV files
  auto particleReader = Options::readCsvParticleReaderConfig(vm);
  particleReader.inputStem = "particles_initial";
  particleReader.outputParticles = "particles_initial";
  sequencer.addReader(
      std::make_shared<CsvParticleReader>(particleReader, logLevel));
  std::cout<<"COUCOU"<<std::endl;

  // Read hits collection
    auto hitReader = Options::readCsvHitReaderConfig(vm);
    hitReader.outputHits_vec = "hitsPID";
    hitReader.outputHits_map = "hits";
    sequencer.addReader(
    std::make_shared<CsvHitReader>(hitReader, logLevel));


    //Module Map Creator

    auto minPt = vm["min-pt-cut"].as<float>();
    auto minNHits = vm["min-nhits"].as<long unsigned int>();
    auto rootName = vm["root-filename"].as<std::string>();
    auto giveCutsValues = vm["give-cut-values"].as<bool>();
    //auto saveModuleLinksTree = vm["save-modlinks-tree"].as<bool>();
    // Module map creator script
    ModuleMapCreatorWriter::Config ModuleMapWriterConfig;
    ModuleMapWriterConfig.trackingGeometry = trackingGeometry;
    ModuleMapWriterConfig.inputDir=inputDir;
    ModuleMapWriterConfig.minPt = minPt;
    ModuleMapWriterConfig.outputDir = outputDir;
    ModuleMapWriterConfig.minNHits = minNHits;
    ModuleMapWriterConfig.rootName = rootName;
    ModuleMapWriterConfig.giveCutsValues = giveCutsValues;
    //ModuleMapWriterConfig.saveModuleLinksTree = saveModuleLinksTree;
    sequencer.addWriter(
        std::make_shared<ModuleMapCreatorWriter>(ModuleMapWriterConfig, logLevel));

  }


  if (graph) {
      /*
    // Read hits collection
    auto hitReader = Options::readCsvHitReaderConfig_graphCreation(vm);
    hitReader.outputgeoHits = "hits";
    hitReader.outputPIDHits = "Particles_hits";
    sequencer.addReader(
    std::make_shared<CsvHitReader_graphCreation>(hitReader, logLevel));

    
    //GraphCreator
    auto inputModuleMap = vm["input-module-map"].template as<std::string>();
    auto trueGraph = vm["give-true-graph"].as<bool>();
    auto saveGraph = vm["save-graph-on-disk"].as<bool>();
    auto minPt = vm["min-pt-cut"].as<float>();
    auto minNHits = vm["min-nhits"].as<long unsigned int>();
    // Build graphs

    GraphCreatorWriter::Config GraphCreatorConfig;
    GraphCreatorConfig.inputDir = inputDir;
    GraphCreatorConfig.outputDir = outputDir;
    GraphCreatorConfig.trueGraph = trueGraph;
    GraphCreatorConfig.inputModuleMap = inputModuleMap;
    GraphCreatorConfig.saveGraph = saveGraph;
    GraphCreatorConfig.minNHits = minNHits;
    GraphCreatorConfig.minPt = minPt;
    
    sequencer.addWriter(
        std::make_shared<GraphCreatorWriter>(GraphCreatorConfig, logLevel));
    */
  }


  return sequencer.run();
}
