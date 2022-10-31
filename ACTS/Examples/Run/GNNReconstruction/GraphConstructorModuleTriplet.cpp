// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Framework/Sequencer.hpp"

#include "ActsExamples/Io/Csv/CsvOptionsReader.hpp"
#include "ActsExamples/Io/Csv/CsvParticleReader.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"

#include "ActsExamples/Options/CommonOptions.hpp"
#include "ActsExamples/Utilities/Options.hpp"
#include "ActsExamples/Utilities/Paths.hpp"

#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"
#include "ActsExamples/Io/GraphCreator/GraphCreatorWriterModuleTriplet.hpp"

// using namespace std;
//using namespace Acts::UnitLiterals;
using namespace ActsExamples;

//-------------------------------
int main (int argc, char* argv[])
//-------------------------------
{
  //GenericDetector detector;

  // setup and parse options

  boost::program_options::options_description desc;
  common_options my_common_options (desc);

  my_common_options.add_sequencer_options (desc);
  // Options::addGeometryOptions (desc);
  //Options::addMaterialOptions (desc);
  my_common_options.add_input_options (desc);
//  Options::addGraphCreationOptions (desc);
  my_common_options.add_output_options (desc, output_format::Root);
  Options::addGraphCreationOptions (desc);

  //detector.addOptions(desc);

  boost::program_options::variables_map vm = Options::parse (desc, argc, argv);
//  boost::program_options::variables_map vm = my_common_options.parse (desc, argc, argv);
  if (vm.empty()) return EXIT_FAILURE;

  cout << red << "OUPUT DIR = " << vm["output-dir"].as<string>() << reset;

  // Sequencer sequencer (Options::readSequencerConfig (vm));
  Sequencer sequencer (my_common_options.read_sequencer_config (vm));

  // Read some standard options
  auto logLevel = Options::readLogLevel (vm); /////////////////////////////// ACTS ///////////////////////////////////
  string inputDir = vm["input-dir"].as<string> ();
  string outputDir = ensureWritableDirectory(vm["output-dir"].as<string>());
  cout << "input dir: " << inputDir << endl;
  cout << "output dir: " << outputDir << endl;
  //exit(0);

  // Read hits collection
  ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Config hitReader = Options::readCsvHitReaderConfig_athenaDataCsv_graphCreation (vm);
  hitReader.outputgeoHits = "hits";
  hitReader.outputPIDHits = "Particles_hits";
  sequencer.addReader (std::make_shared<CsvHitReader_athenaDataCsv_graphCreation> (hitReader, logLevel));


    //GraphCreator
    string inputModuleMap = vm["input-module-map"].template as<std::string>();
    bool trueGraph = vm["give-true-graph"].as<bool>();
    bool saveGraph = vm["save-graph-on-disk"].as<bool>();
    float minPt = vm["min-pt-cut"].as<float>();
    long unsigned int minNHits = vm["min-nhits"].as<long unsigned int>();
    bool phiSlice = vm["phi-slice"].as<bool>();
    float phiSlice_cut1 = vm["cut1-phi-slice"].as<float>();
    float phiSlice_cut2 = vm["cut2-phi-slice"].as<float>();
    bool etaRegion = vm["eta-region"].as<bool>();
    float eta_cut1 = vm["cut1-eta"].as<float>();
    float eta_cut2 = vm["cut2-eta"].as<float>();

    // Build graphs
    GraphCreatorWriterModuleTriplet::Config GraphCreatorConfig;
    GraphCreatorConfig.inputDir = inputDir;
    cout << "input dir: " << inputDir << endl;
    GraphCreatorConfig.outputDir = outputDir;
    cout << "output dir: " << outputDir << endl;
    GraphCreatorConfig.trueGraph = trueGraph;
    cout << trueGraph << endl;
    GraphCreatorConfig.inputModuleMap = inputModuleMap;
    cout << "input module map: " << inputModuleMap << endl;
    GraphCreatorConfig.saveGraph = saveGraph;
    GraphCreatorConfig.minNHits = minNHits;
    GraphCreatorConfig.minPt = minPt;
    GraphCreatorConfig.phiSlice = phiSlice;
    GraphCreatorConfig.phiSlice_cut1 = phiSlice_cut1;
    GraphCreatorConfig.phiSlice_cut2 = phiSlice_cut2;
    GraphCreatorConfig.etaRegion = etaRegion;
    GraphCreatorConfig.eta_cut1 = eta_cut1;
    GraphCreatorConfig.eta_cut2 = eta_cut2;
   // exit(0);

  std::shared_ptr ptr = std::make_shared<GraphCreatorWriterModuleTriplet>(GraphCreatorConfig, logLevel);
//    sequencer.addWriter(std::make_shared<GraphCreatorWriterModuleTriplet>(GraphCreatorConfig, logLevel));
  sequencer.addWriter(ptr);    



  return sequencer.run();
}
