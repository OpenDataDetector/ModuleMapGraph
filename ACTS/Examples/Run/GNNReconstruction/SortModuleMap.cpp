// This file is part of the Acts project.
//
// Copyright (C) 2019 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include <memory>

#include "ActsExamples/Options/CommonOptions.hpp"
#include "ActsExamples/Utilities/Options.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"
#include "ActsExamples/Io/GraphCreator/ModuleMapTriplet.hpp"


//using namespace Acts::UnitLiterals;
using namespace ActsExamples;

int main(int argc, char* argv[]) {
  

    // setup and parse options
//    auto desc = Options::makeDefaultOptions();
//    Options::addSequencerOptions(desc);
  boost::program_options::options_description desc;
  common_options my_common_options (desc);
  my_common_options.add_sequencer_options (desc);
    // Options::addGeometryOptions(desc);
    //Options::addMaterialOptions(desc);
    my_common_options.add_input_options (desc);
    Options::addGraphCreationOptions(desc);
    Options::addOutputOptions(desc,OutputFormat::Root);

    //detector.addOptions(desc);

    auto vm = Options::parse(desc, argc, argv);
    if (vm.empty()) {
        return EXIT_FAILURE;
    }

    // Read some standard options
    auto logLevel = Options::readLogLevel(vm);
    auto outputDir = ensureWritableDirectory(vm["output-dir"].as<std::string>());

    auto inputModuleMap = vm["input-module-map"].template as<std::string>();

    TFile* m_mmFile = TFile::Open(inputModuleMap.c_str(),"READ");

    if( !m_mmFile ) throw std::invalid_argument("Cannot open file "+inputModuleMap);

    ActsExamples::ModuleMapTriplet* m_modMap = nullptr;
    m_modMap = (ActsExamples::ModuleMapTriplet*) m_mmFile->Get("ModuleMap");

    if( !m_modMap ) throw std::runtime_error("Cannot retrieve ModuleMap from "+inputModuleMap);

    std::cout<<"Number of module connections in module map: "<<m_modMap->Map().size()<<std::endl;

    m_modMap->Sort(*m_modMap);
    m_mmFile->Close();

    return 0;
}