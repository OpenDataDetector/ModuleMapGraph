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
  
    //===========OPTIONS==========
    // setup and parse options
    //auto desc = Options::makeDefaultOptions();
    //Options::addSequencerOptions(desc);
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

    // Read options
    auto logLevel = Options::readLogLevel(vm);
    auto outputDir = ensureWritableDirectory(vm["output-dir"].as<std::string>());
    auto inputModuleMap = vm["input-module-map"].template as<std::string>();
    auto outputName = vm["output-df-name"].template as<std::string>();
    auto dumpDF = vm["dump-MM-in-df"].template as<bool>();
    auto controlPlot = vm["control-plot-MM"].template as<bool>();
    auto nameGeoInfo = vm["name-info-geometry"].template as<std::string>();
    auto studyCuts = vm["study-cuts-MM"].template as<bool>();


    //===========Read MM==========
   
    ActsExamples::ModuleMapTriplet m_modMap;
    m_modMap.readTTree(inputModuleMap.c_str());

    if( !m_modMap.Map().size()) throw std::runtime_error("Cannot retrieve ModuleMap from "+inputModuleMap);

    std::cout<<"Number of module connections in module map: "<<m_modMap.Map().size()<<std::endl;
    

    //===========Dump to DataFrame==========
    if (dumpDF){
        m_modMap.to_pandasDataframe(outputDir,outputName);
        std::cout<<"Module map dumped into pandas dataframe format"<<std::endl;
    }

    //=======Study Module Map=======
    if (studyCuts){
        std::cout<<"Study cuts on the Module Map..."<<std::endl;
         m_modMap.study(outputDir,nameGeoInfo);
         std::cout<<"Done :)"<<std::endl;
    }
    
    return 0;
}