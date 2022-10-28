// This file is part of the Acts project.
//
// Copyright (C) 2020 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/GraphCreationOptions.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include <string>
#include <boost/program_options.hpp>

using namespace std;

void ActsExamples::Options::addGraphCreationOptions (boost::program_options::options_description& opt)
{
  using boost::program_options::value;

  opt.add_options () ("input-graph", value<string>(), "Directory of the predicted graphs in graphML .txt format");
  opt.add_options () ("min-pt-cut", value<float>()->default_value(0.), "Min cut on the generated particles");
  opt.add_options () ("min-nhits", value<long unsigned int>()->default_value(2), "Min cut of number of hits of generated particles");
  opt.add_options () ("root-filename", value<string>(), "Name of the root file");
  opt.add_options () ("give-cut-values", value<bool>()->default_value("False"), "Give cuts values");
  opt.add_options () ("input-module-map", value<string>(), "Name of the root file");
  opt.add_options () ("output-df-name", value<string>(), "Name of the dataframe containing a module map");
  opt.add_options () ("dump-MM-in-df", value<bool>(), "Name of the dataframe containing a module map");
  opt.add_options () ("control-plot-MM", value<bool>(), "Do control plot on the Module Map");
  opt.add_options () ("study-cuts-MM", value<bool>(), "Study the Module Map cuts");
  opt.add_options () ("name-info-geometry", value<std::string>(), "Name of geometry file with Geo ID information");
  opt.add_options () ("give-true-graph", value<bool>()->default_value("False"), "Give true graph");
  opt.add_options () ("save-graph-on-disk", value<bool>()->default_value("False"), "Save graph on disk");
  opt.add_options () ("MapOrGraph", value<string>()->default_value("ModuleMap"), "Choose which script to run");
  opt.add_options () ("output-root-name", value<string>()->default_value("efficiency.root"), "Name of the root file containing the MM efficiency");
  opt.add_options () ("input-predictedTrack-dir", value<string>(), "Name of the directory containing the predicted tracks");
  opt.add_options () ("save-modlinks-tree", value<bool>()->default_value("False"), "Save module links TTree in Module Map ouput file");
  opt.add_options () ("phi-slice", value<bool>()->default_value("False"), "Create a slice in phi");
  opt.add_options () ("cut1-phi-slice", value<float>()->default_value(0.), "Lower value of the phi cut");
  opt.add_options () ("cut2-phi-slice", value<float>()->default_value(0.), "Upper value of the phi cut");
  opt.add_options () ("eta-region", value<bool>()->default_value("False"), "Create a reduced graph by appliying an eta cut");
  opt.add_options () ("cut1-eta", value<float>()->default_value(0.), "Lower value of the eta cut");
  opt.add_options () ("cut2-eta",value<float>()->default_value(0.), "Upper value of the eta cut");
  opt.add_options () ("not-follow-electron", value<bool>()->default_value(false), "boolean, whether or not to follow electrons");
  opt.add_options () ("only-this-pdgID", value<int>()->default_value(-1), "If value != 1, only compute efficiency for this kind of pdgID particle");
  opt.add_options () ("isML", value<bool>(), "Metric Learning used to create the graphs");
  opt.add_options () ("isMM", value<bool>(), "Module Map used to create the graphs");
  opt.add_options () ("maxEventId", value<int>(), "Maximun event id to consider");
  opt.add_options () ("minEventId",value<int>(), "Minimum event id to consider");

/*
auto opt = desc.add_options();
  opt("input-graph",value<std::string>(), "Directory of the predicted graphs in graphML .txt format");
  opt("min-pt-cut",value<float>()->default_value(0.),"Min cut on the generated particles");
  opt("min-nhits",value<long unsigned int>()->default_value(2),"Min cut of number of hits of generated particles");
  opt("root-filename",value<std::string>(), "Name of the root file");
  opt("give-cut-values",value<bool>()->default_value("False"), "Give cuts values");
  opt("input-module-map",value<std::string>(), "Name of the root file");
  opt("output-df-name",value<std::string>(), "Name of the dataframe containing a module map");
  opt("dump-MM-in-df",value<bool>(), "Name of the dataframe containing a module map");
  opt("control-plot-MM",value<bool>(), "Do control plot on the Module Map");
  opt("study-cuts-MM",value<bool>(), "Study the Module Map cuts");
  opt("name-info-geometry",value<std::string>(), "Name of geometry file with Geo ID information");
  opt("give-true-graph",value<bool>()->default_value("False"), "Give true graph");
  opt("save-graph-on-disk",value<bool>()->default_value("False"), "Save graph on disk");
  opt("MapOrGraph",value<std::string>()->default_value("ModuleMap"), "Choose which script to run");
  opt("output-root-name",value<std::string>()->default_value("efficiency.root"), "Name of the root file containing the MM efficiency");
  opt("input-predictedTrack-dir",value<std::string>(), "Name of the directory containing the predicted tracks");
  opt("save-modlinks-tree",value<bool>()->default_value("False"), "Save module links TTree in Module Map ouput file");
  opt("phi-slice",value<bool>()->default_value("False"),"Create a slice in phi");
  opt("cut1-phi-slice",value<float>()->default_value(0.),"Lower value of the phi cut");
  opt("cut2-phi-slice",value<float>()->default_value(0.),"Upper value of the phi cut");
  opt("eta-region",value<bool>()->default_value("False"),"Create a reduced graph by appliying an eta cut");
  opt("cut1-eta",value<float>()->default_value(0.),"Lower value of the eta cut");
  opt("cut2-eta",value<float>()->default_value(0.),"Upper value of the eta cut");
  opt("not-follow-electron",value<bool>()->default_value(false),"boolean, whether or not to follow electrons");
  opt("only-this-pdgID",value<int>()->default_value(-1),"If value != 1, only compute efficiency for this kind of pdgID particle");
  opt("isML",value<bool>(), "Metric Learning used to create the graphs");
  opt("isMM",value<bool>(), "Module Map used to create the graphs");
  opt("maxEventId",value<int>(), "Maximun event id to consider");
  opt("minEventId",value<int>(), "Minimum event id to consider");
*/
  }

ActsExamples::ModuleMapCreatorWriter::Config
ActsExamples::Options::readModuleMapWriterConfig(
    const ActsExamples::Options::Variables& variables) {
  auto minPt = variables["min-pt-cut"].template as<float>();
  auto minNHits = variables["min-nhits"].template as<long unsigned int>();
  auto rootName = variables["root-filename"].template as<std::string>();
  auto giveCutsValues = variables["give-cut-values"].template as<bool>();
  auto savetree = variables["save-modlinks-tree"].template as<bool>();

  ModuleMapCreatorWriter::Config cfg;
  cfg.minPt = minPt;
  cfg.minNHits = minNHits;
  cfg.rootName = rootName;
  cfg.giveCutsValues = giveCutsValues;
  cfg.saveModuleLinksTree = savetree;
  return cfg;
}

ActsExamples::GraphCreatorWriter::Config
ActsExamples::Options::readGraphCreatorConfig(
    const ActsExamples::Options::Variables& variables) {
  auto inputModuleMap = variables["input-module-map"].template as<std::string>();
  auto minPt = variables["min-pt-cut"].template as<float>();
  auto minNHits = variables["min-nhits"].template as<long unsigned int>();
  auto trueGraph = variables["give-true-graph"].template as<bool>();
  auto saveGraph = variables["save-graph-on-disk"].template as<bool>();

  GraphCreatorWriter::Config cfg;
  cfg.inputModuleMap = inputModuleMap;
  cfg.trueGraph = trueGraph;
  cfg.saveGraph = saveGraph;
  cfg.minPt = minPt;
  cfg.minNHits = minNHits;
  
  return cfg;
}