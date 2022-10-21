// This file is part of the Acts project.
//
// Copyright (C) 2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/GraphsReader.hpp"
#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include <map>
#include <math.h> 


ActsExamples::GraphsReader::GraphsReader(
const ActsExamples::GraphsReader::Config& cfg,
Acts::Logging::Level lvl)
: m_cfg(cfg),
 m_eventsRange(determineEventFilesRange(cfg.inputDir, "graph.txt")),
    m_logger(Acts::getDefaultLogger("GraphsReader", lvl)) {
}

std::string ActsExamples::GraphsReader::GraphsReader::name()
const {
    return "GraphsReader";
}

std::pair<size_t, size_t> ActsExamples::GraphsReader::availableEvents() const {
    return m_eventsRange;
}


ActsExamples::GraphsReader::Graph ReadGraph(std::istream& is) {
  ActsExamples::GraphsReader::Graph graph;
  boost::dynamic_properties dp(boost::ignore_other_properties);
  dp.property("hit_id", boost::get(&ActsExamples::GraphsReader::VertexProperty::hit_id, graph));
  dp.property("r", boost::get(&ActsExamples::GraphsReader::VertexProperty::r, graph));
  dp.property("phi", boost::get(&ActsExamples::GraphsReader::VertexProperty::phi, graph));
  dp.property("z", boost::get(&ActsExamples::GraphsReader::VertexProperty::z, graph));
  dp.property("eta", boost::get(&ActsExamples::GraphsReader::VertexProperty::eta, graph));

  dp.property("prediction", boost::get(&ActsExamples::GraphsReader::EdgeProperty::prediction, graph));
  dp.property("solution", boost::get(&ActsExamples::GraphsReader::EdgeProperty::solution, graph));
  dp.property("pt", boost::get(&ActsExamples::GraphsReader::EdgeProperty::pt, graph));
  dp.property("mask", boost::get(&ActsExamples::GraphsReader::EdgeProperty::mask, graph));
  //dp.property("region", boost::get(&ActsExamples::GraphsReader::EdgeProperty::region, graph));
    
  mutate_graph_impl_yed<ActsExamples::GraphsReader::Graph> mg(graph, dp);
  boost::read_graphml(is, mg, 0);
  return graph;
}


ActsExamples::ProcessCode ActsExamples::GraphsReader::read(
const ActsExamples::AlgorithmContext& ctx) {
    

    std::string filename="/event00000000"+std::to_string(ctx.eventNumber)+"-graph.txt";
    cout << red << filename << reset;
    auto path_graphs = joinPaths(m_cfg.inputDir, filename);
    std::cout<< red << path_graphs<<std::endl;
    std::fstream InGraph(path_graphs,std::ios::in); 

    ActsExamples::GraphsReader::Graph g = ReadGraph(InGraph);
    
    typedef std::multimap<int,ActsExamples::GraphsReader::Graph> map_to_store;
    map_to_store store;
    // Write the data to the EventStore
    store.insert(std::pair<int,ActsExamples::GraphsReader::Graph>(ctx.eventNumber,g));
    ctx.eventStore.add(m_cfg.inputGraphs, std::move(store));
    return ActsExamples::ProcessCode::SUCCESS;
}
