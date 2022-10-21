// This file is part of the Acts project.
//
// Copyright (C) 2017-2018 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#pragma once

#include <Acts/Utilities/Logger.hpp>
#include "ActsExamples/Framework/IReader.hpp"
#include "ActsExamples/Io/Csv/CsvPredictedTrackReader.hpp"
#include <limits>
#include <TFile.h>
#include <TTree.h>
#include <TH2F.h>
#include <ActsExamples/Io/GraphCreator/BGLutils.hpp>

#include <boost/graph/graphml.hpp>   
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_utility.hpp>    
#include <boost/property_map/dynamic_property_map.hpp>
#include <boost/property_map/property_map.hpp>
#include <iostream>
#include "/sps/l2it/collard/simula+/colors.hpp"

namespace ActsExamples {

    class GraphsReader final : public IReader {
        public:

            struct Config {
                std::string inputDir;
                std::string outputDir;
                std::string inputGraphs;
                
            };

            /// Construct the module links writer.
            ///
            /// @param cfg is the configuration object
            /// @param lvl is the logging level
            GraphsReader(const Config& cfg, Acts::Logging::Level lvl);
            std::string name() const final override;
            /// Return the available events range.
            std::pair<size_t, size_t> availableEvents() const final override;
            ProcessCode read(const AlgorithmContext& context) final override;
           
            struct VertexProperty {
                int hit_id;
                float r;
                float phi;
                float z;
                float eta;
                
            };

            struct EdgeProperty { 
                float solution;
                float prediction;
                float pt;
                float mask;
                int region;
            };

            using Graph = boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, VertexProperty, EdgeProperty>;
            typedef boost::graph_traits<Graph>::vertex_descriptor vertex;
            typedef boost::graph_traits<Graph>::edge_descriptor edge;
        
        private:
            Config m_cfg;
            std::unique_ptr<const Acts::Logger> m_logger;
            std::pair<size_t, size_t> m_eventsRange;
            const Acts::Logger& logger() const { return *m_logger; }
    };
}
