// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/GraphCreatorWriter_athenaDataCsv.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
//#include <TFile.h>
//#include <TTree.h>
//#include <TMath.h>
#include <map>
#include "Acts/Utilities/Logger.hpp"

using namespace ActsExamples;

GraphCreatorWriter_athenaDataCsv::GraphCreatorWriter_athenaDataCsv(
                const GraphCreatorWriter_athenaDataCsv::Config& cfg, Acts::Logging::Level lvl)
: m_cfg(cfg),m_logger(Acts::getDefaultLogger("GraphCreatorWriter_athenaDataCsv", lvl))
    {

    std::cout<<"#############"<<"\n"
        <<"Input options: "<<"\n"
        <<"  #module map = "<<m_cfg.inputModuleMap<<"\n"
        <<" true graph ? "<<m_cfg.trueGraph<<"\n"
        <<" save graph ? "<<m_cfg.saveGraph<<"\n"
        <<std::endl;


    if ( m_cfg.inputModuleMap.empty() ) throw std::invalid_argument("Missing Module Map");
    
    // Retrieve the module map from file
    // ---------------------------------
    m_mmFile = TFile::Open(m_cfg.inputModuleMap.c_str(),"READ");

    if( !m_mmFile ) throw std::invalid_argument("Cannot open file "+m_cfg.inputModuleMap);

    m_modMap = nullptr;
    m_modMap = (ModuleMap*) m_mmFile->Get("ModuleMap");

    if( !m_modMap ) throw std::runtime_error("Cannot retrieve ModuleMap from "+m_cfg.inputModuleMap);

    ACTS_INFO("Number of module connections in module map: "<<m_modMap->Map().size());

}

std::string GraphCreatorWriter_athenaDataCsv::name() const {  
    return "GraphCreatorWriter_athenaDataCsv";
}

ProcessCode GraphCreatorWriter_athenaDataCsv::write(const AlgorithmContext& ctx) {


    using HitsContainer = std::multimap<int long ,ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation>;
    const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits");
    using PartHitsContainer = std::multimap<int long ,std::vector<ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation>>;
    const auto& inputPartHits =ctx.eventStore.get<PartHitsContainer>("Particles_hits");

    graph G;
    graph_true G_true;
    float minPt = m_cfg.minPt;
    long unsigned int minNHits = m_cfg.minNHits;

    std::string event_id=std::to_string(ctx.eventNumber);
    //check purpose
    int true_edges_number = 0;
    //map hit-node to not add multiple time the same node
    mapB hit_to_node;

    //LOOP OVER THE MODULE PAIR
    for (auto& ModulePair : m_modMap->Map()){

        int long m1 = ModulePair.first.first;
        int long m2 = ModulePair.first.second;
        auto hits1 = makeRange(inputHits.equal_range(m1));
        auto hits2 = makeRange(inputHits.equal_range(m2));

        if ( (hits1.size()==0) || (hits2.size()==0) ) continue;

        for (auto& i : hits1) {

            float x1 = i.second.x;
            float y1 = i.second.y;
            float z1 = i.second.z;

            for (auto& ii : hits2) {

                float x2 = ii.second.x;
                float y2 = ii.second.y;
                float z2 = ii.second.z;

                //applied cuts
                float dphi = Dphi(x1,y1,x2,y2);
                if(( dphi < ModulePair.second.dphimin || dphi > ModulePair.second.dphimax)) continue;

                float deta = Deta(x1,y1,z1,x2,y2,z2);
                if(( deta < ModulePair.second.detamin || deta > ModulePair.second.detamax)) continue;

                float phi_slope = Phi_slope(x1,y1,x2,y2);
                if(( phi_slope < ModulePair.second.phiSlopemin || phi_slope > ModulePair.second.phiSlopemax)) continue;

                float z0 = Z0(x1,y1,z1,x2,y2,z2);
                if(( z0 < ModulePair.second.z0min || z0 > ModulePair.second.z0max)) continue;
                
                
                //////////////
                ////Graph creation: node
                //////////////
                //So far, I did not find a way to check if a node already exist based on the hit_id feature
                //So I had to map the node vertex id to the hit id

                vertex v1;
                auto hit1_in_graph = hit_to_node.find(i.second.hit_id);
                if (hit1_in_graph == hit_to_node.end()){
                    v1 = add_node(x1,y1,z1,i.second.hit_id,G);
                    add_nodeTrueGraph(v1, x1, y1, z1, i.second.hit_id, G_true);
                    hit_to_node.insert(std::pair<uint64_t,vertex>(i.second.hit_id,v1));
                }else{
                    v1 = hit1_in_graph->second;
                }

                vertex v2;
                auto hit2_in_graph = hit_to_node.find(ii.second.hit_id);
                if (hit2_in_graph == hit_to_node.end()){
                    v2 = add_node(x2,y2,z2,ii.second.hit_id,G);  
                    add_nodeTrueGraph(v2, x2, y2, z2, ii.second.hit_id, G_true);
                    hit_to_node.insert(std::pair<uint64_t,vertex>(ii.second.hit_id,v2));
                }else{
                    v2 = hit2_in_graph->second;
                }

                //////////////
                ////Graph creation: edge
                //////////////
                // create an edge if it does not already exist
                float dr = Dr(x1,x2,y1,y2);
                float dz = Dz(z1,z2);

                if (!boost::edge(v1, v2, G).second) add_edge( v1, v2, G, deta, dphi, dr, dz );

                if (! m_cfg.trueGraph) continue;
                
                auto v_hits = makeRange(inputPartHits.equal_range(i.second.particle_id));

                if (!boost::edge(v1, v2, G_true).second){
                    true_edges_number = add_TrueEdge(v1, v2, true_edges_number, G_true, minPt, minNHits, 
                                                        i.second, ii.second, v_hits);
                }else{ //the edge exist already. As there are shared hits, let's check if the edge is a true one
                    true_edges_number = ModifyTrueFlag(v1, v2, true_edges_number, G_true, minPt, minNHits, 
                                                        i.second, ii.second, v_hits);
                }

                if (i.second.hit_id == 833 && ii.second.hit_id == 1875){
                    std::cout<<i.second.athena_moduleId<<" -> "<<ii.second.athena_moduleId<<std::endl;
                    std::cout<<i.second.particle_id<<" "<<ii.second.particle_id<<std::endl;
                    std::cout<<G_true[boost::edge(v1, v2, G_true).first].is_segment_true<<std::endl;
                }
                
            } // end loop on m2          
        } // end loop on m1

    } // end loop over module pair
    
    std::cout<<ctx.eventNumber<<" "<<"There are "<<boost::num_edges(G)<<" edges"<<std::endl;
    std::cout<<ctx.eventNumber<<" "<<"There are "<<true_edges_number<<" true edges"<<std::endl;
    std::cout<<ctx.eventNumber<<" "<<"There are "<<boost::num_vertices(G)<<" nodes"<<std::endl;

    if (m_cfg.saveGraph){

        std::string evtid=std::to_string(ctx.eventNumber);
        std::string outputDir = m_cfg.outputDir;
        
        write_graph(G, evtid, outputDir);

        if (m_cfg.trueGraph) {
            write_TrueGraph(G_true, evtid, outputDir);
        }
    }   

    return ProcessCode::SUCCESS;
}

ProcessCode GraphCreatorWriter_athenaDataCsv::endRun() {
    return ProcessCode::SUCCESS;
}
