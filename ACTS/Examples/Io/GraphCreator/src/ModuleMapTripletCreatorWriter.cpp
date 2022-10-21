// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/GraphCreator/ModuleMapTripletCreatorWriter.hpp"
#include "ActsExamples/Io/GraphCreator/EdgeFeatureUtil.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/EventData/Index.hpp"
#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"
#include <Acts/Geometry/TrackingVolume.hpp>
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "Acts/Utilities/Logger.hpp"
#include <boost/bimap.hpp>
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <limits>

using namespace ActsExamples;

ModuleMapTripletCreatorWriter::ModuleMapTripletCreatorWriter(
    const ModuleMapTripletCreatorWriter::Config& cfg, Acts::Logging::Level lvl)
    : m_cfg(cfg),
    //m_world(nullptr),
    m_logger(Acts::getDefaultLogger("ModuleMapTripletCreatorWriter", lvl))
{
    std::cout<<"#############"<<"\n"
    <<"Input options: "<<"\n"
    <<"  #cut on pt = "<<m_cfg.minPt<<"\n"
    <<"  #cut on nhits = "<<m_cfg.minNHits<<"\n"
    <<" with cuts ? "<<m_cfg.giveCutsValues<<"\n"
    <<std::endl;
}

ModuleMapTripletCreatorWriter::~ModuleMapTripletCreatorWriter(){
}

std::string ModuleMapTripletCreatorWriter::name() const {
    return "ModuleMapTripletCreatorWriter";
}

ProcessCode ModuleMapTripletCreatorWriter::write(const AlgorithmContext& ctx) {

    using HitsContainer = std::multimap<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>;
    const auto& inputHits =ctx.eventStore.get<HitsContainer>("hits_PID");
    using PIDsContainer = std::multimap<int long,float>;
    const auto& inputParticles =ctx.eventStore.get<PIDsContainer>("PIDpt");
    using PIDsBarContainer = std::multimap<int long,int long>;
    const auto& inputParticleBarcode =ctx.eventStore.get<PIDsBarContainer>("PIDbarcode");
    using PIDspdgIdContainer = std::multimap<int long,int>;
    const auto& inputParticlepdg =ctx.eventStore.get<PIDspdgIdContainer>("PIDpdg");


    //=================================
    // Loop over all particles
    //=================================
    for (auto& particle : inputParticles) {

        // cut on pt
        //=================================
        //if (particle.second<m_cfg.minPt) continue;
        m_pt = particle.second;
        
        // cut on barcode (ignore secondaries)
        //=================================
        auto barcode = makeRange(inputParticleBarcode.equal_range(particle.first));
        int long p_barcode=0;
        for(auto& b: barcode) p_barcode = b.second;

        //if (p_barcode > 200000) continue;
        m_barcode = p_barcode;

        // Do we want to follow electron ?
        //=================================
        int long pdg =-1;
       if (m_cfg.not_follow_electron){
            auto pdgId = makeRange(inputParticlepdg.equal_range(particle.first));
            
            for(auto& id: pdgId) pdg = id.second;
            //if (std::abs(pdg)==11) continue;
        }


        // Preselection on number of hits (at least 2 hits)
        //=================================
        auto hits = makeRange(inputHits.equal_range(particle.first));
        if (hits.size() <2) continue; //remove particles leaving only one hit here (or no hit)
        m_nHits = hits.size();
       

        //Split cluster management
        //=================================
        //it happens that two hits (or even more) belonging to the same particle are on the same module (i.e split clusters)
        // in that case, as the module map connect a module to another one, one of the hit is removed (the second)

        //sort the hits so that hit belonging to the same module are next to each other in the vector
        std::vector<ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation> vect_hits;
        for (auto& i : hits) vect_hits.push_back(i.second);


        // kill marginal particles
        //if (std::abs(vect_hits[0].eta_particle)>4) continue;
        //if ( std::sqrt(vect_hits[0].vx*vect_hits[0].vx + vect_hits[0].vy*vect_hits[0].vy) > 260) continue; // 260 mm

        //sort by module id to remove split SPs
        std::sort( vect_hits.begin( ), vect_hits.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
            return a.athena_moduleId < b.athena_moduleId;
        } );

        //Not a clean way to do so
        //Keep only one hit if there is a split cluster: the one further away
        std::vector<size_t> m_iterator_to_delete;
        for (size_t i=0; i< vect_hits.size()-1 ;i++){
            if (vect_hits[i].athena_moduleId == vect_hits[i+1].athena_moduleId && i< vect_hits.size() -1){
                if (std::sqrt(vect_hits[i].x_v*vect_hits[i].x_v+vect_hits[i].y_v*vect_hits[i].y_v+vect_hits[i].z_v*vect_hits[i].z_v) > std::sqrt(vect_hits[i+1].x_v*vect_hits[i+1].x_v+vect_hits[i+1].y_v*vect_hits[i+1].y_v+vect_hits[i+1].z_v*vect_hits[i+1].z_v)){
                    m_iterator_to_delete.push_back(i+1);
                }else{
                    m_iterator_to_delete.push_back(i);
                }
            }
        }
        int offset =0;
        for (auto& it: m_iterator_to_delete){
            vect_hits.erase(vect_hits.begin()+it-offset);
            offset++;
        }
        m_iterator_to_delete.clear();

        //=================================
        //cut on number of hits
        if (vect_hits.size()<m_cfg.minNHits) continue;

        //=================================
        //sort hit
        std::sort( vect_hits.begin( ), vect_hits.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation & b ){
            return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
        } );
        
        //=================================
        // Module Map creation
        std::vector<int long> ModuleTriplet;
            

        

        for (size_t hi=1; hi<vect_hits.size()-1; hi++){
            size_t i1= hi-1 ;
            size_t i2= hi   ;
            size_t i3= hi+1 ;


            int long module1=vect_hits[i1].athena_moduleId;
            int long module2=vect_hits[i2].athena_moduleId;
            int long module3=vect_hits[i3].athena_moduleId;

            float r1 = R(vect_hits[i1].x , vect_hits[i1].y);
            float r2 = R(vect_hits[i2].x , vect_hits[i2].y);
            float r3 = R(vect_hits[i3].x , vect_hits[i3].y);
            
            
            float x1 = vect_hits[i1].x;
            float y1 = vect_hits[i1].y;
            float z1 = vect_hits[i1].z;
            float x2 = vect_hits[i2].x;
            float y2 = vect_hits[i2].y;
            float z2 = vect_hits[i2].z;
            float x3 = vect_hits[i3].x;
            float y3 = vect_hits[i3].y;
            float z3 = vect_hits[i3].z;

            double deta_12 = Deta(x1,y1,z1,x2,y2,z2);
            double dphi_12 = Dphi(x1,y1,x2,y2);
            double phi_slope_12 = Phi_slope(x1,y1,x2,y2);
            double z0_12 = Z0(x1,y1,z1,x2,y2,z2);

            double deta_23 = Deta(x2,y2,z2,x3,y3,z3);
            double dphi_23 = Dphi(x2,y2,x3,y3);
            double phi_slope_23 = Phi_slope(x2,y2,x3,y3);
            double z0_23 = Z0(x2,y2,z2,x3,y3,z3);

            double diff_dzdr = DiffDzDr(x1, x2, x3, y1, y2, y3, z1, z2, z3);
            double diff_dydx = DiffDyDx(x1, x2, x3, y1, y2, y3);
            
            if(!m_modMap.AddTripletOccurence(module1, module2, module3, 
                                                z0_12, dphi_12, phi_slope_12, deta_12,
                                                z0_23, dphi_23, phi_slope_23, deta_23,
                                                diff_dzdr, diff_dydx,
                                                ctx.eventNumber, particle.first, vect_hits[0].subevent, m_barcode,
                                    vect_hits.size(), pdg, vect_hits[0].eta_particle, 0, particle.second,
                                    vect_hits[0].vx, vect_hits[0].vy, vect_hits[0].vz)){
                                                    
              return ProcessCode::ABORT;
            }
            
        }
        vect_hits.clear();
    }

    return ProcessCode::SUCCESS;
}


ProcessCode ModuleMapTripletCreatorWriter::endRun() 
{

    ACTS_INFO("#module connections : "<<m_modMap.Map().size());
    m_modMap.writeTTree(m_cfg.outputDir, m_cfg.rootName);

    auto inputTEST = joinPaths(m_cfg.outputDir, m_cfg.rootName);
    m_modMap.readTTree(inputTEST);

    return ProcessCode::SUCCESS;
}
