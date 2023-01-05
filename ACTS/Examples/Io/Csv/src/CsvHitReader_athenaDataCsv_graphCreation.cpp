// This file is part of the Acts project.
//
// Copyright (C) 2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv_graphCreation.hpp"
#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include <map>
#include <boost/bimap.hpp>
#include <dfe/dfe_io_dsv.hpp>
#include "CsvOutputData_athena.hpp"
#include <boost/unordered_map.hpp>

//#include "ActsExamples/EventData/SimParticle.hpp"

ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::CsvHitReader_athenaDataCsv_graphCreation(
    const ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Config& cfg,
    Acts::Logging::Level lvl)
    : m_cfg(cfg),
      // TODO check that all files (hits,cells,truth) exists
      m_eventsRange (determineEventFilesRange(cfg.inputDir, "truth.csv")),
      m_logger(Acts::getDefaultLogger("CsvHitReader_athenaDataCsv_graphCreation", lvl)) {
    std::cout << "call CsvHitReader_athenaDataCsv_graphCreation constructor" << std::endl;
}

std::string ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::CsvHitReader_athenaDataCsv_graphCreation::name()
    const {
  return "CsvHitReader_athenaDataCsv_graphCreation";
}

std::pair<size_t, size_t> ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::availableEvents()
    const {
  return m_eventsRange;
}

namespace {
    
    struct CompareParticleId {
    // support transparent comparision between identifiers and full objects
    using is_transparent = void;
    template <typename T>
    constexpr bool operator()(const T& left, const T& right) const {
        return left.particle_id < right.particle_id;
    }
    template <typename T>
    constexpr bool operator()(int long left_pid, const T& right) const {
        return left_pid < right.particle_id;
    }
    template <typename T>
    constexpr bool operator()(const T& left, int long right_pid) const {
        //std::cout<<right_pid<<std::endl;
        return left.particle_id < right_pid;
    }
    };

    template <typename Data>
    inline std::vector<Data> readEverything(
        const std::string& inputDir, const std::string& filename,
        const std::vector<std::string>& optionalColumns, size_t event) {
        std::string path = ActsExamples::perEventFilepath(inputDir, filename, event);
        dfe::NamedTupleCsvReader<Data> reader(path, optionalColumns);

        std::vector<Data> everything;
        Data one;
        while (reader.read(one)) {
            everything.push_back(one);
        }
        return everything;
    }

    std::vector<ActsExamples::HitDataAthena> readHits(const std::string& inputDir, size_t event) {
        auto hits = readEverything<ActsExamples::HitDataAthena>(inputDir, "truth.csv", {}, event);
        return hits;
    }

    std::vector<ActsExamples::ParticleDataAthena> readParticle(const std::string& inputDir, size_t event) {
        auto particle = readEverything<ActsExamples::ParticleDataAthena>(inputDir, "particles.csv", {}, event);
        return particle;
    }

}  // namespace

ActsExamples::ProcessCode ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::read(
    const ActsExamples::AlgorithmContext& ctx) {
  // hit_id in the files is not required to be neither continuous nor
  // monotonic. internally, we want continous indices within [0,#hits)
  // to simplify data handling. to be able to perform this mapping we first
  // read all data into memory before converting to the internal event data
  // types.
    
  auto hitData = readHits(m_cfg.inputDir, ctx.eventNumber);
  auto particleData = readParticle(m_cfg.inputDir, ctx.eventNumber);

  typedef std::multimap<int long ,struct Hitinformation> map_geoHits;
  map_geoHits geoHits;
  Hitinformation hitInfo;


    //for the true graph, we need to connect the right pair of hits
    typedef std::multimap<int long,std::vector<struct Hitinformation>> map_PID_hits;
    map_PID_hits map_PIDHits;
    

    //sort hitData on particle_id to be able to use makerange
    auto hitData_sorted = hitData;
    std::sort( hitData_sorted.begin( ), hitData_sorted.end( ),
      []( ActsExamples::HitDataAthena& a, ActsExamples::HitDataAthena& b ){
      return a.particle_id < b.particle_id ;
    });

    std::vector<struct Hitinformation> v_hits;
    for (const ParticleDataAthena& p: particleData){
        auto HitRange = makeRange(std::equal_range(hitData_sorted.begin(), hitData_sorted.end(),
                                        p.particle_id, CompareParticleId{}));
        for (const HitDataAthena& hit : HitRange) {
            if (hit.particle_id == p.particle_id){
                hitInfo.x=hit.x * Acts::UnitConstants::mm;
                hitInfo.y=hit.y * Acts::UnitConstants::mm;
                hitInfo.z=hit.z * Acts::UnitConstants::mm;
                hitInfo.vx = p.vx  * Acts::UnitConstants::mm;
                hitInfo.vy = p.vy  * Acts::UnitConstants::mm;
                hitInfo.vz = p.vz  * Acts::UnitConstants::mm;
                hitInfo.x_v = hitInfo.x - hitInfo.vx;
                hitInfo.y_v = hitInfo.y - hitInfo.vy;
                hitInfo.z_v = hitInfo.z - hitInfo.vz;
                hitInfo.hit_id = hit.hit_id;
                hitInfo.pt_particle=p.pt/1000 * Acts::UnitConstants::GeV; 
                hitInfo.eta_particle=p.eta;
                hitInfo.vx_particle=p.vx;
                hitInfo.vy_particle=p.vy;
                hitInfo.barcode=p.barcode;
                hitInfo.subevent=p.subevent;
                hitInfo.particle_id=p.particle_id;
                hitInfo.athena_moduleId = hit.ID;
                hitInfo.particle_pdgId = p.pdgId;
                v_hits.push_back(hitInfo);
            }
        }
    
    //Split cluster management
    //=================================
    //it happens that two hits (or even more) belonging to the same particle are on the same module (i.e split clusters)
    // in that case, as the module map connect a module to another one, one of the hit is removed (the second)
    if (v_hits.size()>1){
        //sort the hits so that hit belonging to the same module are next to each other in the vector
        std::sort( v_hits.begin( ), v_hits.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation & b ){
            return a.athena_moduleId < b.athena_moduleId;
        } );

        //Not a clean way to do so
        //Keep only one hit if there is a split cluster: the one further away
        std::vector<size_t> m_iterator_to_delete;
        for (size_t i=0; i< v_hits.size()-1 ;i++){
            if (v_hits[i].athena_moduleId == v_hits[i+1].athena_moduleId && i< v_hits.size() -1){
                if (std::sqrt(v_hits[i].x_v*v_hits[i].x_v+v_hits[i].y_v*v_hits[i].y_v+v_hits[i].z_v*v_hits[i].z_v) > std::sqrt(v_hits[i+1].x_v*v_hits[i+1].x_v+v_hits[i+1].y_v*v_hits[i+1].y_v+v_hits[i+1].z_v*v_hits[i+1].z_v)){
                    m_iterator_to_delete.push_back(i+1);
                }else{
                    m_iterator_to_delete.push_back(i);
                }
            }
        }
        int offset =0;
        for (auto& it: m_iterator_to_delete){
            v_hits.erase(v_hits.begin()+it-offset);
            offset++;
        }
        m_iterator_to_delete.clear();
        //sort the remaining hits
        std::sort( v_hits.begin( ), v_hits.end( ),
        []( ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation& a, ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation & b ){
        return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
        } );

    }
    map_PIDHits.insert(std::pair<int long,std::vector<ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation>>(p.particle_id,v_hits));
    v_hits.clear();
    }
    //end for

    //sort particleData on particle_id to be able to use makerange
    auto particleData_sorted = particleData;
    std::sort( particleData_sorted.begin( ), particleData_sorted.end( ),
      []( ActsExamples::ParticleDataAthena& a, ActsExamples::ParticleDataAthena& b ){
      return a.particle_id < b.particle_id ;
    });
  
  for (const HitDataAthena& hit : hitData) {
    hitInfo.x=hit.x * Acts::UnitConstants::mm;
    hitInfo.y=hit.y * Acts::UnitConstants::mm;
    hitInfo.z=hit.z * Acts::UnitConstants::mm;
    hitInfo.y=hit.y * Acts::UnitConstants::mm;
    hitInfo.hit_id=hit.hit_id;
    hitInfo.particle_id=hit.particle_id;
    hitInfo.athena_moduleId = hit.ID;
    hitInfo.hardware = hit.hardware;
    hitInfo.barrel_or_endcap = hit.barrel_endcap;
    
    auto particleRange = makeRange(std::equal_range(particleData_sorted.begin(), particleData_sorted.end(),
                                        hitInfo.particle_id, CompareParticleId{}));
    if (particleRange.size()>0) {
        for (const auto& p : particleRange) {
            hitInfo.vx = p.vx  * Acts::UnitConstants::mm;
            hitInfo.vy = p.vy  * Acts::UnitConstants::mm;
            hitInfo.vz = p.vz  * Acts::UnitConstants::mm;
            hitInfo.pt_particle=p.pt/1000 * Acts::UnitConstants::GeV; 
            hitInfo.eta_particle=p.eta;  
            hitInfo.barcode = p.barcode;
            hitInfo.subevent = p.subevent;
            hitInfo.particle_pdgId = p.pdgId;
        }
    }else{
        hitInfo.pt_particle=-1.;
    }
    hitInfo.x_v = hitInfo.x - hitInfo.vx;
    hitInfo.y_v = hitInfo.y - hitInfo.vy;
    hitInfo.z_v = hitInfo.z - hitInfo.vz;
    

   geoHits.insert(std::pair<unsigned int long,ActsExamples::CsvHitReader_athenaDataCsv_graphCreation::Hitinformation>(hit.ID,hitInfo));
  
  }
  // Write the data to the EventStore
  ctx.eventStore.add(m_cfg.outputgeoHits, std::move(geoHits));
  ctx.eventStore.add(m_cfg.outputPIDHits, std::move(map_PIDHits));
  


  return ActsExamples::ProcessCode::SUCCESS;
}
