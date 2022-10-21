// This file is part of the Acts project.
//
// Copyright (C) 2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/Csv/CsvHitReader_athenaDataCsv.hpp"
#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include <map>
#include <math.h> 
#include <dfe/dfe_io_dsv.hpp>
#include "CsvOutputData_athena.hpp"


ActsExamples::CsvHitReader_athenaDataCsv::CsvHitReader_athenaDataCsv(
    const ActsExamples::CsvHitReader_athenaDataCsv::Config& cfg,
    Acts::Logging::Level lvl)
    : m_cfg(cfg),
      m_eventsRange(determineEventFilesRange(cfg.inputDir, "truth.csv")),
      m_logger(Acts::getDefaultLogger("CsvHitReader_athenaDataCsv", lvl)) {
}

std::string ActsExamples::CsvHitReader_athenaDataCsv::CsvHitReader_athenaDataCsv::name()
    const {
  return "CsvHitReader_athenaDataCsv";
}


std::pair<size_t, size_t> ActsExamples::CsvHitReader_athenaDataCsv::availableEvents()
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

ActsExamples::ProcessCode ActsExamples::CsvHitReader_athenaDataCsv::read(
    const ActsExamples::AlgorithmContext& ctx) {
  // hit_id in the files is not required to be neither continuous nor
  // monotonic. internally, we want continous indices within [0,#hits)
  // to simplify data handling. to be able to perform this mapping we first
  // read all data into memory before converting to the internal event data
  // types.
    
  auto hitData = readHits(m_cfg.inputDir, ctx.eventNumber);
  auto particleData = readParticle(m_cfg.inputDir, ctx.eventNumber);

  typedef std::multimap<int long,struct Hitinformation> map_hitsPID;
  map_hitsPID hitsPID;
  typedef std::multimap<int,struct Hitinformation> map_hitsHID;
  map_hitsHID hitsHitId;
  Hitinformation hitInfo;
  typedef std::multimap<int long,float> map_PIDpt;
  map_PIDpt map_PID_pt;
  typedef std::multimap<int long,int long> map_PIDbarcode;
  map_PIDbarcode map_PID_barcode;
  typedef std::multimap<int long,int> map_PIDpdgId;
  map_PIDpdgId map_PID_pdg;

  
    auto particleData_sorted = particleData;
    std::sort( particleData_sorted.begin( ), particleData_sorted.end( ),
      []( ActsExamples::ParticleDataAthena& a, ActsExamples::ParticleDataAthena& b ){
      return a.particle_id < b.particle_id ;
    });


  for (const ParticleDataAthena& particle: particleData){
      map_PID_pt.insert(std::pair<int long,float>(particle.particle_id,particle.pt/1000 * Acts::UnitConstants::GeV));
      map_PID_barcode.insert(std::pair<int long,int long>(particle.particle_id,particle.barcode));
      map_PID_pdg.insert(std::pair<int long,int>(particle.particle_id,particle.pdgId));
  }
  for (const HitDataAthena& hit : hitData) {
    hitInfo.x=hit.x * Acts::UnitConstants::mm;
    hitInfo.y=hit.y * Acts::UnitConstants::mm;
    hitInfo.z=hit.z * Acts::UnitConstants::mm;
    hitInfo.r = sqrt(hit.x * hit.x + hit.y * hit.y) * Acts::UnitConstants::mm;
    hitInfo.hit_id=hit.hit_id;
    hitInfo.particle_id=hit.particle_id;
    hitInfo.hardware = hit.hardware;
    hitInfo.barrel_or_endcap = hit.barrel_endcap;
    hitInfo.particle_id_1 = hit.particle_id_1;
    hitInfo.particle_id_2 = hit.particle_id_2;
    
    auto particleRange = makeRange(std::equal_range(particleData_sorted.begin(), particleData_sorted.end(),
                                        hitInfo.particle_id, CompareParticleId{}));
    if (particleRange.size()>0) {
        for (const auto& p : particleRange) {
            hitInfo.vx = p.vx  * Acts::UnitConstants::mm;
            hitInfo.vy = p.vy  * Acts::UnitConstants::mm;
            hitInfo.vz = p.vz  * Acts::UnitConstants::mm;
            hitInfo.pt_particle=p.pt/1000 * Acts::UnitConstants::GeV;
            hitInfo.eta_particle=p.eta; 
            hitInfo.vx_particle=p.vx;
            hitInfo.vy_particle=p.vy;
            hitInfo.pdgId=p.pdgId;
            hitInfo.subevent=p.subevent;
        }
    }else{
        
        hitInfo.pt_particle=-1.;
    }
    hitInfo.x_v = hitInfo.x - hitInfo.vx;
    hitInfo.y_v = hitInfo.y - hitInfo.vy;
    hitInfo.z_v = hitInfo.z - hitInfo.vz;
    
    hitInfo.athena_moduleId = hit.ID;

   hitsPID.insert(std::pair<int long,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>(hitInfo.particle_id,hitInfo));
   hitsHitId.insert(std::pair<int,ActsExamples::CsvHitReader_athenaDataCsv::Hitinformation>(hitInfo.hit_id,hitInfo));
  }
  // Write the data to the EventStore

  ctx.eventStore.add(m_cfg.outputHitIdHits, std::move(hitsHitId));
  ctx.eventStore.add(m_cfg.outputHitsPID, std::move(hitsPID));
  ctx.eventStore.add(m_cfg.outputPIDpt, std::move(map_PID_pt));
  ctx.eventStore.add(m_cfg.outputPIDbarcode, std::move(map_PID_barcode));
  ctx.eventStore.add(m_cfg.outputPDGIdpid, std::move(map_PID_pdg));
  

  return ActsExamples::ProcessCode::SUCCESS;
}
