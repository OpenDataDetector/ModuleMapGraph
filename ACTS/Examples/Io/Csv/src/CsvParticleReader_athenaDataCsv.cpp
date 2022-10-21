// This file is part of the Acts project.
//
// Copyright (C) 2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/Csv/CsvParticleReader_athenaDataCsv.hpp"
#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include <map>
#include <math.h> 
#include <dfe/dfe_io_dsv.hpp>
#include "CsvOutputData_athena.hpp"


ActsExamples::CsvParticleReader_athenaDataCsv::CsvParticleReader_athenaDataCsv(
const ActsExamples::CsvParticleReader_athenaDataCsv::Config& cfg,
Acts::Logging::Level lvl)
: m_cfg(cfg),
    m_eventsRange(determineEventFilesRange(cfg.inputDir, "truth.csv")),
    m_logger(Acts::getDefaultLogger("CsvParticleReader_athenaDataCsv", lvl)) {
}

std::string ActsExamples::CsvParticleReader_athenaDataCsv::CsvParticleReader_athenaDataCsv::name()
const {
    return "CsvParticleReader_athenaDataCsv";
}


std::pair<size_t, size_t> ActsExamples::CsvParticleReader_athenaDataCsv::availableEvents()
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


ActsExamples::ProcessCode ActsExamples::CsvParticleReader_athenaDataCsv::read(
const ActsExamples::AlgorithmContext& ctx) {
    // hit_id in the files is not required to be neither continuous nor
    // monotonic. internally, we want continous indices within [0,#hits)
    // to simplify data handling. to be able to perform this mapping we first
    // read all data into memory before converting to the internal event data
    // types.

    auto hitData = readHits(m_cfg.inputDir, ctx.eventNumber);
    auto particleData = readParticle(m_cfg.inputDir, ctx.eventNumber);

    typedef std::multimap<int long,struct Particles> map_PIDtoParticles;
    map_PIDtoParticles PIDpart;

    auto hitData_sorted = hitData;
    std::sort( hitData_sorted.begin( ), hitData_sorted.end( ),
        []( ActsExamples::HitDataAthena& a, ActsExamples::HitDataAthena& b ){
        return a.particle_id < b.particle_id ;
    });
    //to be able to use makeRange, it is very important to sort the hit by their particle ids

    for (const ParticleDataAthena& p : particleData) {
        Particles particle;
        particle.vx = p.vx * Acts::UnitConstants::mm;
        particle.vy = p.vy * Acts::UnitConstants::mm;
        particle.vz = p.vz * Acts::UnitConstants::mm;
        particle.pt = p.pt/1000 * Acts::UnitConstants::GeV;
        particle.eta = p.eta; 
        particle.particle_id = p.particle_id;
        particle.barcode = p.barcode;
        particle.subevent = p.subevent;

        auto HitsRange = makeRange(std::equal_range(hitData_sorted.begin(), hitData_sorted.end(),
                                                p.particle_id, CompareParticleId{}));

        //for now I only get hits ids, in the future we can get all information regarding hits
        //it happens that two hits (or even more) belonging to the same particle are on the same module (=split cluster)
        // in that case, a vector containing all hits in the same module is add to the list
        //other case: a vector of only one hit is add

        //let's sort the hits in function of the distance to the particle vertex
        std::sort( HitsRange.begin( ), HitsRange.end( ),
        [p]( ActsExamples::HitDataAthena& a, ActsExamples::HitDataAthena& b ){
            float X1 = a.x - p.vx;
            float Y1 = a.y - p.vy;
            float Z1 = a.z - p.vz;
            float X2 = b.x - p.vx;
            float Y2 = b.y - p.vy;
            float Z2 = b.z - p.vz;
            return (std::sqrt(X1*X1+Y1*Y1+Z1*Z1) < std::sqrt(X2*X2+Y2*Y2+Z2*Z2));
        } );

        if (HitsRange.size()<3) continue; //in any case 2 hits is not a track
        //std::cout<<"There are "<<HitsRange.size()<<" hits"<<std::endl;
        unsigned int long previous_geoId_Athena;
        std::vector<int> list_hits_onSameModule;
        for (auto& h : HitsRange) {
            // I give a dummy geometry id to each hits. I always use the same technics accross all code 
            //so that a hit always have the same dummy geometry id
            unsigned int long geoId_Athena = h.ID;
            if (geoId_Athena!=previous_geoId_Athena){

                previous_geoId_Athena = geoId_Athena;
                if (list_hits_onSameModule.size()>0) particle.list_hits.push_back(list_hits_onSameModule);
                list_hits_onSameModule.clear();
            }

            list_hits_onSameModule.push_back(h.hit_id);
        }
        if (list_hits_onSameModule.size()>0) particle.list_hits.push_back(list_hits_onSameModule);
        
        PIDpart.insert(std::pair<int long,ActsExamples::CsvParticleReader_athenaDataCsv::Particles>(p.particle_id,particle));

    }
    // Write the data to the EventStore
    ctx.eventStore.add(m_cfg.outputParticles, std::move(PIDpart));
    return ActsExamples::ProcessCode::SUCCESS;
}
