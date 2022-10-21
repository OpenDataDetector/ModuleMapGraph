// This file is part of the Acts project.
//
// Copyright (C) 2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/Csv/HitReader.hpp"
#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp" 
#include <dfe/dfe_io_dsv.hpp>
#include "CsvOutputData_athena.hpp"


ActsExamples::HitReader::HitReader(const ActsExamples::HitReader::Config& cfg,Acts::Logging::Level lvl)
    : m_cfg(cfg),
    m_eventsRange(determineEventFilesRange(cfg.inputDir, "truth.csv")),
    m_logger(Acts::getDefaultLogger("HitReader", lvl)) 
{
}

std::string ActsExamples::HitReader::HitReader::name() const {
    return "HitReader";
}

std::pair<size_t, size_t> ActsExamples::HitReader::availableEvents() const {
    return m_eventsRange;
}

namespace {

    template <typename Data> inline std::vector<Data>* readEverything(
        const std::string& inputDir, const std::string& filename,
        const std::vector<std::string>& optionalColumns, size_t event) 
    {
        std::string path = ActsExamples::perEventFilepath(inputDir, filename, event);
        dfe::NamedTupleCsvReader<Data> reader(path, optionalColumns);
        std::vector<Data>* everything  = new std::vector<Data>();
        Data one;
        while (reader.read(one)) {
            everything->push_back(one);
        }
        return everything;
    }
}  // namespace

ActsExamples::ProcessCode ActsExamples::HitReader::read(
    const ActsExamples::AlgorithmContext& ctx) 
{

    auto hitData = readEverything<ActsExamples::HitDataAthena>(m_cfg.inputDir, "truth.csv", {}, ctx.eventNumber);
    std::vector <struct HitCollection> vector_hitsCollection;
  
    
    for (auto hit = hitData->begin() ; hit != hitData->end(); hit++) {
        HitCollection hitInfo;
        
        hitInfo.x=hit->x * Acts::UnitConstants::mm;
        hitInfo.y=hit->y * Acts::UnitConstants::mm;
        hitInfo.z=hit->z * Acts::UnitConstants::mm;
        hitInfo.hit_id=hit->hit_id;
        hitInfo.particle_id=hit->particle_id;

        //create a geo ID like
        std::string hardware;
        if (hit->hardware == "PIXEL") {
            hardware="1";
        } 
        else if (hit->hardware == "STRIP"){
            hardware="2";
        }
        
        int B_or_E = hit->barrel_endcap;
        if (hit->barrel_endcap == -2) B_or_E = 3; //not to worry about signed

        int layer_disk = hit->layer_disk;
        if (hit->layer_disk<0) layer_disk = std::abs(layer_disk)+100;

        int eta_module = hit->eta_module;
        if (hit->eta_module<0) eta_module = std::abs(eta_module)+100;

        int phi_module = hit->phi_module;
        if (hit->phi_module<0) phi_module = std::abs(phi_module)+100;

        std::string geoId_Athena = hardware + std::to_string(B_or_E) + std::to_string(layer_disk) + std::to_string(eta_module) + std::to_string(phi_module);
        hitInfo.athena_moduleId = std::stoi(geoId_Athena);
        
        vector_hitsCollection.push_back(hitInfo);
    }
    
    
    // Write the data to the EventStore
    ctx.eventStore.add(m_cfg.HitsCollection, std::move(vector_hitsCollection));

    return ActsExamples::ProcessCode::SUCCESS;
}
