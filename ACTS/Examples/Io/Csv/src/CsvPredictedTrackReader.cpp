// This file is part of the Acts project.
//
// Copyright (C) 2021 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#include "ActsExamples/Io/Csv/CsvPredictedTrackReader.hpp"
#include "Acts/Definitions/Units.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include <map>
#include <math.h> 
#include <dfe/dfe_io_dsv.hpp>
#include "CsvOutputData_athena.hpp"


ActsExamples::CsvPredictedTrackReader::CsvPredictedTrackReader(
const ActsExamples::CsvPredictedTrackReader::Config& cfg,
Acts::Logging::Level lvl)
: m_cfg(cfg),
    m_eventsRange(determineEventFilesRange(cfg.inputDir, "truth.csv")),
    m_logger(Acts::getDefaultLogger("CsvPredictedTrackReader", lvl)) {
}

std::string ActsExamples::CsvPredictedTrackReader::CsvPredictedTrackReader::name()
const {
    return "CsvPredictedTrackReader";
}


std::pair<size_t, size_t> ActsExamples::CsvPredictedTrackReader::availableEvents()
const {
    return m_eventsRange;
}

namespace {

    struct CompareHitId {
        // support transparent comparision between identifiers and full objects
        using is_transparent = void;
        template <typename T>
        constexpr bool operator()(const T& left, const T& right) const {
            return left.hit_id < right.hit_id;
        }
        template <typename T>
        constexpr bool operator()(const uint64_t left_id, const T& right) const {
            return left_id < right.hit_id;
        }
        template <typename T>
        constexpr bool operator()(const T& left, const uint64_t right_id) const {
            return left.hit_id < right_id;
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


}  // namespace


ActsExamples::ProcessCode ActsExamples::CsvPredictedTrackReader::read(
const ActsExamples::AlgorithmContext& ctx) {

    //Get the pids of each hits
    auto hitData = readHits(m_cfg.inputDir, ctx.eventNumber);


    typedef std::vector<struct Track> vector_track;
    vector_track v_track;
    Track track;

    //Get the file related to the event seen
    std::string evtId=std::to_string(ctx.eventNumber);
    std::string file_pred ="df_pred_event"+evtId+".txt";
    auto prediction = joinPaths(m_cfg.inputPredictedTrack, file_pred);
    std::fstream  f_prediction(prediction,std::ios::in);

    ContainerPrediction c_prediction;
    typedef std::vector<struct ContainerPrediction> vector_predictions;
    vector_predictions v_predictions;


    int track_id =-1;
    int hit_id =-1;
    while (f_prediction.good()) {
        f_prediction>>hit_id>>track_id;
        c_prediction.hit_id = hit_id;
        c_prediction.track_id = track_id;
        if (!f_prediction.good()){
            break;
        }else {
            v_predictions.push_back(c_prediction);
        }
    }

    //the input file contained track id sorted, no need to do it for now
    int current_track_id=0;
    std::vector<int> l_hits;
    std::vector<std::vector<int long>> vv_pids;
    std::vector<int long> v_pids;

    for (auto& t : v_predictions){
        if (t.track_id != current_track_id){
            track.track_id = current_track_id;
            track.list_hits = l_hits;
            track.list_pids = vv_pids;
            v_track.push_back(track);

            current_track_id++;
            vv_pids.clear();
            l_hits.clear();
            //don't forget to add the hit when track id change
            l_hits.push_back(t.hit_id);
            auto HitRange = makeRange(std::equal_range(hitData.begin(), hitData.end(),
                            t.hit_id, CompareHitId{}));
            for (auto& hitInData: HitRange){
                v_pids.push_back(hitInData.particle_id);
            }
            vv_pids.push_back(v_pids); //double vector as a hit id can be associated with multiple particle ids
            v_pids.clear(); //clear it

        }else{
            auto HitRange = makeRange(std::equal_range(hitData.begin(), hitData.end(),
                        t.hit_id, CompareHitId{}));
            for (auto& hitInData: HitRange){
                v_pids.push_back(hitInData.particle_id);
            }
            vv_pids.push_back(v_pids); //double vector as a hit id can be associated with multiple particle ids
            v_pids.clear(); //clear it
            l_hits.push_back(t.hit_id);
        }
    }
    //add the last one here
    track.track_id = current_track_id;
    track.list_hits = l_hits;
    track.list_pids = vv_pids;
    v_track.push_back(track);




    // Write the data to the EventStore
    ctx.eventStore.add(m_cfg.outputTracks, std::move(v_track));

    return ActsExamples::ProcessCode::SUCCESS;
}
