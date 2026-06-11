/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2026 HUTH Benjamin
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include "MMG/TTree_colliderml.hpp"

#include <arrow/api.h>
#include <arrow/array/concatenate.h>
#include <arrow/io/api.h>
#include <parquet/arrow/reader.h>

#include <algorithm>
#include <iostream>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

static std::shared_ptr<arrow::Table> open_parquet_table(const std::string& path) {
    auto infile_result = arrow::io::ReadableFile::Open(path);
    if (!infile_result.ok())
        throw std::invalid_argument("Cannot open Parquet file: " + path
                                    + " : " + infile_result.status().ToString());

    std::unique_ptr<parquet::arrow::FileReader> reader;
    auto st = parquet::arrow::OpenFile(infile_result.ValueOrDie(),
                                       arrow::default_memory_pool(), &reader);
    if (!st.ok())
        throw std::invalid_argument("Cannot open Parquet as Arrow: " + path
                                    + " : " + st.ToString());

    std::shared_ptr<arrow::Table> table;
    st = reader->ReadTable(&table);
    if (!st.ok())
        throw std::invalid_argument("Cannot read Parquet table: " + path
                                    + " : " + st.ToString());
    return table;
}

// Return a single-chunk (flattened) array for a named column.
static std::shared_ptr<arrow::Array> flat_col(const std::shared_ptr<arrow::Table>& tbl,
                                               const std::string& name) {
    auto col = tbl->GetColumnByName(name);
    if (!col) throw std::invalid_argument("Parquet file is missing column: " + name);
    auto r = arrow::Concatenate(col->chunks());
    if (!r.ok()) throw std::runtime_error("Concatenate failed for column: " + name);
    return r.ValueOrDie();
}

// Cast to ListArray with an informative error if the column has the wrong type.
static std::shared_ptr<arrow::ListArray> as_list(const std::shared_ptr<arrow::Array>& arr,
                                                   const std::string& col_label) {
    auto la = std::dynamic_pointer_cast<arrow::ListArray>(arr);
    if (!la) throw std::runtime_error("Column is not a ListArray: " + col_label);
    return la;
}

// ---------------------------------------------------------------------------
// Schema definitions — required columns and their expected Arrow types.
// Extra columns in the file are silently ignored.
// ---------------------------------------------------------------------------

static std::shared_ptr<arrow::Schema> hits_schema() {
    return arrow::schema({
        arrow::field("event_id",    arrow::uint32(),                        false),
        arrow::field("x",           arrow::list(arrow::float32()),          false),
        arrow::field("y",           arrow::list(arrow::float32()),          false),
        arrow::field("z",           arrow::list(arrow::float32()),          false),
        arrow::field("particle_id", arrow::list(arrow::uint64()),           false),
        arrow::field("detector",    arrow::list(arrow::uint8()),            false),
        arrow::field("volume_id",   arrow::list(arrow::uint8()),            false),
        arrow::field("layer_id",    arrow::list(arrow::uint16()),           false),
        arrow::field("surface_id",  arrow::list(arrow::uint32()),           false),
    });
}

static std::shared_ptr<arrow::Schema> particles_schema() {
    return arrow::schema({
        arrow::field("event_id",    arrow::uint32(),                        false),
        arrow::field("particle_id", arrow::list(arrow::uint64()),           false),
        arrow::field("pdg_id",      arrow::list(arrow::int64()),            false),
        arrow::field("px",          arrow::list(arrow::float32()),          false),
        arrow::field("py",          arrow::list(arrow::float32()),          false),
        arrow::field("pz",          arrow::list(arrow::float32()),          false),
        arrow::field("vx",          arrow::list(arrow::float32()),          false),
        arrow::field("vy",          arrow::list(arrow::float32()),          false),
        arrow::field("vz",          arrow::list(arrow::float32()),          false),
        arrow::field("primary",     arrow::list(arrow::boolean()),          false),
    });
}

// Validate that every field in `expected` is present in `actual` with a
// compatible type. Extra fields in `actual` are silently ignored.
static void validate_schema(const std::shared_ptr<arrow::Table>& table,
                             const std::shared_ptr<arrow::Schema>& expected,
                             const std::string& path) {
    const auto& actual = table->schema();
    for (int i = 0; i < expected->num_fields(); ++i) {
        const auto& ef = expected->field(i);
        int idx = actual->GetFieldIndex(ef->name());
        if (idx < 0)
            throw std::invalid_argument(
                "Parquet schema error in '" + path + "': missing required column '"
                + ef->name() + "'");
        if (!actual->field(idx)->type()->Equals(ef->type()))
            throw std::invalid_argument(
                "Parquet schema error in '" + path + "': column '" + ef->name()
                + "' has type " + actual->field(idx)->type()->ToString()
                + ", expected " + ef->type()->ToString());
    }
}

// ---------------------------------------------------------------------------

TTree_colliderml::TTree_colliderml(const std::string& hits_parquet_path,
                                   const std::string& particles_parquet_path) {
    std::cout << "Reading ColliderML hits from:      " << hits_parquet_path << std::endl;
    read_hits(hits_parquet_path);

    std::cout << "Reading ColliderML particles from: " << particles_parquet_path << std::endl;
    read_particles(particles_parquet_path);

    // Build sorted list of event IDs present in both datasets.
    for (const auto& [eid, _] : _hits_by_event) {
        if (_particles_by_event.count(eid))
            _event_ids.push_back(eid);
    }
    std::sort(_event_ids.begin(), _event_ids.end());

    std::cout << "ColliderML shard: " << _event_ids.size() << " matched events" << std::endl;
}

void TTree_colliderml::GetEntry(int event_idx) {
    uint32_t eid = _event_ids.at(event_idx);
    event_number = eid;

    const StoredHits& sh = _hits_by_event.at(eid);
    nSP            = static_cast<int>(sh.x.size());
    SPx            = sh.x;
    SPy            = sh.y;
    SPz            = sh.z;
    SP_particle_id = sh.particle_id;
    SP_surface_id  = sh.surface_id;
    SP_detector    = sh.detector;
    SP_volume_id   = sh.volume_id;
    SP_layer_id    = sh.layer_id;

    const StoredParticles& sp = _particles_by_event.at(eid);
    nPart            = static_cast<int>(sp.particle_id.size());
    Part_particle_id = sp.particle_id;
    Part_pdg_id      = sp.pdg_id;
    Part_px          = sp.px;
    Part_py          = sp.py;
    Part_pz          = sp.pz;
    Part_vx          = sp.vx;
    Part_vy          = sp.vy;
    Part_vz          = sp.vz;
    Part_primary     = sp.primary;
}

void TTree_colliderml::read_hits(const std::string& path) {
    auto tbl   = open_parquet_table(path);
    validate_schema(tbl, hits_schema(), path);
    int64_t nr = tbl->num_rows();

    auto eid_arr = std::dynamic_pointer_cast<arrow::UInt32Array>(flat_col(tbl, "event_id"));
    if (!eid_arr) throw std::runtime_error("hits: event_id column is not UInt32Array");

    auto x_col   = as_list(flat_col(tbl, "x"),           "hits.x");
    auto y_col   = as_list(flat_col(tbl, "y"),           "hits.y");
    auto z_col   = as_list(flat_col(tbl, "z"),           "hits.z");
    auto pid_col = as_list(flat_col(tbl, "particle_id"), "hits.particle_id");
    auto det_col = as_list(flat_col(tbl, "detector"),    "hits.detector");
    auto vid_col = as_list(flat_col(tbl, "volume_id"),   "hits.volume_id");
    auto lid_col = as_list(flat_col(tbl, "layer_id"),    "hits.layer_id");
    auto sid_col = as_list(flat_col(tbl, "surface_id"),  "hits.surface_id");

    for (int64_t row = 0; row < nr; ++row) {
        uint32_t    eid = eid_arr->Value(row);
        StoredHits& sh  = _hits_by_event[eid];

        int64_t len = x_col->value_length(row);
        sh.x.reserve(len); sh.y.reserve(len); sh.z.reserve(len);
        sh.particle_id.reserve(len); sh.surface_id.reserve(len);
        sh.detector.reserve(len);    sh.volume_id.reserve(len);
        sh.layer_id.reserve(len);

        auto xv  = std::dynamic_pointer_cast<arrow::FloatArray> (x_col->value_slice(row));
        auto yv  = std::dynamic_pointer_cast<arrow::FloatArray> (y_col->value_slice(row));
        auto zv  = std::dynamic_pointer_cast<arrow::FloatArray> (z_col->value_slice(row));
        auto pv  = std::dynamic_pointer_cast<arrow::UInt64Array>(pid_col->value_slice(row));
        auto dv  = std::dynamic_pointer_cast<arrow::UInt8Array> (det_col->value_slice(row));
        auto vv  = std::dynamic_pointer_cast<arrow::UInt8Array> (vid_col->value_slice(row));
        auto lv  = std::dynamic_pointer_cast<arrow::UInt16Array>(lid_col->value_slice(row));
        auto sv  = std::dynamic_pointer_cast<arrow::UInt32Array>(sid_col->value_slice(row));

        for (int64_t j = 0; j < len; ++j) {
            sh.x.push_back(xv->Value(j));
            sh.y.push_back(yv->Value(j));
            sh.z.push_back(zv->Value(j));
            sh.particle_id.push_back(pv->Value(j));
            sh.detector.push_back(dv->Value(j));
            sh.volume_id.push_back(vv->Value(j));
            sh.layer_id.push_back(lv->Value(j));
            sh.surface_id.push_back(sv->Value(j));
        }
    }
}

void TTree_colliderml::read_particles(const std::string& path) {
    auto tbl   = open_parquet_table(path);
    validate_schema(tbl, particles_schema(), path);
    int64_t nr = tbl->num_rows();

    auto eid_arr = std::dynamic_pointer_cast<arrow::UInt32Array>(flat_col(tbl, "event_id"));
    if (!eid_arr) throw std::runtime_error("particles: event_id column is not UInt32Array");

    auto pid_col  = as_list(flat_col(tbl, "particle_id"), "part.particle_id");
    auto pdg_col  = as_list(flat_col(tbl, "pdg_id"),      "part.pdg_id");
    auto px_col   = as_list(flat_col(tbl, "px"),          "part.px");
    auto py_col   = as_list(flat_col(tbl, "py"),          "part.py");
    auto pz_col   = as_list(flat_col(tbl, "pz"),          "part.pz");
    auto vx_col   = as_list(flat_col(tbl, "vx"),          "part.vx");
    auto vy_col   = as_list(flat_col(tbl, "vy"),          "part.vy");
    auto vz_col   = as_list(flat_col(tbl, "vz"),          "part.vz");
    auto prim_col = as_list(flat_col(tbl, "primary"),     "part.primary");

    for (int64_t row = 0; row < nr; ++row) {
        uint32_t        eid = eid_arr->Value(row);
        StoredParticles& sp = _particles_by_event[eid];

        int64_t len = pid_col->value_length(row);
        sp.particle_id.reserve(len); sp.pdg_id.reserve(len);
        sp.px.reserve(len); sp.py.reserve(len); sp.pz.reserve(len);
        sp.vx.reserve(len); sp.vy.reserve(len); sp.vz.reserve(len);
        sp.primary.reserve(len);

        auto pv    = std::dynamic_pointer_cast<arrow::UInt64Array> (pid_col->value_slice(row));
        auto dgv   = std::dynamic_pointer_cast<arrow::Int64Array>  (pdg_col->value_slice(row));
        auto pxv   = std::dynamic_pointer_cast<arrow::FloatArray>  (px_col->value_slice(row));
        auto pyv   = std::dynamic_pointer_cast<arrow::FloatArray>  (py_col->value_slice(row));
        auto pzv   = std::dynamic_pointer_cast<arrow::FloatArray>  (pz_col->value_slice(row));
        auto vxv   = std::dynamic_pointer_cast<arrow::FloatArray>  (vx_col->value_slice(row));
        auto vyv   = std::dynamic_pointer_cast<arrow::FloatArray>  (vy_col->value_slice(row));
        auto vzv   = std::dynamic_pointer_cast<arrow::FloatArray>  (vz_col->value_slice(row));
        auto primv = std::dynamic_pointer_cast<arrow::BooleanArray>(prim_col->value_slice(row));

        for (int64_t j = 0; j < len; ++j) {
            sp.particle_id.push_back(pv->Value(j));
            sp.pdg_id.push_back(dgv->Value(j));
            sp.px.push_back(pxv->Value(j));
            sp.py.push_back(pyv->Value(j));
            sp.pz.push_back(pzv->Value(j));
            sp.vx.push_back(vxv->Value(j));
            sp.vy.push_back(vyv->Value(j));
            sp.vz.push_back(vzv->Value(j));
            sp.primary.push_back(primv->Value(j));
        }
    }
}
