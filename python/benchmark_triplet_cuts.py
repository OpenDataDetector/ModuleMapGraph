#!/usr/bin/env python3
"""Measure existing triplet-kernel modes on preloaded NPZ hit arrays.

Use an MMG_ENABLE_TRIPLET_BENCHMARK build for modes 0 (disabled), 1
(compute without rejection), and 2 (enforce). Mode 1 writes one observable
acceptance counter per source-hit thread; its cost includes that audit store.
No new CUDA kernels are introduced by the instrumentation.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import time
import numpy as np
import torch
import uproot
from pymmg import GraphBuilder
import pymmg


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--module-map", required=True)
    p.add_argument("--events", type=Path, nargs="+", required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--mode", type=int, choices=[0, 1, 2], default=2)
    p.add_argument("--warmups", type=int, default=3)
    p.add_argument("--repeats", type=int, default=20)
    a = p.parse_args()
    if a.repeats < 1 or a.warmups < 0:
        p.error("Need positive repeats and nonnegative warmups")
    torch.set_num_threads(1)
    os.environ["MMG_TRIPLET_BENCHMARK_MODE"] = str(a.mode)
    with uproot.open(a.module_map + ".triplets.root") as f:
        t = f["TreeModuleTriplet"]
        modules = np.unique(
            np.concatenate([t[f"Module{i}"].array(library="np") for i in (1, 2, 3)])
        )
    inputs = []
    for path in a.events:
        with np.load(path) as source:
            covered = np.flatnonzero(np.isin(source["hit_module_id"], modules))
            data = {
                k: torch.from_numpy(source[k][covered].copy())
                for k in ("hit_id", "hit_module_id", "hit_x", "hit_y", "hit_z")
            }
            data["nb_hits"] = len(covered)
            inputs.append((path.stem, covered, int(source["total_hits"]), data))
    torch.cuda.synchronize()
    start = time.perf_counter()
    builder = GraphBuilder(a.module_map)
    torch.cuda.synchronize()
    initialization_ms = 1000 * (time.perf_counter() - start)
    instrumented = hasattr(builder._wrapped, "last_triplet_kernel_ms")
    if a.mode != 2 and not instrumented:
        raise RuntimeError("Benchmark mode requires an instrumented MMG build")
    records = []
    for event_id, original, total_hits, data in inputs:
        for _ in range(a.warmups):
            builder.build_edge_index(**data)
        torch.cuda.synchronize()
        rows = []
        digest = None
        for repeat in range(a.repeats):
            torch.cuda.nvtx.range_push(
                f"event={event_id};mode={a.mode};repeat={repeat}"
            )
            torch.cuda.synchronize()
            begin, end = torch.cuda.Event(enable_timing=True), torch.cuda.Event(
                enable_timing=True
            )
            begin.record()
            start = time.perf_counter()
            edges = builder.build_edge_index(**data)
            end.record()
            end.synchronize()
            wall_ms = 1000 * (time.perf_counter() - start)
            torch.cuda.nvtx.range_pop()
            row = dict(
                wall_ms=wall_ms,
                gpu_span_ms=begin.elapsed_time(end),
                edges=edges.shape[1],
            )
            if instrumented:
                row["triplet_kernel_ms"] = builder._wrapped.last_triplet_kernel_ms()
                row["triplet_stage_ms"] = builder._wrapped.last_triplet_stage_ms()
            if repeat == 0:
                graph = original[edges.numpy()]
                enc = np.sort(graph[0].astype(np.int64) * total_hits + graph[1])
                digest = hashlib.sha256(enc.tobytes()).hexdigest()
            rows.append(row)
        assert len({r["edges"] for r in rows}) == 1
        records.append(
            dict(
                event=event_id,
                hits=total_hits,
                covered_hits=len(original),
                edge_set_sha256=digest,
                measurements=rows,
            )
        )
        print(
            json.dumps(
                dict(
                    event=event_id,
                    median_wall_ms=float(np.median([r["wall_ms"] for r in rows])),
                )
            ),
            flush=True,
        )
    result = dict(
        module_map=a.module_map,
        mode=a.mode,
        initialization_ms=initialization_ms,
        warmups=a.warmups,
        repeats=a.repeats,
        instrumented=instrumented,
        backend=pymmg.__file__,
        supported_cuts=list(getattr(pymmg, "supported_triplet_cuts", ())),
        gpu=torch.cuda.get_device_name(),
        events=records,
        note="Compute-only includes one audit counter store per source-hit thread. GPU span includes host dispatch gaps; kernel and stage CUDA-event timings are separate.",
    )
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
