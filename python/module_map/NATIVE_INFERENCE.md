# Native ColliderML inference maps

The CPU graph builder and the existing CUDA triplet kernel apply all fourteen
cuts. The four additional coordinates are `circle_d0` (mm), `curvature` (1/mm),
`delta_curvature` (1/mm), and `z_residual` (mm). Bounds are inclusive. A non-finite
coordinate passes its own cut, matching the training study. Maps without the
additional branches retain the original ten-cut behavior. Bounds do not require
statistics/count branches; a partial min/max pair is an error.

## Generate a map

Use Python with NumPy, pandas, SciPy, Numba, uproot, PyYAML and PyROOT available:

```bash
python python/module_map/generate_module_map.py --config selected.yaml
```

Copy an example from `examples/` and set `statistics`, `geometry`, and
`output_prefix`. Paths are relative to the YAML file. The input statistics must
contain the original training counts, sums, squared sums and extrema, including
those for all enabled new cuts. An already cut inference map cannot replace
these statistics. Geometry is required for symmetry pooling.

The generator consumes the YAML without modifying it and writes
`<prefix>.triplets.root`, `<prefix>.doublets.root`, and
`<prefix>.resolved.yaml`. Existing outputs require explicit `--overwrite`.
The resolved copy expands all fourteen feature settings and records defaults,
absolute paths, input hashes, output hashes, generator revision and source
hashes. To regenerate from it, copy it to another filename and change the output
prefix; recorded input hashes are checked. ROOT file metadata may differ between
runs; module identities and bounds are the reproducible scientific content.

Generated maps are **inference-only**: they contain bounds, not reusable training
moments. Save the input statistics as well as the recipe. The two ROOT files and
resolved YAML belong together.

## Recipe settings

`schema_version: 1` supports the original module-triplet topology. `defaults`
applies to every cut; entries under `cuts` override individual settings:

- `enabled`: boolean; disabled cuts receive infinite bounds.
- `estimator`: `rms` or `minmax`. RMS bounds intersect observed extrema with
  mean ± `n_sigma` × RMS. Empty statistics produce unbounded cuts.
- `pooling`: `none`, `rotation`, `reflection`, or `combined`.
- `expansion_cap_sigma`: null or a nonnegative number. Pooled bounds cannot
  expand beyond local bounds by more than this many local standard deviations.

The geometry matcher defaults to 0.001 mm position and 1e-5 angular tolerance,
configurable under `symmetry`. Signed coordinates transform under reflection;
`diff_dydx` is pooled only for transformations preserving its slope convention.
Virtual symmetry partners contribute statistics, but only original topology is
exported. Impossible old-cut windows are removed.

The `study_v1` arithmetic convention preserves the legacy ten-cut local 4 RMS
rounding and uses the study's population-RMS arithmetic elsewhere. This is
intentional: exact extrema and zero-width bounds can affect individual edges.

`selected_996.yaml` is the slide deck's roughly 99.6% working point:
combined pooling of the old cuts at 4 RMS with a one-local-sigma expansion cap;
local 4 RMS dphi cuts; local 6 RMS d0 and delta-curvature; local 4 RMS curvature
and z residual. Other examples cover 99.4/99.2/99.0%, all fourteen cuts unpooled
at 4 RMS, and the near-original-efficiency candidate. These labels refer to the
ColliderML study sample, not a universal efficiency guarantee.

## Acorn and timing

Build PyMMG against this checkout using its `MMG_SOURCE_DIR` CMake setting.
PyMMG advertises `supported_triplet_cuts`; Acorn checks this before inference so
an older backend cannot silently ignore the four additional cuts.

For timing only, configure `-DMMG_ENABLE_TRIPLET_BENCHMARK=ON` and run
`python python/benchmark_triplet_cuts.py --help`. Modes 0/1/2 respectively skip,
compute without rejecting, and enforce the new cuts in the same existing
triplet kernel. Compute-only mode includes an observable audit store. CUDA event
measurements report kernel, triplet stage and full graph time; input loading and
map initialization are separate. Normal builds omit the instrumentation.

CPU and CUDA math libraries can round the new geometric coordinates differently
at the last few double-precision bits. Comparisons remain strict and inclusive;
no epsilon is added to trained bounds. The 200-event validation found four fewer
edges in total for the selected 99.6% map, on three events, with identical target
edge counts. Exact CPU/GPU edge identity is therefore not promised at extrema.

Synthetic checks:

```bash
python CI/CPU/test_map_recipe.py
python CI/GPU/test_native_cuts.py prepare /tmp/mmg-cut-fixtures  # PyROOT environment
python CI/GPU/test_native_cuts.py run /tmp/mmg-cut-fixtures      # PyMMG/CUDA environment
```
