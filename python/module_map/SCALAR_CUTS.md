# Additional triplet statistics

The native map trainer accumulates four extra coordinates per module triplet:
signed circle d0 (mm), circle curvature (1/mm), the difference between the two
beamspot-based doublet curvatures (1/mm), and the middle-hit longitudinal residual
from interpolation along the transverse circle (mm).

Each coordinate has `count`, `min`, `max`, `sum`, and `sumSq` branches. Non-finite
values do not enter those statistics. Shard merging adds counts and moments and
combines extrema. Old ROOT maps without these branches remain readable.

One training pass supplies all four requested bound prescriptions. Run the
existing conversion script in the ROOT Python environment using `uv run`:

```bash
uv run python python/module_map/compute_module_map_mean_rms.py \
  -i trained.triplets.root -o minmax.triplets.root --new-triplet-only
uv run python python/module_map/compute_module_map_mean_rms.py \
  -i trained.triplets.root -o rms2.triplets.root --new-triplet-only -n 2
uv run python python/module_map/compute_module_map_mean_rms.py \
  -i trained.triplets.root -o rms3.triplets.root --new-triplet-only -n 3
uv run python python/module_map/compute_module_map_mean_rms.py \
  -i trained.triplets.root -o rms4.triplets.root --new-triplet-only -n 4
```

RMS is `sqrt(max(0, sumSq/count - mean*mean))`. Bounds are the intersection of
the observed min/max and mean +/- N*RMS. Empty statistics produce unbounded
cuts. The new-only conversion leaves the existing cut branches unchanged.
The default conversion mode retains its previous behavior.

These branches store training results; production graph-building kernels do
not yet apply them. Evaluation on a frozen baseline must map the new bounds
onto its module triplets and apply them before forming the surviving edge union.
No efficiency calibration of N is implied.

The `ModuleMapGraphScalarPhysics` shared-library target exposes
`mmg_triplet_physics_batch(const double*, size_t, double*)` for evaluation with
the same formulas and arithmetic as training. Input is contiguous N x 3 x 3
coordinates; output is N x 4 in the feature order above. Using the native
implementation avoids Python/C++ rounding differences at exact min/max bounds.
Training and evaluation must use the same measured/true coordinate convention.

Native training uses its existing consecutive-truth-hit and particle selection.
This differs from the exploratory study's baseline-surviving target-triplet
population; comparisons must state which training population was used.

Run synthetic statistics, geometry, ROOT persistence/merge, and conversion tests
inside the ROOT/compiler environment:

```bash
bash CI/CPU/run_scalar_tests.sh agent_work/scalar_tests
```
