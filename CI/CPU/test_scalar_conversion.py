"""Exercise the existing ROOT converter's additional-scalar-only mode."""

import importlib.util
import math
import sys
from pathlib import Path

import ROOT

repo = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "converter", repo / "python/module_map/compute_module_map_mean_rms.py"
)
converter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(converter)
source = Path(sys.argv[1])
for n in (0, 2, 3, 4):
    output = source.with_name(f"test_n{n}.triplets.root")
    converter.compute_mean_rms(str(source), str(output), n, new_triplet_only=True)
    original = ROOT.RDataFrame("TreeModuleTriplet", str(source)).AsNumpy()
    converted = ROOT.RDataFrame("TreeModuleTriplet", str(output)).AsNumpy()
    for feature in ("circle_d0", "curvature", "delta_curvature", "z_residual"):
        assert converted[feature + "_mean"][0] == 2
        assert converted[feature + "_rms"][0] == 1
        assert converted[feature + "_min"][0] == 1
        assert converted[feature + "_max"][0] == 3
        assert converted[feature + "_min"][1] == 0
        expected = 100 if n == 0 else 1 + n * math.sqrt(99)
        assert abs(converted[feature + "_max"][1] - expected) < 1e-12
        assert converted[feature + "_min"][2] == -math.inf
        assert converted[feature + "_max"][2] == math.inf
    for name, values in original.items():
        if name.startswith(("circle_d0_", "curvature_", "delta_curvature_", "z_residual_")):
            continue
        assert (values == converted[name]).all(), name
print("Scalar ROOT conversions passed; existing branches unchanged.")
