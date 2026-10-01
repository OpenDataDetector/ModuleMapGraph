"""Small deterministic checks for YAML resolution and bound semantics."""
from pathlib import Path
import sys
import tempfile
import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python/module_map"))
from generate_module_map import resolve, local_bounds
from map_recipe.statistics import pool_statistics

with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "recipe.yaml"
    cfg = dict(
        schema_version=1,
        statistics="training.root",
        output_prefix="out/map",
        defaults=dict(n_sigma=4),
        cuts=dict(circle_d0=dict(n_sigma=6)),
    )
    path.write_text(yaml.safe_dump(cfg))
    resolved = resolve(path)
    assert resolved["cuts"]["circle_d0"]["n_sigma"] == 6
    assert resolved["cuts"]["dphi_12"]["n_sigma"] == 4
    assert resolved["statistics"] == str(Path(tmp) / "training.root")
    for change in [
        dict(schema_version=2),
        dict(cuts={"unknown": {}}),
        dict(defaults=dict(pooling="combined")),
        dict(defaults=dict(n_sigma=-1)),
        dict(defaults=dict(expansion_cap_sigma=1)),
    ]:
        path.write_text(yaml.safe_dump(dict(cfg, **change)))
        try:
            resolve(path)
        except ValueError:
            pass
        else:
            raise AssertionError(change)
stat = np.array(
    [[0, np.inf, -np.inf, 0, 0], [1, 2, 2, 2, 4], [2, -1, 1, 0, 2]], dtype=float
)
for name in ("dphi_12", "circle_d0"):
    bounds = local_bounds(stat, name, dict(estimator="rms", n_sigma=4))
    np.testing.assert_array_equal(bounds, [[-np.inf, np.inf], [2, 2], [-1, 1]])
s = np.array([[1, 2, 2, 2, 4], [1, -3, -3, -3, 9]], dtype=float)
p = pool_statistics(s, [0, 0], [1, -1])
np.testing.assert_array_equal(p[:, 0], [2, 2])
np.testing.assert_array_equal(p[:, 1:3], [[2, 3], [-3, -2]])
np.testing.assert_array_equal(p[:, 3], [5, -5])
print("Recipe resolution, empty/zero-width bounds and reflection pooling passed")

# Resolved recipes are consumable and input hashes prevent silent data drift.
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    (tmp / "training.root").write_bytes(b"fixture")
    path = tmp / "recipe.yaml"
    path.write_text(
        yaml.safe_dump(
            dict(schema_version=1, statistics="training.root", output_prefix="map")
        )
    )
    cfg = resolve(path)
    from generate_module_map import digest

    cfg["input_hashes"] = {"statistics": digest(tmp / "training.root")}
    cfg["generator_revision"] = "recorded-version"
    path.write_text(yaml.safe_dump(cfg))
    assert resolve(path)["cuts"] == cfg["cuts"]
    (tmp / "training.root").write_bytes(b"changed")
    try:
        resolve(path)
    except ValueError as error:
        assert "Input hash mismatch" in str(error)
    else:
        raise AssertionError("Modified statistics were accepted")
print("Resolved recipe round-trip and provenance checks passed")
