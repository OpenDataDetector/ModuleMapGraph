#!/usr/bin/env python3
"""Generate native inference maps from a declarative YAML recipe.

Requires numpy, pandas, scipy, numba, uproot, PyYAML and PyROOT.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import uproot
import yaml

from map_recipe.geometry import build_geometry
from map_recipe.groups import (
    FEATURES,
    NEW_FEATURES,
    ODD,
    columns,
    statistics,
    symmetry_groups,
)
from map_recipe.statistics import pool_statistics, rms_bounds


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve(path):
    cfg = yaml.safe_load(path.read_text())
    metadata = {
        "arithmetic",
        "artifact_type",
        "invalid_physics",
        "input_config",
        "input_hashes",
        "module_triplets",
        "generator_revision",
        "generator_dirty",
        "generator_source_sha256",
        "outputs",
    }
    allowed = metadata | {
        "schema_version",
        "statistics",
        "geometry",
        "output_prefix",
        "defaults",
        "cuts",
        "symmetry",
        "topology",
    }
    if not isinstance(cfg, dict) or set(cfg) - allowed:
        raise ValueError("Unknown configuration keys")
    if cfg.get("schema_version") != 1 or cfg.get("topology", "original") != "original":
        raise ValueError("Only schema_version 1 and original topology are supported")
    result = dict(
        {k: v for k, v in cfg.items() if k not in metadata},
        topology="original",
        arithmetic="study_v1",
    )
    for k in ("statistics", "output_prefix"):
        result[k] = str((path.parent / cfg[k]).resolve())
    result["geometry"] = (
        str((path.parent / cfg["geometry"]).resolve()) if cfg.get("geometry") else None
    )
    defaults = dict(
        enabled=True,
        estimator="rms",
        n_sigma=4.0,
        pooling="none",
        expansion_cap_sigma=None,
    )
    defaults.update(cfg.get("defaults", {}))
    cut_keys = {"enabled", "estimator", "n_sigma", "pooling", "expansion_cap_sigma"}
    overrides = cfg.get("cuts", {})
    if set(overrides) - set(FEATURES):
        raise ValueError("Unknown cut name")
    cuts = {}
    for name in FEATURES:
        c = dict(defaults, **overrides.get(name, {}))
        if set(c) != cut_keys or type(c["enabled"]) is not bool:
            raise ValueError(f"Invalid cut settings: {name}")
        if c["estimator"] not in ("rms", "minmax") or c["pooling"] not in (
            "none",
            "rotation",
            "reflection",
            "combined",
        ):
            raise ValueError(f"Unsupported estimator/pooling: {name}")
        if not np.isfinite(c["n_sigma"]) or c["n_sigma"] <= 0:
            raise ValueError("n_sigma must be positive and finite")
        cap = c["expansion_cap_sigma"]
        if cap is not None and (
            not np.isfinite(cap) or cap < 0 or c["pooling"] == "none"
        ):
            raise ValueError(
                "Expansion cap needs pooled statistics and a nonnegative finite value"
            )
        cuts[name] = c
    if cfg.get("arithmetic", "study_v1") != "study_v1":
        raise ValueError("Unsupported arithmetic convention")
    for key, expected in cfg.get("input_hashes", {}).items():
        if key not in ("statistics", "geometry") or digest(result[key]) != expected:
            raise ValueError(f"Input hash mismatch: {key}")
    result["cuts"] = cuts
    result.pop("defaults", None)
    symmetry = dict(position_tolerance_mm=0.001, angle_tolerance=1e-5)
    symmetry.update(cfg.get("symmetry", {}))
    if set(symmetry) != {"position_tolerance_mm", "angle_tolerance"} or any(
        not np.isfinite(x) or x <= 0 for x in symmetry.values()
    ):
        raise ValueError("Invalid symmetry tolerances")
    result["symmetry"] = symmetry
    if (
        any(c["enabled"] and c["pooling"] != "none" for c in cuts.values())
        and not result["geometry"]
    ):
        raise ValueError("Pooling requires detector geometry")
    return result


def local_bounds(stats, name, c):
    if c["estimator"] == "minmax":
        return np.column_stack(
            [
                np.where(stats[:, 0] > 0, stats[:, 1], -np.inf),
                np.where(stats[:, 0] > 0, stats[:, 2], np.inf),
            ]
        )
    n = c["n_sigma"]
    if n == 4 and name not in NEW_FEATURES:
        count, lo, hi, total, squares = stats.T
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = total / count
            rms = np.sqrt(squares / count - total * total / count / count)
        # ROOT's original conditional clipping retains extrema for NaN RMS.
        low, high = mean - n * rms, mean + n * rms
        return np.column_stack(
            [
                np.where(count > 0, np.where(low > lo, low, lo), -np.inf),
                np.where(count > 0, np.where(high < hi, high, hi), np.inf),
            ]
        )
    return np.column_stack(rms_bounds(stats, n))


def generate_bounds(cfg):
    with uproot.open(cfg["statistics"]) as f:
        raw = f["TreeModuleTriplet"].arrays(library="np")
    modules = np.column_stack([raw[f"Module{i}"] for i in (1, 2, 3)])
    if len(np.unique(modules, axis=0)) != len(modules):
        raise ValueError("Duplicate module triplets")
    pooled_needed = any(
        c["enabled"] and c["pooling"] != "none" for c in cfg["cuts"].values()
    )
    if pooled_needed:
        geometry, mappings, transforms = build_geometry(
            cfg["geometry"],
            **dict(
                position_tolerance=cfg["symmetry"]["position_tolerance_mm"],
                angle_tolerance=cfg["symmetry"]["angle_tolerance"],
            ),
        )
        order, source_index, compact, groups, sign = symmetry_groups(
            modules, geometry, mappings, transforms
        )
        modules = modules[order]
        raw = {k: v[order] for k, v in raw.items()}
        universe_size = len(compact)
    bounds = np.tile([-np.inf, np.inf], (len(modules), len(FEATURES), 1))
    for j, name in enumerate(FEATURES):
        c = cfg["cuts"][name]
        if not c["enabled"]:
            continue
        s = statistics(raw, name)
        b = local_bounds(s, name, c)
        if c["pooling"] != "none":
            population = np.zeros((universe_size, 5))
            population[:, 1], population[:, 2] = np.inf, -np.inf
            population[source_index] = s
            key = c["pooling"] + ("_xy" if name == "diff_dydx" else "")
            signs = sign if name in ODD else np.ones(universe_size)
            pooled = pool_statistics(population, groups[key], signs)[source_index]
            if c["estimator"] == "minmax":
                b = local_bounds(pooled, name, c)
            else:
                b = np.column_stack(rms_bounds(pooled, c["n_sigma"]))
                if c["n_sigma"] == 4:
                    unchanged = (pooled == s).all(axis=1)
                    b[unchanged] = local_bounds(s, name, c)[unchanged]
            cap = c["expansion_cap_sigma"]
            if cap is not None:
                local = local_bounds(s, name, c)
                count = s[:, 0]
                mean = np.divide(s[:, 3], count, out=np.zeros(len(s)), where=count > 0)
                sigma = np.sqrt(
                    np.maximum(
                        0,
                        np.divide(s[:, 4], count, out=np.zeros(len(s)), where=count > 0)
                        - mean**2,
                    )
                )
                b[:, 0] = np.maximum(b[:, 0], local[:, 0] - cap * sigma)
                b[:, 1] = np.minimum(b[:, 1], local[:, 1] + cap * sigma)
        if np.isnan(b).any():
            raise ValueError(f"NaN bounds for {name}")
        bounds[:, j] = b
    valid = (bounds[:, :10, 0] <= bounds[:, :10, 1]).all(axis=1)
    order = np.lexsort(modules[valid].T[::-1])
    return modules[valid][order], bounds[valid][order], float(raw["MMG_min_version"][0])


def write_maps(prefix, modules, bounds, version):
    import ROOT

    def write(path, tree, values):
        frame = ROOT.RDF.FromNumpy(values)
        for name in ("Module1", "Module2", "Module3"):
            if name in values:
                frame = frame.Redefine(name, f"static_cast<ULong_t>({name})")
        frame.Snapshot(tree, str(path))

    values = {f"Module{i+1}": modules[:, i].astype(np.uint64) for i in range(3)}
    values["MMG_min_version"] = np.full(len(modules), version, dtype=np.float32)
    values["Occurence"] = np.zeros(len(modules), dtype=np.uint32)
    for j, name in enumerate(FEATURES):
        lo, hi, *_ = columns(name)
        values[lo], values[hi] = bounds[:, j, 0], bounds[:, j, 1]
    write(str(prefix) + ".triplets.root", "TreeModuleTriplet", values)
    pairs, inverse = np.unique(
        np.concatenate([modules[:, :2], modules[:, 1:]]), axis=0, return_inverse=True
    )
    values = {
        "Module1": pairs[:, 0].astype(np.uint64),
        "Module2": pairs[:, 1].astype(np.uint64),
        "MMG_min_version": np.full(len(pairs), version, dtype=np.float32),
    }
    for j, variable in enumerate(("z0", "dphi", "phiSlope", "deta")):
        lo, hi = np.full(len(pairs), np.inf), np.full(len(pairs), -np.inf)
        np.minimum.at(lo, inverse, np.r_[bounds[:, j, 0], bounds[:, j + 4, 0]])
        np.maximum.at(hi, inverse, np.r_[bounds[:, j, 1], bounds[:, j + 4, 1]])
        values[variable + "min_12"], values[variable + "max_12"] = lo, hi
    write(str(prefix) + ".doublets.root", "TreeModuleDoublet", values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--overwrite", action="store_true")
    a = parser.parse_args()
    cfg = resolve(a.config.resolve())
    prefix = Path(cfg["output_prefix"])
    outputs = [
        Path(str(prefix) + suffix)
        for suffix in (".triplets.root", ".doublets.root", ".resolved.yaml")
    ]
    protected = {a.config.resolve(), Path(cfg["statistics"])}
    if cfg["geometry"]:
        protected.add(Path(cfg["geometry"]))
    if protected.intersection(p.resolve() for p in outputs):
        raise ValueError(
            "Output paths must not overwrite inputs; copy a resolved recipe before reuse"
        )
    if not a.overwrite and any(p.exists() for p in outputs):
        raise FileExistsError("Output exists; use --overwrite explicitly")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    modules, bounds, version = generate_bounds(cfg)
    with tempfile.TemporaryDirectory(dir=prefix.parent) as temporary:
        tmp = Path(temporary) / prefix.name
        write_maps(tmp, modules, bounds, version)
        record = dict(
            cfg,
            artifact_type="inference_only",
            invalid_physics="pass_nonfinite",
            input_config=dict(path=str(a.config.resolve()), sha256=digest(a.config)),
            input_hashes={
                k: digest(cfg[k]) for k in ("statistics", "geometry") if cfg[k]
            },
            module_triplets=len(modules),
        )
        repo = Path(__file__).resolve().parents[2]
        try:
            record["generator_revision"] = subprocess.check_output(
                ["git", "-C", str(repo), "rev-parse", "HEAD"],
                text=True,
                stderr=subprocess.DEVNULL,
            ).strip()
            record["generator_dirty"] = bool(
                subprocess.check_output(
                    [
                        "git",
                        "-C",
                        str(repo),
                        "status",
                        "--porcelain",
                        "--",
                        "python/module_map",
                    ],
                    text=True,
                ).strip()
            )
        except (FileNotFoundError, subprocess.CalledProcessError):
            record["generator_revision"] = None
            record["generator_dirty"] = None
        record["generator_source_sha256"] = {
            str(p.relative_to(repo)): digest(p)
            for p in [
                Path(__file__),
                *sorted((Path(__file__).parent / "map_recipe").glob("*.py")),
            ]
        }
        record["outputs"] = {
            str(p): digest(Path(temporary) / p.name) for p in outputs[:2]
        }
        Path(str(tmp) + ".resolved.yaml").write_text(
            yaml.safe_dump(record, sort_keys=False)
        )
        for p in outputs:
            (Path(temporary) / p.name).replace(p)
    print(json.dumps(dict(prefix=str(prefix), module_triplets=len(modules))))


if __name__ == "__main__":
    main()
