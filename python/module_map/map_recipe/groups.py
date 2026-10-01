"""Symmetry grouping ported from the validated ColliderML study.

Virtual rows connect symmetry orbits; only original rows are exported.
"""
import numpy as np
from numba import njit

NEW_FEATURES = ("circle_d0", "curvature", "delta_curvature", "z_residual")
FEATURES = [
    f"{v}_{leg}" for leg in ("12", "23") for v in ("z0", "dphi", "phiSlope", "deta")
] + ["diff_dydx", "diff_dzdr", *NEW_FEATURES]
ODD = {"z0_12", "z0_23", "deta_12", "deta_23", "diff_dzdr", "z_residual"}


def encode(modules, base):
    return (modules[:, 0].astype(np.int64) * base + modules[:, 1]) * base + modules[
        :, 2
    ]


def decode(keys, base):
    return np.column_stack((keys // base**2, keys // base % base, keys % base))


def locate(keys, query):
    indices = np.searchsorted(keys, query)
    present = indices < len(keys)
    present &= keys[np.minimum(indices, len(keys) - 1)] == query
    return indices, present


def canonical_sign(z):
    z = np.asarray(z)
    nonzero = np.abs(z) > 0.001
    first = np.argmax(nonzero, axis=1)
    return np.where(nonzero.any(axis=1), np.sign(z[np.arange(len(z)), first]), 0)


@njit
def root(parent, i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


@njit
def merge_links(parent, left, right):
    for a, b in zip(left, right):
        ra, rb = root(parent, a), root(parent, b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)


@njit
def roots(parent):
    return np.array([root(parent, i) for i in range(len(parent))])


def labels(parent):
    return np.unique(roots(parent), return_inverse=True)[1]


def columns(name):
    if name in NEW_FEATURES or name.startswith("diff_"):
        return [name + "_" + s for s in ("min", "max", "sum", "sumSq")]
    variable, leg = name.rsplit("_", 1)
    return [variable + s + "_" + leg for s in ("min", "max", "sum", "sumSq")]


def statistics(data, name):
    required = [
        name + "_count" if name in NEW_FEATURES else "Occurence",
        *columns(name),
    ]
    if any(k not in data for k in required):
        raise ValueError(f"Missing training statistics for {name}: {required}")
    count = data[name + "_count"] if name in NEW_FEATURES else data["Occurence"]
    return np.column_stack([count, *[data[c] for c in columns(name)]])


def symmetry_groups(modules, geometry, mappings, transforms):
    ids = geometry.ids
    lookup = {int(k): i for i, k in enumerate(ids)}
    compact = np.array(
        [[lookup[int(x)] for x in row] for row in modules], dtype=np.int32
    )
    base = len(ids)
    original_keys = encode(compact, base)
    order = np.argsort(original_keys)
    keys = original_keys[order]
    compact = compact[order]
    source_sign = canonical_sign(geometry.centres[compact, 2])
    assert len(np.unique(keys)) == len(keys)
    missing = {"rotation": [], "reflection": []}
    eligible = {"rotation": [], "reflection": []}
    records = []
    for mapping, transform in zip(mappings, transforms):
        transformed = mapping[compact]
        good = (transformed >= 0).all(axis=1)
        if transform["reflection"] == -1:
            good &= source_sign != 0
        target_keys = encode(transformed[good], base)
        _, present = locate(keys, target_keys)
        absent = np.unique(target_keys[~present])
        mode = "rotation" if transform["reflection"] == 1 else "reflection"
        missing[mode].append(absent)
        if transform["slope_exact"]:
            eligible[mode].append(absent)
        records.append(
            dict(
                **transform,
                mapped_triplets=int(good.sum()),
                present=int(present.sum()),
                missing=len(absent),
            )
        )
    missing = {k: np.unique(np.concatenate(v)) for k, v in missing.items()}
    eligible = {k: np.unique(np.concatenate(v)) for k, v in eligible.items()}
    universe = np.unique(np.concatenate([keys, *eligible.values()]))
    compact = decode(universe, base)
    sign = canonical_sign(geometry.centres[compact, 2])
    source_index = np.searchsorted(universe, keys)
    count = len(universe)
    parents = {
        k: np.arange(count)
        for k in (
            "rotation",
            "reflection",
            "combined",
            "rotation_xy",
            "reflection_xy",
            "combined_xy",
        )
    }
    for step, (mapping, transform) in enumerate(zip(mappings, transforms)):
        mapped = mapping[compact]
        valid = (mapped >= 0).all(axis=1)
        if transform["reflection"] == -1:
            valid &= sign != 0
        good = np.flatnonzero(valid)
        target, present = locate(universe, encode(mapped[good], base))
        left, right = good[present], target[present]
        np.testing.assert_array_equal(sign[right], sign[left] * transform["reflection"])
        mode = "rotation" if transform["reflection"] == 1 else "reflection"
        for key in (mode, "combined"):
            merge_links(parents[key], left, right)
            if transform["slope_exact"]:
                merge_links(parents[key + "_xy"], left, right)
    groups = {k: labels(v) for k, v in parents.items()}
    del parents
    sign = np.where(sign == 0, 1, sign)
    return order, source_index, compact, groups, sign
