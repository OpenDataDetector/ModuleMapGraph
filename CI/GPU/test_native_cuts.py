"""Exercise native cuts through PyMMG; prepare ROOT fixtures separately if needed."""
import argparse
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python/module_map"))


def prepare(output):
    from generate_module_map import write_maps

    output.mkdir(parents=True, exist_ok=True)
    modules = np.array([[1, 2, 3]], dtype=np.uint64)
    bounds = np.tile([-np.inf, np.inf], (1, 14, 1))
    write_maps(output / "open", modules, bounds, 1.3)
    for i in range(4):
        cut = bounds.copy()
        cut[0, 10 + i] = [1e20, 1e21]
        write_maps(output / f"reject{i}", modules, cut, 1.3)
    # Straight radial trajectory has all four coordinates exactly zero.
    bounds[0, 10:] = 0
    write_maps(output / "zero", modules, bounds, 1.3)


def run(output):
    import pymmg
    import torch

    points = np.array([[10.0, 0.0, 0.0], [20.0, 1.0, 10.0], [30.0, 3.0, 21.0]])

    def graph(name, xyz):
        builder = pymmg.GraphBuilder(str(output / name))
        result = builder.build_edge_index(
            hit_id=torch.tensor([0, 1, 2]),
            hit_module_id=torch.tensor([1, 2, 3]),
            hit_x=torch.from_numpy(xyz[:, 0].copy()),
            hit_y=torch.from_numpy(xyz[:, 1].copy()),
            hit_z=torch.from_numpy(xyz[:, 2].copy()),
            nb_hits=3,
        )
        return set(map(tuple, result.cpu().numpy().T.tolist()))

    expected = {(0, 1), (1, 2)}
    assert graph("open", points) == expected
    for i in range(4):
        assert graph(f"reject{i}", points) == set(), i
    assert (
        graph(
            "zero", np.array([[10.0, 0.0, 0.0], [20.0, 0.0, 10.0], [30.0, 0.0, 20.0]])
        )
        == expected
    )
    # Coincident transverse hits make every new coordinate invalid: fail open.
    invalid = np.array([[10.0, 0.0, 0.0], [10.0, 0.0, 0.0], [20.0, 1.0, 10.0]])
    for i in range(4):
        assert graph(f"reject{i}", invalid) == expected, i
    print(
        "GPU: four independent cuts, empty graphs, inclusive zero-width and invalid geometry passed"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare", "run"])
    p.add_argument("output", type=Path)
    args = p.parse_args()
    (prepare if args.mode == "prepare" else run)(args.output.resolve())
