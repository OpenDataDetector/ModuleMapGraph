# ***********************************************************************
# * Module Map Graph library
# * Track reconstruction for HEP
# * copyright © 2024,2025 COLLARD Christophe
# * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
# *
# * This Source Code Form is subject to the terms of the Mozilla Public
# * License, v. 2.0. If a copy of the MPL was not distributed with this
# * file, You can obtain one at https://mozilla.org/MPL/2.0/.
# ***********************************************************************/

import os
from pathlib import Path
from tqdm import tqdm
import csv
import numpy as np
import ctypes
from ctypes import *
from numba import cuda
import numpy as np
import torch
from math import prod
import cupy
from cupy.cuda.memory import MemoryPointer, UnownedMemory

from torch_geometric.data import Dataset

from mmg_utils import (
    load_datafiles_in_dir,
    handle_hard_cuts,
    handle_weighting,
    add_variable_name_prefix_in_pyg,
    infer_num_nodes,
)

# extract EdgeLayerConnector function pointers in the shared object EdgeLayerConnector.so
EdgeLayerConnector = ctypes.CDLL(
    # "install/lib64/libCuPyEdgeLayerConnector.so", mode=ctypes.RTLD_GLOBAL
    "install/lib64/libModuleMapGraphCuPyEdgeLayerConnector.so",
    mode=ctypes.RTLD_GLOBAL,
)

# convenient python wrapper for __cuda_sum
# it does all job with types convertation
# from python ones to C++ ones

# testing, sum of two arrays of ones and output head part of resulting array


# It additionally needs the ctypes type as torch type
def as_tensor(pointer, shape, torch_type):
    arr = (pointer._type_ * prod(shape)).from_address(
        ctypes.addressof(pointer.contents)
    )
    return torch.frombuffer(arr, dtype=torch_type).view(*shape)


def as_vector(pointer, size, torch_type):
    arr = (pointer._type_ * size).from_address(ctypes.addressof(pointer.contents))
    return torch.frombuffer(arr, dtype=torch_type).view(size)


def trim_trailing_zeros(seq: torch.Tensor):
    """
    Remove zero at the end of a 1D tensor
    """
    # Cherche le dernier index non nul
    non_zero = (seq != 0).nonzero(as_tuple=True)[0]
    if len(non_zero) == 0:
        return seq[:0]  # tout était zéro
    last_idx = non_zero[-1].item() + 1
    return seq[:last_idx]


def write_tracks(tracks, path):
    with open(path, "w") as f:
        for t in tracks:
            # Conversion en liste Python pour sérialisation
            values = t.tolist()
            line = " ".join(str(v) for v in values)
            f.write(line + "\n")
    # _delimiter = ","
    # with open(path, "w", newline="") as f:
    #    csv.writer(f, delimiter=_delimiter).writerows(tracks)


class EdgeLayerConnector:
    def __init__(self, hparams):
        self.init_edge_layer_connector(hparams)
        self.hparams = hparams
        self.event_prefix = hparams.get("event_prefix", "")
        if self.event_prefix != "":
            self.event_prefix += "_"

    def init_edge_layer_connector(self, hparams):
        self.EdgeLayerConnector = ctypes.CDLL(
            "install/lib64/libModuleMapGraphCuPyEdgeLayerConnector.so",
            mode=ctypes.RTLD_GLOBAL,
        )
        options = (c_char_p * 9)(
            b"EdgeLayerConnector.cu.exe",
            bytes("--gpu-nb-blocks=" + hparams["gpu_nb_blocks"], "utf-8"),
            bytes("--gpu-core=" + hparams["gpu_core"], "utf-8"),
            bytes(
                "--edge-layer-connector-min-hits="
                + hparams["edge_layer_connector_min_hits"],
                "utf-8",
            ),
            bytes(
                "--max-hits-per-track="
                + hparams["edge_layer_connector_max_hits_per_track"],
                "utf-8",
            ),
            bytes(
                "--edge-layer-connector-weights-cut="
                + hparams["edge_layer_connector_weights_cut"],
                "utf-8",
            ),
            b"--input-dir=/tmp",
            b"--input-filename-pattern=csv",
            bytes("--output-dir=" + hparams["stage_dir"], "utf-8"),
        )
        self.EdgeLayerConnector.EdgeLayerConnector(len(options), options)

    def build_tracks(self, dataset, data_name):
        output_dir = os.path.join(self.hparams["stage_dir"], data_name)
        os.makedirs(output_dir, exist_ok=True)

#        print(f"Saving tracks to {output_dir}")

        for event in tqdm(dataset, desc=f"Reconstructing tracks for {data_name} data"):
            print(event.event_id[0])
            if (event != None and (event.event_id[0] not in ['000002747', '000002983', '000008753', '000009694'])) : #, '000002983', '000007859', '000008753', '000009694', '000009825']) :
#            if (event != None):#  and (event.event_id[0] not in ['000002747', '000002983', '000007859', '000008753', '000009694', '000009825']) :
#           if (event != None):0
#                print(event.event_id)
                tracks = self._build_tracks_one_evt(event, output_dir=output_dir)
    #            print("(2) tracks[0]:", tracks[0])
                if self.hparams.get("save_tracks_on_disk", True):
                    self.save_tracks(
                        event,
                        tracks,
                        output_dir,
                    )
                    # write_tracks(
                    #    tracks,
                    #    os.path.join(output_dir, f"event{event.event_id}_tracks.txt"),
                    # )
                self.EdgeLayerConnector.Destructor();

    def _build_tracks_one_evt(self, graph, output_dir):
        vertices = graph.hit_id.numpy().astype(np.int32)
        edges_source = graph.edge_index[0].numpy().astype(np.int32)
        edges_target = graph.edge_index[1].numpy().astype(np.int32)
        edges_weight = graph.edge_scores.numpy().astype(np.float64)
        nb_vertices = len(vertices)
        nb_edges = len(edges_source)

        vertices_ptr = ctypes.cast(vertices.ctypes.data, ctypes.POINTER(ctypes.c_int))
        edges_source_ptr = ctypes.cast(
            edges_source.ctypes.data, ctypes.POINTER(ctypes.c_int)
        )
        edges_target_ptr = ctypes.cast(
            edges_target.ctypes.data, ctypes.POINTER(ctypes.c_int)
        )
        edges_weight_ptr = ctypes.cast(
            edges_weight.ctypes.data, ctypes.POINTER(ctypes.c_double)
        )

        self.EdgeLayerConnector.build_graph(
            vertices_ptr,
            nb_vertices,
            edges_source_ptr,
            edges_target_ptr,
            edges_weight_ptr,
            nb_edges,
        )

        self.EdgeLayerConnector.build_tracks()
        self.EdgeLayerConnector.filter()
        nb_tracks = self.EdgeLayerConnector.nb_tracks()

        v = torch.empty(nb_tracks, dtype=torch.int)
        nb_hits_ptr = ctypes.cast(v.data_ptr(), ctypes.POINTER(ctypes.c_int))
        self.EdgeLayerConnector.nb_hits_per_track(nb_hits_ptr)
        nb_hits_py = as_vector(nb_hits_ptr, nb_tracks, torch.int)

        max_hits_per_track = self.EdgeLayerConnector.max_hits_per_track()
#        print(
#            f"Number of tracks found: {nb_tracks} with max hits per track = {max_hits_per_track}"
#        )
        w = torch.empty(nb_tracks * max_hits_per_track, dtype=torch.int)
        tracks_ptr = ctypes.cast(w.data_ptr(), ctypes.POINTER(ctypes.c_int))
        self.EdgeLayerConnector.tracks(tracks_ptr)
        tracks_py = as_vector(tracks_ptr, nb_tracks * max_hits_per_track, torch.int)

        tracks = torch.split(tracks_py, max_hits_per_track)

        tracks = [
            trim_trailing_zeros(track).numpy().astype(np.int32) for track in tracks
        ]
#        print("(1) tracks[0]:", tracks[0])
        return tracks

    def save_tracks(self, graph, tracks, output_dir):
        tracks_dir = os.path.join(
            self.hparams["stage_dir"], f"{os.path.basename(output_dir)}_tracks"
        )
        os.makedirs(tracks_dir, exist_ok=True)

        if self.hparams.get("save_tracks_as_csv", True):
            _delimiter = ","
            filename = self.event_prefix
            if self.hparams.get("athena_csv_format", True):
                # In Athena, the GNNTrackReader needs CSV track file with the following name : "<prefix>_RUNNUMBER_EVTNUMBER.csv".
                # By default, the <prefix> is set to "track" in Athena, so if you want to produce track files with the equivalent filename, set 'event_prefix' in yaml config file to : "track_RUNNUMBER".
                # If you want to use a specific prefix, you have to define it in both ACORN and Athena as follows:
                # in ACORN yaml config file with 'event_prefix' : "<any_prefix_you_want>_RUNNUMBER" (The run number is mandatory, otherwise it will not work in Athena.)
                # in Athena with 'csvPrefix' : "<any_prefix_you_want>" (without the RUNNUMBER, it is already handled by Athena.)

                filename += f"{graph.event_id[0].lstrip('0')}.csv"
            else:
                filename += f"event{graph.event_id[0]}.csv"
        else:
            _delimiter = " "
            filename = f"{self.event_prefix}event{graph.event_id[0]}.txt"

        output_file = os.path.join(tracks_dir, filename)
#        print("tracks[0]:", tracks[0])
        with open(output_file, "w") as f:
            csv.writer(f, delimiter=_delimiter).writerows(tracks)

    def __del__(self):  # destructor
        self.EdgeLayerConnector.Destructor()


class GraphDataset(Dataset):
    """
    The custom default GNN dataset to load graphs off the disk
    """

    def __init__(
        self,
        input_dir,
        data_name=None,
        num_events=None,
        stage="fit",
        hparams=None,
        transform=None,
        pre_transform=None,
        pre_filter=None,
    ):
        super().__init__(input_dir, transform, pre_transform, pre_filter)

        self.input_dir = input_dir
        self.data_name = data_name
        self.hparams = hparams
        self.num_events = num_events
        self.stage = stage

        self.input_paths = load_datafiles_in_dir(
            self.input_dir, self.data_name, self.num_events
        )
        self.input_paths.sort()  # We sort here for reproducibility

    def len(self):
        return len(self.input_paths)

    def get(self, idx):
        event_path = self.input_paths[idx]
        #print(Path(event_path).stem.lstrip('event').lstrip('0') + ".csv")
        if os.path.isfile(os.path.join(self.hparams["stage_dir"], "valset_tracks", Path(event_path).stem.lstrip('event').lstrip('0') + ".csv")):
            #print(f"Tracks for event {event_path} already exist. Skipping...")
            return None
        event = torch.load(
            event_path, map_location=torch.device("cpu"), weights_only=False
        )
        self.preprocess_event(event)

        # return (event, event_path) if self.stage == "predict" else event
        return event

    def preprocess_event(self, event):
        """
        Process event before it is used in training and validation loops
        """
        if (not self.hparams.get("variable_with_prefix")) or self.hparams.get(
            "add_variable_name_prefix_in_pyg"
        ):
            event = add_variable_name_prefix_in_pyg(event)
        infer_num_nodes(event)
        self.apply_hard_cuts(event)
        self.construct_weighting(event)
        self.handle_edge_list(event)

    def apply_hard_cuts(self, event):
        """
        Apply hard cuts to the event. This is implemented by
        1. Finding which true edges are from tracks that pass the hard cut.
        2. Pruning the input graph to only include nodes that are connected to these edges.
        """

        if (
            self.hparams is not None
            and "hard_cuts" in self.hparams.keys()
            and self.hparams["hard_cuts"]
        ):
            assert isinstance(
                self.hparams["hard_cuts"], dict
            ), "Hard cuts must be a dictionary"
            handle_hard_cuts(event, self.hparams["hard_cuts"])

    def construct_weighting(self, event):
        """
        Construct the weighting for the event
        """

        assert event.edge_y.shape[0] == event.edge_index.shape[1], (
            f"Input graph has {event.edge_index.shape[1]} edges, but"
            f" {event.edge_y.shape[0]} truth labels"
        )

        if self.hparams is not None and "weighting" in self.hparams.keys():
            assert isinstance(self.hparams["weighting"], list) & isinstance(
                self.hparams["weighting"][0], dict
            ), "Weighting must be a list of dictionaries"
            event.edge_weights = handle_weighting(event, self.hparams["weighting"])
        else:
            event.edge_weights = torch.ones_like(event.edge_y, dtype=torch.float32)

    def handle_edge_list(self, event):
        pass


if __name__ == "__main__":

    hparams = {
#        "input_dir": "/scratch_ssd/wguerin/gnn4itk/ATLAS-P2-RUN4-03-00-00/v9/ttbar_uncorr_pu200/nominal/meanrms/gnn/valset",
#        "input_dir": "/sps/atlas.new/w/wguerin/phd/workplace/run/gnn4itk/pub_note/data/v9/ATLAS-P2-RUN4-03-00-00/ttbar_eft_pu200/nominal/meanrms/relaxed_cuts/acorn_stages/edge_classifier_stage/datasets/valset",
        "input_dir": "/scratch_ssd/data/gnn4itk/CTD25/v9/ATLAS-P2-RUN4-03-00-00/ttbar_eft_pu200/nominal/meanrms/relaxed_cuts/acorn_stages/edge_classifier_stage/datasets/valset",
        "gpu_nb_blocks": "1024",
        "gpu_core": "0",
        "edge_layer_connector_min_hits": "5",
        "edge_layer_connector_max_hits_per_track": "30",
        "edge_layer_connector_weights_cut": "0.01",
#        "stage_dir": "./OUTPUT_DIR_TRACKS",
        "stage_dir": "/scratch_ssd/collard/OUTPUT_DIR_TRACKS_WARREN_7",
        "save-graph-on-disk": True,
    }

#    print("hparams = ", hparams)

    data = GraphDataset(input_dir=hparams["input_dir"], num_events=10000, hparams=hparams)
#    data = GraphDataset(input_dir=hparams["input_dir"], num_events=10000, hparams=hparams)
    print("Number of graphs in the dataset = ", len(data))

    edge_layer_connector = EdgeLayerConnector(hparams)
    edge_layer_connector.build_tracks(data, data_name="valset")

