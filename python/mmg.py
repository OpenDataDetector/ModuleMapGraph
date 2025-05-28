#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024 COLLARD Christophe
#* copyright © 2024 CAILLOU Sylvain
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

# 3rd party imports
import time
import os
import logging
import numpy as np
import torch
from torch_geometric.data import Dataset
from tqdm import tqdm
import ctypes
from ctypes import *
import re
import warnings

from mmg_utils import (
    get_pyg_data_keys,
    add_variable_name_prefix_in_pyg,
    infer_num_nodes,
)


class MMG:
    def __init__(self, hparams):
        super().__init__()
        self.hparams = hparams

        # self.gpu_available = torch.cuda.is_available()
        # if self.gpu_available:
        #    self.device = "cuda"
        # else:
        #    self.device = "cpu"

        self.init_graph_builder()

    def init_graph_builder(self):

        # GraphBuilder = ctypes.CDLL("./build/lib/GraphBuilder.so", mode=ctypes.RTLD_GLOBAL)
        self.GraphBuilder = ctypes.CDLL(
            "install/lib64/libCuPyGraphBuilder.so",
            mode=ctypes.RTLD_GLOBAL,
        )

        # TODO: LINK TO YAML FILES
        options = (c_char_p * 12)(
            b"GraphBuilder.cu.exe",
            b"--gpu-nb-blocks=512",
            b"--gpu-nb-events=1",
            b"--gpu-core=0",
            b"--gpu-loop-unrolling=True",
            # b"--input-module-map=/sps/atlas/s/scaillou/itk/GNN4ITkTeam/sandbox/MMG/ModuleMapGraph/module_map/ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10",
            bytes("--input-module-map=" + self.hparams["module_map"], "utf-8"),
#            b"--input-strip-modules=stripModules_v00_2023-06-07.root",
#            b"--strip-hit-pair=False",
            b"--output-dir=OUTPUT_DIR_GEN",
            b"--give-true-graph=False",
            b"--save-graph-on-disk-graphml=True",
            b"--save-graph-on-disk-npz=False",
            b"--save-graph-on-disk-pyg=False",
            b"--save-graph-on-disk-csv=False",
        )

        self.GraphBuilder.GraphBuilder(len(options), options)

    def build_graphs(self, dataset):

        output_dir = os.path.join(self.hparams["output_dir"])
        os.makedirs(output_dir, exist_ok=True)

        for graph in tqdm(dataset):
            if graph is None:
                continue
            if os.path.exists(os.path.join(output_dir, f"event{graph.event_id}.pyg")):
                print(f"Graph {graph.event_id} already exists, skipping...")
                continue

            graph = self.build_graph(graph)
            if self.hparams["save-graph-on-disk"]:
                torch.save(
                    graph, os.path.join(output_dir, f"event{graph.event_id}.pyg")
                )

    def build_graph(self, graph):

        eventID = ctypes.c_char_p(bytes(graph.event_id, "utf-8"))
        hitID = graph.hit_id.numpy().astype(np.uint64)
        moduleID = graph.hit_module_id.numpy().astype(np.uint64)

        if self.hparams["precision"] == "float":
            x = graph.hit_x.numpy().astype(np.float32)
            y = graph.hit_y.numpy().astype(np.float32)
            z = graph.hit_z.numpy().astype(np.float32)
        elif self.hparams["precision"] == "double":
            x = graph.hit_x.numpy().astype(np.float64)
            y = graph.hit_y.numpy().astype(np.float64)
            z = graph.hit_z.numpy().astype(np.float64)
        else:
            raise Exception("precision must be specified by float or double")

        hitID_ptr = ctypes.cast(hitID.ctypes.data, ctypes.POINTER(ctypes.c_uint64))
        moduleID_ptr = ctypes.cast(
            moduleID.ctypes.data, ctypes.POINTER(ctypes.c_uint64)
        )

        if self.hparams["precision"] == "float":
            x_ptr = ctypes.cast(x.ctypes.data, ctypes.POINTER(ctypes.c_float))
            y_ptr = ctypes.cast(y.ctypes.data, ctypes.POINTER(ctypes.c_float))
            z_ptr = ctypes.cast(z.ctypes.data, ctypes.POINTER(ctypes.c_float))
        elif self.hparams["precision"] == "double":
            x_ptr = ctypes.cast(x.ctypes.data, ctypes.POINTER(ctypes.c_double))
            y_ptr = ctypes.cast(y.ctypes.data, ctypes.POINTER(ctypes.c_double))
            z_ptr = ctypes.cast(z.ctypes.data, ctypes.POINTER(ctypes.c_double))
        else:
            raise Exception("precision must be specified by float or double")

        size = ctypes.c_int(graph.hit_id.shape[0])
#        print("-------------------------------------------------")
#        print("eventID = ", graph.event_id)
#        print("-------------------------------------------------")
        self.GraphBuilder.build(
            eventID,
            hitID_ptr,
            moduleID_ptr,
            x_ptr,
            y_ptr,
            z_ptr,
            size,
        )

        nb_edges = self.GraphBuilder.nb_edges()

        src_malloc = torch.empty(nb_edges, dtype=torch.int)
        src_int_ptr = ctypes.cast(src_malloc.data_ptr(), ctypes.POINTER(ctypes.c_int))

#        self.GraphBuilder.ACORN_edge_source_cpu(src_int_ptr)
#        src = self.as_vector(src_int_ptr, nb_edges, torch.int)

#        dst_malloc = torch.empty(nb_edges, dtype=torch.int)
#        dst_int_ptr = ctypes.cast(dst_malloc.data_ptr(), ctypes.POINTER(ctypes.c_int))

#        self.GraphBuilder.ACORN_edge_target_cpu(dst_int_ptr)
#        dst = self.as_vector(dst_int_ptr, nb_edges, torch.int)

#        edge_index = torch.cat(
#            (
#                src.reshape(1, -1),
#                dst.reshape(1, -1),
#            ),
#            dim=0,
#        )

#        graph.edge_index = edge_index
#        print(
#            "----------------------------------------------------------------------------------------"
#        )
#        print("graph.edge_index = ", graph.edge_index)
#        print("graph.edge_index.shape = ", graph.edge_index.shape)
#        print(
#            "----------------------------------------------------------------------------------------"
#        )

        # Test de déplacement vers GPU vers CPU
        # graph.edge_index.to("cuda")
        # graph.edge_index.to("cpu")

        return graph

    def as_vector(self, pointer, size, torch_type):
        arr = (pointer._type_ * size).from_address(ctypes.addressof(pointer.contents))
        return torch.frombuffer(arr, dtype=torch_type).view(size)


class EventDataset(Dataset):
    """
    The custom default GNN dataset to load graphs off the disk
    """

    def __init__(
        self,
        input_dir,
        num_events=None,
        hparams=None,
        transform=None,
        pre_transform=None,
        pre_filter=None,
        **kwargs,
    ):
        super().__init__(input_dir, transform, pre_transform, pre_filter)

        self.input_dir = input_dir
        self.hparams = hparams
        self.num_events = num_events

        self.evt_ids = self.find_evt_ids()

    def len(self):
        return len(self.evt_ids)

    def get(self, idx):
        event_file_root_name = f"event{self.evt_ids[idx]}"
#        print("event_file_root_name = ", event_file_root_name)
        if self.hparams.get("event_prefix"):
            event_file_root_name = (
                f"{self.hparams['event_prefix']}_{event_file_root_name}"
            )

        event_path = os.path.join(self.input_dir, event_file_root_name)

        graph_path = (
            f"{event_path}-graph.pyg"
            if os.path.exists(f"{event_path}-graph.pyg")
            else f"{event_path}.pyg"
        )
        if not os.path.exists(graph_path) or self.evt_ids[idx] in [
            # "000002042",
            # "000002234",
            # "000002348",
            # "000004801",
            # "000007074",
            # "000008849",
            # ----
            # "000000027",
            # "000001177",
            # "000001192",
            # "000001852",
            # "000001951",
            # "000001967",
            # "000002152",
            # "000002162",
            # ----
            # "000001160",
            # "000001645",
            # "000002042",
            # "000002119",
            # "000002234",
            # "000002269",
            # "000002348",
            # "000004801",
            # "000007074",
            # "000008849",
            # ----,
            # "000001177",
            # "000001192",
            # "000001852",
            # "000001951",
            # "000001967",
            # "000002152",
            # "000002259",
            # "000002269",
            # "000002300",
            # "000002359",
            # "000004833",
            # "000008814",
        ]:
            graph = None
        else:
            graph = torch.load(graph_path)
            graph = self.preprocess_graph(graph)

        return graph

    def preprocess_graph(self, graph):
        """Preprocess the PyG graph before returning it."""
        if (not self.hparams.get("variable_with_prefix")) or self.hparams.get(
            "add_variable_name_prefix_in_pyg"
        ):
            graph = add_variable_name_prefix_in_pyg(graph)
        infer_num_nodes(graph)
        self.scale_features(graph)
        return graph

    def find_evt_ids(self):
        """
        Returns a list of all event ids, which are the numbers in filenames that end in .csv and .pyg
        """

        input_data_dir = self.input_dir
        all_files = os.listdir(input_data_dir) if os.path.isdir(input_data_dir) else []
        all_files = [f for f in all_files if f.endswith(".pyg")]
        all_event_ids = sorted(
            list({re.findall("[0-9]+", file)[-1] for file in all_files})
        )
        print(all_event_ids)

        if len(all_event_ids) == 0:
            warnings.warn(f"No events found in {self.input_dir}")

        if self.num_events is not None:
            assert self.num_events <= len(
                all_event_ids
            ), f"Requested {self.num_events} events, but only found {len(all_event_ids)} in {self.input_dir}/{self.data_name}"
            all_event_ids = all_event_ids[: self.num_events]

        # Check that events are present for the requested filetypes
        if self.hparams.get("event_prefix"):
            prefix = self.hparams["event_prefix"] + "_"
        else:
            prefix = ""

        pyg_event_ids = [
            evt_id
            for evt_id in all_event_ids
            if f"{prefix}event{evt_id}-graph.pyg" in all_files
            or f"{prefix}event{evt_id}.pyg" in all_files
        ]

        print(pyg_event_ids)
        return pyg_event_ids

    def scale_features(self, graph):
        """
        Handle feature scaling for the graph
        """

        if (
            self.hparams is not None
            and "node_scales" in self.hparams.keys()
            and "node_features" in self.hparams.keys()
        ):
            assert isinstance(
                self.hparams["node_scales"], list
            ), "Feature scaling must be a list of ints or floats"
            for i, feature in enumerate(self.hparams["node_features"]):
                assert feature in get_pyg_data_keys(
                    graph
                ), f"Feature {feature} not found in graph"
                graph[feature] = graph[feature] / self.hparams["node_scales"][i]

    def unscale_features(self, graph):
        """
        Unscale features when doing prediction
        """

        if (
            self.hparams is not None
            and "node_scales" in self.hparams.keys()
            and "node_features" in self.hparams.keys()
        ):
            assert isinstance(
                self.hparams["node_scales"], list
            ), "Feature scaling must be a list of ints or floats"
            for i, feature in enumerate(self.hparams["node_features"]):
                assert feature in get_pyg_data_keys(
                    graph
                ), f"Feature {feature} not found in graph"
                graph[feature] = graph[feature] * self.hparams["node_scales"][i]


if __name__ == "__main__":
    hparams = {
#        "input_dir": "/scratch_ssd/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24_BUGGED/ttbar_uncorr/pu200/v5/feature_store/valset",
#        "input_dir": "/scratch_ssd/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/v9/ttbar_uncorr/pu200/dead_modules/whole_itk/nominal/feature_store/valset",
#        "input_dir": "/scratch_ssd/l2it/atlas/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24_BUGGED/ttbar_uncorr/pu200/v5/feature_store/trainset",
#        "input_dir": "/sps/atlas/a/avallier/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/acorn_outputs/v9/feature_store/ttbar_uncorr/pu200/valset",
        "input_dir": "/scratch_ssd/collard/valset",
#        "module_map": "/scratch_ssd/chcollar/Tracking/ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10",
#        "module_map": "/sps/l2it/collard/Tracking/MM2024/ModuleMap_closest_all_dr_rel24_89809evts_double.tol1e-10",
        "module_map": "/scratch_ssd/collard/MM.v9/ModuleMap_rel24_ttbar_v9_89809evts_tol1e-10",
#        "module_map": "/sps/atlas/a/avallier/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/module_maps/v9/ModuleMap_rel24_ttbar_v9_89809evts_tol1e-10",
#        "module_map": "/sps/atlas/a/avallier/itk/GNN4ITkTeam/data/ATLAS-P2-RUN4-03-00-00_Rel.24/module_maps/v9/ModuleMap_rel24_ttbar_v9_89809evts_cleaned_mean_rms_replaced_tol1e-10",
        "precision": "double",
#        "event_prefix": "ttbar_uncorr_pu200_dumpv5_acorn2.0.0",
        "event_prefix": "ttbar_uncorr_pu200_v9",
#        "event_prefix": "",
        "output_dir": "./OUTPUT_DIR",
        "save-graph-on-disk": False,
    }
    print(hparams)

    data = EventDataset(input_dir=hparams["input_dir"], num_events=1000, hparams=hparams)

    mmg_ = MMG(hparams=hparams)

    mmg_.build_graphs(data)
