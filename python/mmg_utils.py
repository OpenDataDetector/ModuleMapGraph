#***********************************************************************
#* Module Map Graph library
#* Trace reconstruction in LHC
#* copyright © 2025 CAILLOUX Sylvain
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

import torch
import torch_geometric
from torch_geometric.data import Data
from torch_geometric.data import Data as PygData

variable_name_prefix_map = {
    "x": "hit_x",
    "z": "hit_z",
    "r": "hit_r",
    "phi": "hit_phi",
    "eta": "hit_eta",
    "region": "hit_region",
    "module_id": "hit_module_id",
    "cluster_x_1": "hit_cluster_x_1",
    "cluster_y_1": "hit_cluster_y_1",
    "cluster_z_1": "hit_cluster_z_1",
    "cluster_x_2": "hit_cluster_x_2",
    "cluster_y_2": "hit_cluster_y_2",
    "cluster_z_2": "hit_cluster_z_2",
    "cluster_r_1": "hit_cluster_r_1",
    "cluster_phi_1": "hit_cluster_phi_1",
    "cluster_eta_1": "hit_cluster_eta_1",
    "cluster_r_2": "hit_cluster_r_2",
    "cluster_phi_2": "hit_cluster_phi_2",
    "cluster_eta_2": "hit_cluster_eta_2",
    "norm_x_1": "hit_norm_x_1",
    "norm_y_1": "hit_norm_y_1",
    "norm_x_2": "hit_norm_x_2",
    "norm_y_2": "hit_norm_y_2",
    "norm_z_1": "hit_norm_z_1",
    "eta_angle_1": "hit_eta_angle_1",
    "phi_angle_1": "hit_phi_angle_1",
    "eta_angle_2": "hit_eta_angle_2",
    "phi_angle_2": "hit_phi_angle_2",
    "norm_z_2": "hit_norm_z_2",
    "count_1": "hit_count_1",
    "charge_count_1": "hit_charge_count_1",
    "loc_eta_1": "hit_loc_eta_1",
    "loc_phi_1": "hit_loc_phi_1",
    "localDir0_1": "hit_localDir0_1",
    "localDir1_1": "hit_localDir1_1",
    "localDir2_1": "hit_localDir2_1",
    "lengthDir0_1": "hit_lengthDir0_1",
    "lengthDir1_1": "hit_lengthDir1_1",
    "lengthDir2_1": "hit_lengthDir2_1",
    "glob_eta_1": "hit_glob_eta_1",
    "glob_phi_1": "hit_glob_phi_1",
    "count_2": "hit_count_2",
    "charge_count_2": "hit_charge_count_2",
    "loc_eta_2": "hit_loc_eta_2",
    "loc_phi_2": "hit_loc_phi_2",
    "localDir0_2": "hit_localDir0_2",
    "localDir1_2": "hit_localDir1_2",
    "localDir2_2": "hit_localDir2_2",
    "lengthDir0_2": "hit_lengthDir0_2",
    "lengthDir1_2": "hit_lengthDir1_2",
    "lengthDir2_2": "hit_lengthDir2_2",
    "glob_eta_2": "hit_glob_eta_2",
    "glob_phi_2": "hit_glob_phi_2",
    "volume_id": "hit_volume_id",
    "layer_id": "hit_layer_id",
    "module_index": "hit_module_index",
    "weight": "hit_weight",
    "cell_count": "hit_cell_count",
    "cell_val": "hit_cell_val",
    "leta": "hit_leta",
    "lphi": "hit_lphi",
    "lx": "hit_lx",
    "ly": "hit_ly",
    "lz": "hit_lz",
    "geta": "hit_geta",
    "gphi": "hit_gphi",
    "particle_id": "track_particle_id",
    "pt": "track_particle_pt",
    "radius": "track_particle_radius",
    "primary": "track_particle_primary",
    "nhits": "track_particle_nhits",
    "pdgId": "track_particle_pdgId",
    "eta_particle": "track_particle_eta",
    "redundant_split_edges": "track_redundant_split_edges",
    "y": "edge_y",
    "truth_map": "track_to_edge_map",
    "dr": "edge_dr",
    "dphi": "edge_dphi",
    "dz": "edge_dz",
    "deta": "edge_deta",
    "phislope": "edge_phislope",
    "rphislope": "edge_rphislope",
    "scores": "edge_scores",
    "labels": "edge_track_labels",
}


def add_variable_name_prefix_in_pyg(graph):
    for key in get_pyg_data_keys(graph):
        if key in variable_name_prefix_map:
            graph[variable_name_prefix_map[key]] = graph.pop(key)
    return graph


def get_pyg_data_keys(event: Data):
    """
    Get the keys of the pyG data object.
    """
    if torch_geometric.__version__ < "2.4.0":
        return event.keys
    else:
        return event.keys()


def infer_num_nodes(graph):
    """
    Ensure the num_nodes is set properly
    """

    if "num_nodes" not in get_pyg_data_keys(graph) or graph.num_nodes is None:
        assert "hit_id" in get_pyg_data_keys(graph), "No node features found in graph"
        graph.num_nodes = graph.hit_id.shape[0]
