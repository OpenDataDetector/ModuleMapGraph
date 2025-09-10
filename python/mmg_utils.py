# ***********************************************************************
# * Module Map Graph library
# * Track reconstruction for HEP
# * copyright © 2025 CAILLOU Sylvain
# * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
# *
# * This Source Code Form is subject to the terms of the Mozilla Public
# * License, v. 2.0. If a copy of the MPL was not distributed with this
# * file, You can obtain one at https://mozilla.org/MPL/2.0/.
# ***********************************************************************/

from pathlib import Path
import os
import warnings

import torch
import torch_geometric
from torch_geometric.data import Data
from torch_geometric.data import Data as PygData
from enum import Enum
from torch_scatter import scatter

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


def load_datafiles_in_dir(input_dir, data_name=None, data_num=None):
    if data_name is not None:
        input_dir = os.path.join(input_dir, data_name)

    data_files = [str(path) for path in Path(input_dir).rglob("*.pyg")][:data_num]
    if len(data_files) == 0:
        warnings.warn(f"No data files found in {input_dir}")
    if data_num is not None:
        assert len(data_files) == data_num, (
            f"Number of data files found ({len(data_files)}) is less than the number"
            f" requested ({data_num})"
        )

    return data_files


def handle_hard_cuts(event: PygData, hard_cuts_config: dict):
    """
    Given set of cut config, remove edges that do not pass the cuts.
    """
    true_track_mask = torch.ones_like(event.track_to_edge_map, dtype=torch.bool)

    for condition_key, condition_val in hard_cuts_config.items():
        assert condition_key in get_pyg_data_keys(
            event
        ), f"Condition key {condition_key} not found in event keys {get_pyg_data_keys(event)}"
        condition_lambda = get_condition_lambda(condition_key, condition_val)
        value_mask = condition_lambda(event)
        true_track_mask = true_track_mask * value_mask

    graph_mask = torch.isin(
        event.edge_index, event.track_edges[:, true_track_mask]
    ).all(0)
    remap_from_mask(event, graph_mask)

    for edge_key in get_pyg_data_keys(event):
        if (
            isinstance(event[edge_key], torch.Tensor)
            and get_variable_type(edge_key) == VariableType.EDGE_LIKE
        ):
            event[edge_key] = event[edge_key][..., graph_mask]

    for track_feature in get_pyg_data_keys(event):
        if (
            isinstance(event[track_feature], torch.Tensor)
            and get_variable_type(track_feature) == VariableType.TRACK_LIKE
        ):
            event[track_feature] = event[track_feature][..., true_track_mask]


def get_weight_mask(event, weight_conditions):
    graph_mask = torch.ones_like(event.edge_y)

    for condition_key, condition_val in weight_conditions.items():
        assert condition_key in get_pyg_data_keys(
            event
        ), f"Condition key {condition_key} not found in event keys {get_pyg_data_keys(event)}"
        condition_lambda = get_condition_lambda(condition_key, condition_val)
        value_mask = condition_lambda(event)
        graph_mask = graph_mask * map_tensor_handler(
            value_mask,
            output_type=VariableType.EDGE_LIKE,
            input_type=get_variable_type(condition_key),
            num_nodes=event.num_nodes,
            edge_index=event.edge_index,
            truth_map=event.track_to_edge_map,
        )

    return graph_mask


def handle_weighting(event, weighting_config):
    """
    Take the specification of the weighting and convert this into float values. The default is:
    - True edges have weight 1.0
    - Negative edges have weight 1.0

    The weighting_config can be used to change this behaviour. For example, we might up-weight target particles - that is edges that pass:
    - y == 1
    - primary == True
    - pt > 1 GeV
    - etc. As desired.

    We can also down-weight (i.e. mask) edges that are true, but not of interest. For example, we might mask:
    - y == 1
    - primary == False
    - pt < 1 GeV
    - etc. As desired.
    """

    # Set the default values, which will be overwritten if specified in the config
    weights = torch.zeros_like(event.edge_y, dtype=torch.float)
    weights[event.edge_y == 0] = 1.0

    for weight_spec in weighting_config:
        weight_val = weight_spec["weight"]
        weights[get_weight_mask(event, weight_spec["conditions"])] = weight_val

    return weights


def get_condition_lambda(condition_key, condition_val):
    condition_dict = {
        "is": lambda event: event[condition_key] == condition_val,
        "is_not": lambda event: event[condition_key] != condition_val,
        "in": lambda event: torch.isin(
            event[condition_key],
            torch.tensor(condition_val[1], device=event[condition_key].device),
        ),
        "not_in": lambda event: ~torch.isin(
            event[condition_key],
            torch.tensor(condition_val[1], device=event[condition_key].device),
        ),
        "within": lambda event: (condition_val[1][0] <= event[condition_key].float())
        & (event[condition_key].float() <= condition_val[1][1]),
        "not_within": lambda event: ~(
            (condition_val[1][0] <= event[condition_key].float())
            & (event[condition_key].float() <= condition_val[1][1])
        ),
    }

    if isinstance(condition_val, bool):
        return lambda event: event[condition_key] == condition_val
    elif isinstance(condition_val, list) and not isinstance(condition_val[0], str):
        return lambda event: (condition_val[0] <= event[condition_key].float()) & (
            event[condition_key].float() <= condition_val[1]
        )
    elif isinstance(condition_val, list):
        return condition_dict[condition_val[0]]
    else:
        raise ValueError(f"Condition {condition_val} not recognised")


class VariableType(Enum):
    NODE_LIKE = "node-like"
    EDGE_LIKE = "edge-like"
    TRACK_LIKE = "track-like"
    OTHER = "other"


def get_variable_type(variable_name: str):
    if variable_name.startswith("hit_"):
        return VariableType.NODE_LIKE
    elif variable_name.startswith("edge_"):
        return VariableType.EDGE_LIKE
    elif variable_name.startswith("track_"):
        return VariableType.TRACK_LIKE
    else:
        return VariableType.OTHER


def map_tensor_handler(
    input_tensor: torch.Tensor,
    output_type: VariableType,
    input_type: VariableType,
    truth_map: torch.Tensor = None,
    edge_index: torch.Tensor = None,
    track_edges: torch.Tensor = None,
    num_nodes: int = None,
    num_edges: int = None,
    num_track_edges: int = None,
    aggr: str = None,
):
    """
    A general function to handle arbitrary maps of one tensor type to another
    Types are "node-like", "edge-like" and "track-like".
    - node-like: The input tensor is of the same size as the 
        number of nodes in the graph
    - edge-like: The input tensor is of the same size as the 
        number of edges in the graph, that is, the *constructed* graph
    - track-like: The input tensor is of the same size as the 
        number of true track edges in the event, that is, the *truth* graph

    To visualize:
                    (n)
                     ^
                    / \
      edge_to_node /   \ track_to_node
                  /     \
                 /       \
                /         \
               /           \
              /             \
node_to_edge /               \ node_to_track
            /                 \
           v     edge_to_track v
          (e) <-------------> (t)
            track_to_edge

    Args:
        input_tensor (torch.Tensor): The input tensor to be mapped
        output_type (str): The type of the output tensor. 
            One of "node-like", "edge-like" or "track-like"
        input_type (str, optional): The type of the input tensor. 
            One of "node-like", "edge-like" or "track-like". Defaults to None,
            and will try to infer the type from the input tensor, if num_nodes
            and/or num_edges are provided.
        truth_map (torch.Tensor, optional): The truth map tensor. 
            Defaults to None. Used for mappings to/from track-like tensors.
        num_nodes (int, optional): The number of nodes in the graph. 
            Defaults to None. Used for inferring the input type.
        num_edges (int, optional): The number of edges in the graph. 
            Defaults to None. Used for inferring the input type.
        num_track_edges (int, optional): The number of track edges in the graph 
            Defaults to None. Used for inferring the input type.
    """

    if num_track_edges is None and truth_map is not None:
        num_track_edges = truth_map.shape[0]
    if num_track_edges is None and track_edges is not None:
        num_track_edges = track_edges.shape[1]
    if num_edges is None and edge_index is not None:
        num_edges = edge_index.shape[1]
    if input_type == output_type:
        return input_tensor

    input_args = {
        "truth_map": truth_map,
        "edge_index": edge_index,
        "track_edges": track_edges,
        "num_nodes": num_nodes,
        "num_edges": num_edges,
        "num_track_edges": num_track_edges,
        "aggr": aggr,
    }

    mapping_functions = {
        (VariableType.NODE_LIKE, VariableType.EDGE_LIKE): map_nodes_to_edges,
        (VariableType.EDGE_LIKE, VariableType.NODE_LIKE): map_edges_to_nodes,
        (VariableType.NODE_LIKE, VariableType.TRACK_LIKE): map_nodes_to_tracks,
        (VariableType.TRACK_LIKE, VariableType.NODE_LIKE): map_tracks_to_nodes,
        (VariableType.EDGE_LIKE, VariableType.TRACK_LIKE): map_edges_to_tracks,
        (VariableType.TRACK_LIKE, VariableType.EDGE_LIKE): map_tracks_to_edges,
    }
    if (input_type, output_type) not in mapping_functions:
        raise ValueError(f"Mapping from {input_type} to {output_type} not supported")

    return mapping_functions[(input_type, output_type)](input_tensor, **input_args)


def map_nodes_to_edges(
    nodelike_input: torch.Tensor, edge_index: torch.Tensor, aggr: str = None, **kwargs
):
    """
    Map a node-like tensor to an edge-like tensor. If the aggregation is None, this is simply done by sending node values to the edges, thus returning a tensor of shape (2, num_edges).
    If the aggregation is not None, the node values are aggregated to the edges, and the resulting tensor is of shape (num_edges,).
    """

    if aggr is None:
        return nodelike_input[edge_index]

    edgelike_tensor = nodelike_input[edge_index]
    torch_aggr = getattr(torch, aggr)
    return torch_aggr(edgelike_tensor, dim=0)


def map_edges_to_nodes(
    edgelike_input: torch.Tensor,
    edge_index: torch.Tensor,
    aggr: str = None,
    num_nodes: int = None,
    **kwargs,
):
    """
    Map an edge-like tensor to a node-like tensor. If the aggregation is None, this is simply done by sending edge values to the nodes, thus returning a tensor of shape (num_nodes,).
    If the aggregation is not None, the edge values are aggregated to the nodes at the destination node (edge_index[1]), and the resulting tensor is of shape (num_nodes,).
    """

    if num_nodes is None:
        num_nodes = int(edge_index.max().item() + 1)

    if aggr is None:
        nodelike_output = torch.zeros(
            num_nodes, dtype=edgelike_input.dtype, device=edgelike_input.device
        )
        nodelike_output[edge_index] = edgelike_input
        return nodelike_output

    return scatter(
        edgelike_input, edge_index[1], dim=0, dim_size=num_nodes, reduce=aggr
    )


def map_nodes_to_tracks(
    nodelike_input: torch.Tensor, track_edges: torch.Tensor, aggr: str = None, **kwargs
):
    """
    Map a node-like tensor to a track-like tensor. If the aggregation is None, this is simply done by sending node values to the tracks, thus returning a tensor of shape (2, num_track_edges).
    If the aggregation is not None, the node values are aggregated to the tracks, and the resulting tensor is of shape (num_track_edges,).
    """

    if aggr is None:
        return nodelike_input[track_edges]

    tracklike_tensor = nodelike_input[track_edges]
    torch_aggr = getattr(torch, aggr)
    return torch_aggr(tracklike_tensor, dim=0)


def map_tracks_to_nodes(
    tracklike_input: torch.Tensor,
    track_edges: torch.Tensor,
    aggr: str = None,
    num_nodes: int = None,
    **kwargs,
):
    """
    Map a track-like tensor to a node-like tensor. If the aggregation is None, this is simply done by sending track values to the nodes, thus returning a tensor of shape (num_nodes,).
    If the aggregation is not None, the track values are aggregated to the nodes at the destination node (track_edges[1]), and the resulting tensor is of shape (num_nodes,).
    """

    if num_nodes is None:
        num_nodes = int(track_edges.max().item() + 1)

    if aggr is None:
        nodelike_output = torch.zeros(
            num_nodes, dtype=tracklike_input.dtype, device=tracklike_input.device
        )
        nodelike_output[track_edges] = tracklike_input
        return nodelike_output

    return scatter(
        tracklike_input.repeat(2),
        torch.cat([track_edges[0], track_edges[1]]),
        dim=0,
        dim_size=num_nodes,
        reduce=aggr,
    )


def map_tracks_to_edges(
    tracklike_input: torch.Tensor,
    truth_map: torch.Tensor,
    num_edges: int = None,
    **kwargs,
):
    """
    Map an track-like tensor to a edge-like tensor. This is done by sending the track value through the truth map, where the truth map is >= 0. Note that where truth_map == -1,
    the true edge has not been constructed in the edge_index. In that case, the value is set to NaN.
    """

    if num_edges is None:
        num_edges = int(truth_map.max().item() + 1)
    edgelike_output = torch.zeros(
        num_edges, dtype=tracklike_input.dtype, device=tracklike_input.device
    )
    if num_edges == 0:
        return edgelike_output
    edgelike_output[truth_map[truth_map >= 0]] = tracklike_input[truth_map >= 0]
    edgelike_output[truth_map[truth_map == -1]] = float("nan")
    return edgelike_output


def map_edges_to_tracks(
    edgelike_input: torch.Tensor, truth_map: torch.Tensor, **kwargs
):
    """
    TODO: Implement this. I don't think it is a meaningful operation, but it is needed for completeness.
    """
    raise NotImplementedError(
        "This is not a meaningful operation, but it is needed for completeness"
    )


def remap_from_mask(event, edge_mask):
    """
    Takes a mask applied to the edge_index tensor, and remaps the truth_map tensor indices to match.
    """

    truth_map_to_edges = torch.ones(edge_mask.shape[0], dtype=torch.long) * -1
    truth_map_to_edges[event.track_to_edge_map[event.track_to_edge_map >= 0]] = (
        torch.arange(event.track_to_edge_map.shape[0])[event.track_to_edge_map >= 0]
    )
    truth_map_to_edges = truth_map_to_edges[edge_mask]

    new_map = torch.ones(event.track_to_edge_map.shape[0], dtype=torch.long) * -1
    new_map[truth_map_to_edges[truth_map_to_edges >= 0]] = torch.arange(
        truth_map_to_edges.shape[0]
    )[truth_map_to_edges >= 0]
    event.track_to_edge_map = new_map.to(event.track_to_edge_map.device)


def map_to_edges(event):
    """
    A function that takes any event and maps edges to track-like tensors
    """

    edge_mask = event.edge_mask
    truth_map = event.truth_map
    edge_index = event.edge_index
    edge_attr = event.edge_attr
    x = event.x

    # First, we need to remap the truth map to match the edge mask
    remap_from_mask(event, edge_mask)

    # Now, we can map the nodes to the edges
    x = map_nodes_to_edges(x, edge_index, aggr="mean")
    edge_attr = map_nodes_to_edges(edge_attr, edge_index, aggr="mean")

    # Now, we can map the tracks to the edges
    x = map_tracks_to_edges(x, truth_map)
    edge_attr = map_tracks_to_edges(edge_attr, truth_map)

    event.x = x
    event.edge_attr = edge_attr

    return event


def get_directed_prediction(event: Data, edge_pred, edge_index):
    """Apply score cut on edge_index of a totally bidirectional graph, i.e. every edge is repeated
    in the graph

    Args:
        event (_type_): _description_
        scores (_type_): _description_
        score_cut (_type_): _description_
        edge_index: must be sorted by distance
    """
    num_edges = edge_pred.shape[0]

    # sort edge index by the node id of source node
    inner_sorted_indices = torch.argsort(edge_index[1])

    # rearrange prediction and edge index by this order
    edge_pred = edge_pred[inner_sorted_indices]
    edge_index = edge_index[:, inner_sorted_indices]

    # sort edge index by the node id of destination node
    outter_sorted_indices = torch.argsort(edge_index[0])

    # rearrange
    edge_pred = edge_pred[outter_sorted_indices]
    print(
        edge_index.shape, edge_index.max(), edge_index[:, outter_sorted_indices].T.shape
    )
    event["edge_index"] = edge_index[:, outter_sorted_indices].T.view(2, -1, 2)[0].T

    # rearrange edge-level features as well
    for key in get_pyg_data_keys(event):
        if not isinstance(event[key], torch.Tensor) or not event[key].shape:
            continue
        if get_variable_type(key) == VariableType.EDGE_LIKE and key != "edge_index":
            event[key] = event[key][inner_sorted_indices][outter_sorted_indices].view(
                2, -1
            )[0]

    # do paired prediction
    paired_pred = edge_pred.view(-1, 2)
    for matching in ["loose", "tight"]:
        if matching == "loose":
            event.passing_edge_mask_loose = torch.any(paired_pred, dim=1)
        elif matching == "tight":
            event.passing_edge_mask_tight = torch.all(paired_pred, dim=1)
    # print(event.passing_edge_mask_loose, event.passing_edge_mask_tight)
