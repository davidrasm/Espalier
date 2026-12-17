##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
## Copyright 2021-2022 David A. Rasmussen (drasmus@ncsu.edu)
##
############################

"""
Helpers for working with ARG node flags across msprime versions.

msprime now exposes ARG node types through ``msprime.NodeType``. The older
integer constants are still present but deprecated, so this module centralizes
the compatibility handling and keeps the rest of Espalier on bitwise checks.
"""

import numpy as np
import tskit

try:  # pragma: no cover - exercised only in environments without msprime
    import msprime
except ImportError:  # pragma: no cover
    msprime = None


SAMPLE_FLAG = int(tskit.NODE_IS_SAMPLE)


def _node_type_flag(node_type_name, legacy_name, fallback):
    if msprime is not None:
        node_type = getattr(msprime, "NodeType", None)
        if node_type is not None and hasattr(node_type, node_type_name):
            return int(getattr(node_type, node_type_name).value)
        if hasattr(msprime, legacy_name):
            return int(getattr(msprime, legacy_name))
    return int(fallback)


RECOMBINANT_FLAG = _node_type_flag("RECOMBINANT", "NODE_IS_RE_EVENT", 131072)
COMMON_ANCESTOR_FLAG = _node_type_flag("COMMON_ANCESTOR", "NODE_IS_CA_EVENT", 262144)
MIGRANT_FLAG = _node_type_flag("MIGRANT", "NODE_IS_MIG_EVENT", 524288)


def has_flag(flags, flag):
    return (int(flags) & int(flag)) != 0


def is_sample(flags):
    return has_flag(flags, SAMPLE_FLAG)


def is_recombinant(flags):
    return has_flag(flags, RECOMBINANT_FLAG)


def is_common_ancestor(flags):
    return has_flag(flags, COMMON_ANCESTOR_FLAG)


def is_migrant(flags):
    return has_flag(flags, MIGRANT_FLAG)


def classify_node_flags(flags):
    if is_sample(flags):
        return "sample"
    if is_recombinant(flags):
        return "recombination"
    if is_common_ancestor(flags):
        return "hidden_coalescent"
    if is_migrant(flags):
        return "migration"
    return "coalescent"


def count_recombinant_nodes(flags):
    flags_array = np.asarray(flags, dtype=np.uint64)
    return int(np.count_nonzero(flags_array & np.uint64(RECOMBINANT_FLAG)))


def _get_ts_array(ts, direct_attr, table_name, column_name):
    """Read a TreeSequence array column zero-copy, falling back to ts.tables for mocks."""
    value = getattr(ts, direct_attr, None)
    if value is not None:
        return value
    tables = getattr(ts, "tables", None)
    table = getattr(tables, table_name, None)
    if table is None:
        return None
    return getattr(table, column_name, None)


def get_nodes_flags(ts):
    return _get_ts_array(ts, "nodes_flags", "nodes", "flags")


def get_nodes_time(ts):
    return _get_ts_array(ts, "nodes_time", "nodes", "time")


def get_nodes_population(ts):
    return _get_ts_array(ts, "nodes_population", "nodes", "population")


def get_edges_child(ts):
    return _get_ts_array(ts, "edges_child", "edges", "child")


def get_edges_parent(ts):
    return _get_ts_array(ts, "edges_parent", "edges", "parent")


def get_edges_left(ts):
    return _get_ts_array(ts, "edges_left", "edges", "left")


def get_edges_right(ts):
    return _get_ts_array(ts, "edges_right", "edges", "right")


def summarize_recombination_events(ts):
    """
    Summarize recombination events from TreeSequence edge structure.

    A valid recombination event is represented by a child lineage splitting into
    exactly two recombinant parents. Counting flagged nodes and dividing by two
    can overcount when unary recombination annotations survive conversion as
    unpaired nodes.
    """

    raw_flags = get_nodes_flags(ts)
    if raw_flags is None:
        return {
            "events": [],
            "n_events": 0,
            "recomb_node_ids": [],
            "n_recomb_nodes": 0,
            "paired_recomb_node_ids": [],
            "unpaired_recomb_node_ids": [],
            "children_with_unpaired_recomb_parents": [],
        }

    flags = np.asarray(raw_flags, dtype=np.uint64)
    recomb_node_ids = [
        int(idx)
        for idx in np.where((flags & np.uint64(RECOMBINANT_FLAG)) != 0)[0]
    ]

    edges_child = get_edges_child(ts)
    if edges_child is None or len(edges_child) == 0:
        return {
            "events": [],
            "n_events": 0,
            "recomb_node_ids": recomb_node_ids,
            "n_recomb_nodes": len(recomb_node_ids),
            "paired_recomb_node_ids": [],
            "unpaired_recomb_node_ids": recomb_node_ids,
            "children_with_unpaired_recomb_parents": [],
        }

    edges_parent = get_edges_parent(ts)
    edges_left = get_edges_left(ts)
    edges_right = get_edges_right(ts)

    child_to_edge_indexes = {}
    for edge_index, child in enumerate(edges_child):
        child_to_edge_indexes.setdefault(int(child), []).append(edge_index)

    events = []
    children_with_unpaired = []
    paired_recomb_node_ids = set()
    for child, edge_indexes in sorted(child_to_edge_indexes.items()):
        recomb_parent_ids = sorted({
            int(edges_parent[edge_index])
            for edge_index in edge_indexes
            if is_recombinant(flags[int(edges_parent[edge_index])])
        })
        if len(recomb_parent_ids) == 2:
            parent_intervals = []
            for parent_id in recomb_parent_ids:
                intervals = [
                    (float(edges_left[edge_index]), float(edges_right[edge_index]))
                    for edge_index in edge_indexes
                    if int(edges_parent[edge_index]) == parent_id
                ]
                parent_intervals.append(
                    {
                        "parent": parent_id,
                        "intervals": intervals,
                    }
                )
            events.append(
                {
                    "child": int(child),
                    "parents": recomb_parent_ids,
                    "parent_intervals": parent_intervals,
                }
            )
            paired_recomb_node_ids.update(recomb_parent_ids)
        elif recomb_parent_ids:
            children_with_unpaired.append(
                {
                    "child": int(child),
                    "parents": recomb_parent_ids,
                }
            )

    unpaired_recomb_node_ids = sorted(set(recomb_node_ids) - paired_recomb_node_ids)
    return {
        "events": events,
        "n_events": len(events),
        "recomb_node_ids": recomb_node_ids,
        "n_recomb_nodes": len(recomb_node_ids),
        "paired_recomb_node_ids": sorted(paired_recomb_node_ids),
        "unpaired_recomb_node_ids": unpaired_recomb_node_ids,
        "children_with_unpaired_recomb_parents": children_with_unpaired,
    }


def count_recombination_events(ts):
    return summarize_recombination_events(ts)["n_events"]
