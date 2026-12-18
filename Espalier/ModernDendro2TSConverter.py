##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
## Copyright 2021-2022 David A. Rasmussen (drasmus@ncsu.edu)
##
##########################

"""
Modern TreeSequence conversion utilities.

Uses table-array operations for twin-preserving time repairs, collision-free
clade identity mapping, explicit tskit time_units and JSON tip metadata, and
safe haplotype extension without losing paired recombinant nodes.
"""

from dataclasses import dataclass
import logging
import time
from typing import List, Optional, Tuple

import tskit

import Espalier.Reconciler as ReconcilerModule
from Espalier.ARGBuilder import _jitter_coal_times, add_path_rec_nodes
from Espalier.ARGNodeTypes import (
    count_recombinant_nodes,
    get_nodes_flags,
    summarize_recombination_events,
)
from Espalier.Dendro2TSConverter import (
    _build_tables_from_dfs,
    _merge_tree_path_dfs,
    _normalize_converter_tree_units,
    _repair_node_times,
    _topological_time_repair,
    resolve_tskit_time_units,
)
from Espalier.TreeTime import TREE_UNITS_SUBSTITUTIONS


@dataclass
class ConversionMetrics:
    total_time: float = 0.0
    time_fix_time: float = 0.0
    table_sort_time: float = 0.0
    extend_haplotypes_time: float = 0.0
    n_nodes: int = 0
    n_edges: int = 0
    n_recomb_nodes: int = 0
    n_time_fixes: int = 0
    n_iterations: int = 0


def prepare_tree_path(
    tree_path: List,
    displace_dt: Optional[float] = None,
    tree_units: str = TREE_UNITS_SUBSTITUTIONS,
) -> List:
    has_recomb = any(
        len(list(node.child_node_iter())) == 1
        for tree in tree_path
        for node in tree.postorder_internal_node_iter()
    )

    if not has_recomb:
        logging.info("Reconciling linked heights and adding recombination nodes before TreeSequence conversion")
        mode = _normalize_converter_tree_units(tree_units)
        tree_path = ReconcilerModule.reconcile_linked_heights(tree_path, tree_units=mode)
        tree_path = _jitter_coal_times(tree_path, displace_dt=displace_dt, tree_units=mode)
        tree_path, _ = add_path_rec_nodes(tree_path, tree_units=mode)

    return tree_path


def fix_time_constraints_vectorized(
    tables: tskit.TableCollection,
    epsilon: Optional[float] = None,
    max_iterations: int = 200,
) -> Tuple[tskit.TableCollection, int, int]:
    """Repair time[parent] > time[child] violations while keeping twin recombinant parents equal."""
    times, total_fixes, iterations_used = _repair_node_times(
        tables.nodes.time,
        tables.nodes.flags,
        tables.edges.parent,
        tables.edges.child,
        epsilon=epsilon,
        max_iterations=max_iterations,
        edge_left=tables.edges.left,
        edge_right=tables.edges.right,
    )

    tables.nodes.set_columns(
        flags=tables.nodes.flags,
        time=times,
        population=tables.nodes.population,
        individual=tables.nodes.individual,
        metadata=tables.nodes.metadata,
        metadata_offset=tables.nodes.metadata_offset,
    )
    return tables, total_fixes, iterations_used


def convert_with_metrics(
    tree_path,
    tree_intervals,
    tree_units: str = TREE_UNITS_SUBSTITUTIONS,
) -> Tuple[tskit.TreeSequence, ConversionMetrics]:
    metrics = ConversionMetrics()
    start_total = time.perf_counter()

    mode = _normalize_converter_tree_units(tree_units)
    tree_path = prepare_tree_path(tree_path, tree_units=mode)

    merged_edge_df, merged_node_df, total_length = _merge_tree_path_dfs(
        tree_path, tree_intervals, tree_units=mode
    )
    tables = _build_tables_from_dfs(
        merged_edge_df, merged_node_df, total_length, tree_units=tree_units
    )

    start_fix = time.perf_counter()
    tables, metrics.n_time_fixes, metrics.n_iterations = fix_time_constraints_vectorized(tables)
    metrics.time_fix_time = time.perf_counter() - start_fix

    start_sort = time.perf_counter()
    tables.sort()
    tables.edges.squash()
    tables.sort()
    metrics.table_sort_time = time.perf_counter() - start_sort

    ts = tables.tree_sequence()

    start_extend = time.perf_counter()
    try:
        if hasattr(ts, "extend_haplotypes"):
            before_summary = summarize_recombination_events(ts)
            before_unpaired = len(before_summary["unpaired_recomb_node_ids"])
            before_n_events = int(before_summary["n_events"])
            extended_ts = ts.extend_haplotypes()
            after_summary = summarize_recombination_events(extended_ts)
            after_unpaired = len(after_summary["unpaired_recomb_node_ids"])
            after_n_events = int(after_summary["n_events"])
            if (
                extended_ts.num_edges <= ts.num_edges
                and after_unpaired <= before_unpaired
                and after_n_events == before_n_events
            ):
                ts = extended_ts
    except Exception as e:
        logging.warning("extend_haplotypes failed: %s", e)
    metrics.extend_haplotypes_time = time.perf_counter() - start_extend

    metrics.total_time = time.perf_counter() - start_total
    metrics.n_nodes = ts.num_nodes
    metrics.n_edges = ts.num_edges
    metrics.n_recomb_nodes = count_recombinant_nodes(get_nodes_flags(ts))
    logging.info(
        "Modern conversion complete: %s nodes, %s edges, %s recombinant nodes",
        metrics.n_nodes,
        metrics.n_edges,
        metrics.n_recomb_nodes,
    )
    return ts, metrics


def convert(
    tree_path,
    tree_intervals,
    tree_units: str = TREE_UNITS_SUBSTITUTIONS,
) -> tskit.TreeSequence:
    ts, _ = convert_with_metrics(tree_path, tree_intervals, tree_units=tree_units)
    return ts


__all__ = [
    "ConversionMetrics",
    "_topological_time_repair",
    "convert",
    "convert_with_metrics",
    "fix_time_constraints_vectorized",
    "prepare_tree_path",
    "resolve_tskit_time_units",
]
