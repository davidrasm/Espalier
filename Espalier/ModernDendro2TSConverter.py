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
clade identity mapping, and safe haplotype extension without losing paired
recombinant nodes.
"""

from collections import deque
from dataclasses import dataclass
import logging
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import tskit

import Espalier.Reconciler as ReconcilerModule
from Espalier.ARGBuilder import _jitter_coal_times, add_path_rec_nodes
from Espalier.ARGNodeTypes import (
    RECOMBINANT_FLAG,
    count_recombinant_nodes,
    is_recombinant,
    summarize_recombination_events,
)
from Espalier.TreeTime import (
    TREE_UNITS_SUBSTITUTIONS,
    default_time_epsilon,
    normalize_tree_units,
)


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
        mode = normalize_tree_units(tree_units)
        tree_path = ReconcilerModule.reconcile_linked_heights(tree_path, tree_units=mode)
        tree_path = _jitter_coal_times(tree_path, displace_dt=displace_dt, tree_units=mode)
        tree_path, _ = add_path_rec_nodes(tree_path, tree_units=mode)

    return tree_path


def _topological_time_repair(times, parent_to_children, twin_of, eps):
    """Exact bottom-up DAG time assignment (detects any residual cycle safely)."""
    n_nodes = len(times)
    in_degree = [0] * n_nodes
    child_to_parents = {}
    for parent, children in parent_to_children.items():
        in_degree[parent] = len(children)
        for child in children:
            child_to_parents.setdefault(child, []).append(parent)

    queue = deque(idx for idx in range(n_nodes) if in_degree[idx] == 0)
    processed = 0
    fixes = 0
    while queue:
        node = queue.popleft()
        processed += 1
        for parent in child_to_parents.get(node, ()):
            in_degree[parent] -= 1
            if in_degree[parent] == 0:
                max_child = float(np.max(times[parent_to_children[parent]]))
                if times[parent] <= max_child:
                    new_t = max_child + eps
                    twin = twin_of.get(parent)
                    if twin is not None:
                        synced = max(new_t, float(times[twin]))
                        times[parent] = synced
                        times[twin] = synced
                    else:
                        times[parent] = new_t
                    fixes += 1
                queue.append(parent)
    return processed == n_nodes, fixes


def fix_time_constraints_vectorized(
    tables: tskit.TableCollection,
    epsilon: Optional[float] = None,
    max_iterations: int = 200,
) -> Tuple[tskit.TableCollection, int, int]:
    """Repair time[parent] > time[child] violations while keeping twin recombinant parents equal."""
    times = tables.nodes.time.copy()
    flags = tables.nodes.flags
    edge_parent = tables.edges.parent
    edge_child = tables.edges.child
    eps = default_time_epsilon(times) if epsilon is None else float(epsilon)

    parent_to_children: Dict[int, List[int]] = {}
    child_to_recomb_parents: Dict[int, set] = {}
    for parent, child in zip(edge_parent, edge_child):
        parent = int(parent)
        child = int(child)
        children_list = parent_to_children.setdefault(parent, [])
        if child not in children_list:
            children_list.append(child)
        if is_recombinant(int(flags[parent])):
            child_to_recomb_parents.setdefault(child, set()).add(parent)

    twin_of: Dict[int, int] = {}
    for rec_parents in child_to_recomb_parents.values():
        if len(rec_parents) == 2:
            p1, p2 = sorted(rec_parents)
            twin_of[p1] = p2
            twin_of[p2] = p1

    total_fixes = 0
    iterations_used = 0
    violations_fixed = 0
    for iteration in range(max_iterations):
        iterations_used = iteration + 1
        violations_fixed = 0
        for node_idx in np.argsort(times, kind="mergesort"):
            node_idx = int(node_idx)
            children = parent_to_children.get(node_idx)
            if not children:
                continue
            max_child_time = float(np.max(times[children]))
            if times[node_idx] <= max_child_time:
                new_time = max_child_time + eps
                twin = twin_of.get(node_idx)
                if twin is not None:
                    synced = max(new_time, float(times[twin]))
                    times[node_idx] = synced
                    times[twin] = synced
                else:
                    times[node_idx] = new_time
                violations_fixed += 1
                total_fixes += 1
        if violations_fixed == 0:
            break

    if violations_fixed > 0:
        acyclic, topo_fixes = _topological_time_repair(times, parent_to_children, twin_of, eps)
        total_fixes += topo_fixes
        if not acyclic:
            logging.warning(
                "Directed parent-child cycle detected in ARG edge table after %s iterations",
                max_iterations,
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

    mode = normalize_tree_units(tree_units)
    tree_path = prepare_tree_path(tree_path, tree_units=mode)

    from Espalier.Dendro2TSConverter import (
        _sort_nodes_df,
        reindex_edgedf,
        tree2edgedf,
        tree2nodesdf,
    )

    segments = len(tree_path)
    tree = tree_path[0]
    left_pos, right_pos = tree_intervals[0]
    total_length = tree_intervals[-1][-1]
    clade_id_map = {}
    uid_bitmasks = {}

    merged_node_df, tree = tree2nodesdf(
        tree, tree_units=mode, clade_id_map=clade_id_map, uid_bitmasks=uid_bitmasks
    )
    id_dict = dict(zip([int(x) for x in merged_node_df['unique_id']], merged_node_df.index))
    merged_edge_df = tree2edgedf(tree, left_pos, right_pos, id_dict)

    for loc in range(1, segments):
        tree = tree_path[loc]
        left_pos, right_pos = tree_intervals[loc]

        next_node_df, tree = tree2nodesdf(
            tree,
            prev_node_df=merged_node_df,
            tree_units=mode,
            clade_id_map=clade_id_map,
            uid_bitmasks=uid_bitmasks,
        )
        merged_node_df = pd.concat([merged_node_df, next_node_df], ignore_index=True)
        merged_node_df.drop_duplicates(ignore_index=True, inplace=True)
        merged_node_df = _sort_nodes_df(merged_node_df)

        id_dict = dict(zip([int(x) for x in merged_node_df['unique_id']], merged_node_df.index))
        merged_edge_df = reindex_edgedf(merged_edge_df, id_dict)

        next_edge_df = tree2edgedf(tree, left_pos, right_pos, id_dict)
        merged_edge_df = pd.concat([merged_edge_df, next_edge_df], ignore_index=True)

    tables = tskit.TableCollection(total_length)
    for left, right, parent, child in zip(
        merged_edge_df['left'],
        merged_edge_df['right'],
        merged_edge_df['parent'],
        merged_edge_df['child'],
    ):
        tables.edges.add_row(float(left), float(right), int(parent), int(child))
    for flg, t_val, pop in zip(
        merged_node_df['flags'],
        merged_node_df['time'],
        merged_node_df['population'],
    ):
        tables.nodes.add_row(flags=int(flg), time=float(t_val), population=int(pop))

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
            before_unpaired = len(summarize_recombination_events(ts)["unpaired_recomb_node_ids"])
            extended_ts = ts.extend_haplotypes()
            after_unpaired = len(summarize_recombination_events(extended_ts)["unpaired_recomb_node_ids"])
            if extended_ts.num_edges <= ts.num_edges and after_unpaired <= before_unpaired:
                ts = extended_ts
    except Exception as e:
        logging.warning("extend_haplotypes failed: %s", e)
    metrics.extend_haplotypes_time = time.perf_counter() - start_extend

    metrics.total_time = time.perf_counter() - start_total
    metrics.n_nodes = ts.num_nodes
    metrics.n_edges = ts.num_edges
    metrics.n_recomb_nodes = count_recombinant_nodes(ts.tables.nodes.flags)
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
