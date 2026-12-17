##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
## Copyright 2021-2022 David A. Rasmussen (drasmus@ncsu.edu)
##
## If using Espalier or this code, please cite:
##
##      Rasmussen, D.A. and Guo, F. Espalier: Efficient tree reconciliation and ARG reconstruction using maximum agreement forests. 2022.
##
############################

import bisect
from collections import deque
import logging
import math

import numpy as np
import pandas as pd
import tskit

from Espalier.ARGNodeTypes import (
    RECOMBINANT_FLAG,
    SAMPLE_FLAG,
    _cluster_records_by_time,
    _intervals_overlap,
    _normalize_intervals,
    _pair_cluster_records,
    is_recombinant,
)
from Espalier.TreeTime import (
    TREE_UNITS_DATED,
    TREE_UNITS_SUBSTITUTIONS,
    calc_consistent_node_ages,
    default_time_epsilon,
    normalize_tree_units,
)

RECOMB_FLAG = RECOMBINANT_FLAG

_GENERATION_UNIT_ALIASES = frozenset({
    "generations",
    "generation",
    "coalescent",
})
_YEAR_UNIT_ALIASES = frozenset({
    "dated",
    "time",
    "years",
    "calendar",
})
_UNCALIBRATED_UNIT_ALIASES = frozenset({
    "substitutions",
    "substitution",
    "subs",
    "divergence",
    "substitutions_per_site",
    "ml",
    "uncalibrated",
})


def _normalize_converter_tree_units(tree_units):
    """Normalize converter tree_units to TreeTime's 'substitutions' or 'dated'."""
    if tree_units is None:
        return TREE_UNITS_SUBSTITUTIONS
    key = str(tree_units).strip().lower()
    if key == "uncalibrated":
        return TREE_UNITS_SUBSTITUTIONS
    return normalize_tree_units(tree_units)


def resolve_tskit_time_units(tree_units):
    """Map Espalier tree_units strings to tskit TableCollection.time_units."""
    mode = _normalize_converter_tree_units(tree_units)
    if tree_units is None:
        return "uncalibrated"
    key = str(tree_units).strip().lower()
    if key in _GENERATION_UNIT_ALIASES:
        return "generations"
    if key in _YEAR_UNIT_ALIASES:
        return "years"
    if key in _UNCALIBRATED_UNIT_ALIASES:
        return "uncalibrated"
    return "years" if mode == TREE_UNITS_DATED else "uncalibrated"


def _encode_node_metadata(raw_metadata):
    """Encode a node metadata value as a JSON object for tskit's permissive_json schema."""
    if isinstance(raw_metadata, dict):
        return raw_metadata
    if raw_metadata is None:
        return {}
    if isinstance(raw_metadata, (float, np.floating)) and math.isnan(float(raw_metadata)):
        return {}
    label = str(raw_metadata)
    if label != "":
        return {"name": label}
    return {}


def _metadata_sort_key(value):
    if value is None:
        return ""
    return str(value)


def _sort_nodes_df(node_df):
    sorted_df = node_df.copy()
    sorted_df["_metadata_sort_key"] = sorted_df["metadata"].map(_metadata_sort_key)
    sorted_df.sort_values(
        ["time", "_metadata_sort_key"],
        ignore_index=True,
        inplace=True,
        kind="mergesort",
    )
    sorted_df.drop(columns=["_metadata_sort_key"], inplace=True)
    return sorted_df


def _merge_tree_path_dfs(tree_path, tree_intervals, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """Convert local trees and sequentially merge their node and edge DataFrames."""
    mode = _normalize_converter_tree_units(tree_units)
    segments = len(tree_path)
    tree = tree_path[0]
    left_pos, right_pos = tree_intervals[0]
    total_length = tree_intervals[-1][-1]
    clade_id_map = {}
    uid_bitmasks = {}

    merged_node_df, tree = tree2nodesdf(
        tree, tree_units=mode, clade_id_map=clade_id_map, uid_bitmasks=uid_bitmasks
    )
    # Use Python int conversion to handle arbitrarily large bitmasks
    id_dict = dict(zip([int(x) for x in merged_node_df['unique_id']], merged_node_df.index))
    merged_edge_df = tree2edgedf(tree, left_pos, right_pos, id_dict)

    logging.debug("Merging node and edge tables")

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

        # Map unique_ids to updated tskit node indexes and reindex existing edges
        id_dict = dict(zip([int(x) for x in merged_node_df['unique_id']], merged_node_df.index))
        merged_edge_df = reindex_edgedf(merged_edge_df, id_dict)

        next_edge_df = tree2edgedf(tree, left_pos, right_pos, id_dict)
        merged_edge_df = pd.concat([merged_edge_df, next_edge_df], ignore_index=True)

    return merged_edge_df, merged_node_df, total_length


def _build_tables_from_dfs(edge_df, node_df, total_length, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """Populate an unsorted tskit.TableCollection with time_units and JSON node metadata."""
    tables = tskit.TableCollection(float(total_length))
    tables.time_units = resolve_tskit_time_units(tree_units)
    tables.nodes.metadata_schema = tskit.MetadataSchema.permissive_json()

    for left, right, parent, child in zip(
        edge_df['left'],
        edge_df['right'],
        edge_df['parent'],
        edge_df['child'],
    ):
        tables.edges.add_row(float(left), float(right), int(parent), int(child))

    metadata_col = node_df['metadata'] if 'metadata' in node_df.columns else [None] * len(node_df)
    for flg, t_val, pop, raw_meta in zip(
        node_df['flags'],
        node_df['time'],
        node_df['population'],
        metadata_col,
    ):
        tables.nodes.add_row(
            flags=int(flg),
            time=float(t_val),
            population=int(pop),
            metadata=_encode_node_metadata(raw_meta),
        )

    return tables


def _topological_time_repair(times, parent_to_children, twin_of, eps):
    """Exact bottom-up DAG time assignment preserving twin recombinant parent equality."""
    n_nodes = len(times)
    base_in_degree = [0] * n_nodes
    child_to_parents = {}
    for parent, children in parent_to_children.items():
        base_in_degree[parent] = len(children)
        for child in children:
            child_to_parents.setdefault(child, []).append(parent)

    total_fixes = 0
    max_passes = max(1, len(twin_of) + 1)
    acyclic = True

    for _ in range(max_passes):
        in_degree = base_in_degree.copy()
        queue = deque(idx for idx in range(n_nodes) if in_degree[idx] == 0)
        processed = 0
        processed_nodes = set()
        needs_sync_pass = False

        while queue:
            node = queue.popleft()
            processed += 1
            processed_nodes.add(node)
            for parent in child_to_parents.get(node, ()):
                in_degree[parent] -= 1
                if in_degree[parent] == 0:
                    max_child = float(np.max(times[parent_to_children[parent]]))
                    if times[parent] <= max_child:
                        new_t = max_child + eps
                        twin = twin_of.get(parent)
                        if twin is not None:
                            synced = max(new_t, float(times[twin]))
                            if twin in processed_nodes and synced > float(times[twin]):
                                needs_sync_pass = True
                            times[parent] = synced
                            times[twin] = synced
                        else:
                            times[parent] = new_t
                        total_fixes += 1
                    queue.append(parent)

        acyclic = processed == n_nodes
        if not acyclic or not needs_sync_pass:
            break

    return acyclic, total_fixes


def _repair_node_times(
    times,
    flags,
    edge_parent,
    edge_child,
    epsilon=None,
    max_iterations=200,
    edge_left=None,
    edge_right=None,
):
    """Repair time[parent] > time[child] violations while keeping twin recombinant parents equal.

    Links twin recombinant parents across both direct-child pairs (Pass 1) and
    stacked recombinant chains sharing the same underlying non-recombinant base
    lineage (Pass 2, mirroring ``ARGNodeTypes.pair_recombination_events_from_arrays``),
    with a fallback for drifted 2-parent direct twins.

    Returns ``(repaired_times, total_fixes, iterations_used)``.
    """
    times = np.asarray(times, dtype=float).copy()
    flags = np.asarray(flags, dtype=np.int64)
    eps = default_time_epsilon(times) if epsilon is None else float(epsilon)

    has_intervals = edge_left is not None and edge_right is not None
    parent_to_children = {}
    child_to_recomb_parents = {}
    recomb_intervals = {}
    if has_intervals:
        for parent, child, left, right in zip(edge_parent, edge_child, edge_left, edge_right):
            parent = int(parent)
            child = int(child)
            children_list = parent_to_children.setdefault(parent, [])
            if child not in children_list:
                children_list.append(child)
            if is_recombinant(int(flags[parent])):
                child_to_recomb_parents.setdefault(child, set()).add(parent)
                recomb_intervals.setdefault((child, parent), []).append(
                    (float(left), float(right))
                )
    else:
        for parent, child in zip(edge_parent, edge_child):
            parent = int(parent)
            child = int(child)
            children_list = parent_to_children.setdefault(parent, [])
            if child not in children_list:
                children_list.append(child)
            if is_recombinant(int(flags[parent])):
                child_to_recomb_parents.setdefault(child, set()).add(parent)

    twin_of = {}
    residual_records = []

    def _link_twins(p1, p2):
        if p1 != p2 and p1 not in twin_of and p2 not in twin_of:
            twin_of[p1] = p2
            twin_of[p2] = p1

    # Pass 1: pair equal-time twin recombinant parents directly on each child.
    for child, rec_parents in sorted(child_to_recomb_parents.items()):
        records = [
            {
                "parent": p,
                "direct_child": child,
                "time": float(times[p]),
                "merged_intervals": (
                    _normalize_intervals(recomb_intervals[(child, p)])
                    if has_intervals
                    else []
                ),
            }
            for p in sorted(rec_parents)
        ]
        for cluster in _cluster_records_by_time(records):
            if has_intervals:
                pairs, leftovers = _pair_cluster_records(cluster, require_adjacent=False)
                for rec_a, rec_b in pairs:
                    _link_twins(rec_a["parent"], rec_b["parent"])
                residual_records.extend(leftovers)
            elif len(cluster) == 2:
                _link_twins(cluster[0]["parent"], cluster[1]["parent"])
            else:
                residual_records.extend(cluster)

    # Pass 2: pair residual equal-time recombinant parents stacked along unary
    # recombinant chains sharing the same underlying non-recombinant base lineage.
    unpaired_records = []
    if residual_records:
        base_cache = {}

        def _base_lineage(node_id):
            if node_id in base_cache:
                return base_cache[node_id]
            cur = int(node_id)
            seen = {cur}
            while is_recombinant(int(flags[cur])):
                cur_children = parent_to_children.get(cur)
                if not cur_children or len(cur_children) != 1:
                    break
                nxt = cur_children[0]
                if nxt in seen:
                    break
                seen.add(nxt)
                cur = nxt
            base_cache[node_id] = cur
            return cur

        residuals_by_base = {}
        for rec in residual_records:
            base = _base_lineage(rec["direct_child"])
            residuals_by_base.setdefault(base, []).append(rec)

        for _, base_recs in sorted(residuals_by_base.items()):
            for cluster in _cluster_records_by_time(base_recs):
                if has_intervals:
                    pairs, leftovers = _pair_cluster_records(cluster, require_adjacent=True)
                    for rec_a, rec_b in pairs:
                        _link_twins(rec_a["parent"], rec_b["parent"])
                    unpaired_records.extend(leftovers)
                elif len(cluster) == 2:
                    _link_twins(cluster[0]["parent"], cluster[1]["parent"])
                else:
                    unpaired_records.extend(cluster)

    # Pass 3: legacy drifted-timestamp fallback when a direct child has exactly
    # two otherwise-unpaired recombinant parents with disjoint intervals.
    if unpaired_records:
        unpaired_by_child = {}
        for rec in unpaired_records:
            unpaired_by_child.setdefault(rec["direct_child"], []).append(rec)
        for recs in unpaired_by_child.values():
            if len(recs) == 2:
                rec_a, rec_b = recs
                if not has_intervals or not _intervals_overlap(
                    rec_a["merged_intervals"], rec_b["merged_intervals"]
                ):
                    _link_twins(rec_a["parent"], rec_b["parent"])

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

    if violations_fixed > 0 or max_iterations <= 0:
        acyclic, topo_fixes = _topological_time_repair(times, parent_to_children, twin_of, eps)
        total_fixes += topo_fixes
        if not acyclic:
            logging.warning(
                "Directed parent-child cycle detected in ARG edge table after %s iterations",
                max_iterations,
            )

    return times, total_fixes, iterations_used


def convert(tree_path, tree_intervals, run_deep_checks=False, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """
        Main conversion routine for converting tree_path with recombination events into tskit TreeSequence.
        Local trees are first converted into node and edge tables, which are sequentially merged across genome regions (segments).
        After merging, duplicate nodes/edges are removed from these tables.

        Important: all unifurcations in local trees will be interpreted as recombination events.

        Parameters:
            tree_path (list(dendropy.Tree)): tree path
            tree_intervals (list(tuple)): list of genomic intervals for each local tree specified as a tuple (start, end)
            run_deep_checks (bool): deprecated legacy flag retained for signature compatibility
            tree_units (str): branch length units ('substitutions', 'dated', 'years', 'generations', etc.)

        Returns:
           merged_ts (tskit.TreeSequence): tree sequence representing a connected ARG
    """
    if run_deep_checks:
        logging.warning(
            "run_deep_checks is deprecated and ignored; returning validated TreeSequence"
        )

    merged_edge_df, merged_node_df, total_length = _merge_tree_path_dfs(
        tree_path, tree_intervals, tree_units=tree_units
    )

    # Fix any time constraint violations BEFORE creating TreeSequence
    # (tskit requires time[parent] > time[child] for all edges)
    merged_node_df = fix_time_constraints(merged_edge_df, merged_node_df)

    # Create TreeSequence with retry logic for time constraint issues
    for retry in range(3):
        merged_tables = df2TreeTables(
            merged_edge_df, merged_node_df, total_length, tree_units=tree_units
        )
        merged_tables.edges.squash()  # squash combines "equivalent" adjacent edges
        merged_tables.sort()  # Re-sort after squash to ensure proper ordering
        try:
            merged_ts = merged_tables.tree_sequence()
            break
        except Exception as e:
            if retry < 2:
                logging.warning(f"Initial TreeSequence creation failed (attempt {retry + 1}): {e}")
                logging.info("Attempting additional time constraint fixes...")
                merged_node_df = fix_time_constraints(
                    merged_edge_df, merged_node_df, epsilon=1e-5 * (retry + 2)
                )
            else:
                raise

    return merged_ts


def tree2nodesdf(
    tree,
    prev_node_df=pd.DataFrame(),
    tree_units=TREE_UNITS_SUBSTITUTIONS,
    clade_id_map=None,
    uid_bitmasks=None,
):
    """
        Converts tree into nodes dataframe compatible with ts.tables.nodes.
        Coalescent nodes are matched across adjacent segments first by exact
        ``(split_bitmask, age)`` and second (for ancestral coalescent events above
        a recombination/reassortment whose descendant set changed by the moved
        subtree) by exact coalescent timestamp among unused, taxon-overlapping
        coalescent nodes. Within-tree collisions and disjoint-clade merges are
        never permitted.
    """
    mode = _normalize_converter_tree_units(tree_units)

    # Collect rows first to avoid concat-on-empty warnings and then build the DataFrame once
    node_rows = []

    # Encode bipartitions -- used for unique node ids
    tree.encode_bipartitions(suppress_unifurcations=False)

    # Calculate chronologically consistent node ages (preserving dated tip ages when dated)
    calc_consistent_node_ages(tree, tree_units=mode)

    # Set negative counter for unique recombination node ids and collision-free fresh IDs
    min_fresh_uid = 1 << max(1, len(tree.taxon_namespace) + 1)
    if not prev_node_df.empty:
        min_id = int(prev_node_df['unique_id'].min())
        recomb_id = min_id - 1 if min_id < 0 else -1
        next_fresh_uid = max(int(prev_node_df['unique_id'].max()), min_fresh_uid) + 1
        prev_sample_times = {
            int(uid): float(t)
            for uid, flg, t in zip(
                prev_node_df['unique_id'], prev_node_df['flags'], prev_node_df['time']
            )
            if int(flg) & SAMPLE_FLAG
        }
        prev_uid_times = {
            int(uid): float(t)
            for uid, t in zip(prev_node_df['unique_id'], prev_node_df['time'])
        }
        prev_coal_by_time = {}
        for uid, flg, t in zip(
            prev_node_df['unique_id'], prev_node_df['flags'], prev_node_df['time']
        ):
            if int(flg) == 0:
                prev_coal_by_time.setdefault(float(t), []).append(int(uid))
        prev_coal_times = sorted(prev_coal_by_time)
    else:
        recomb_id = -1
        next_fresh_uid = min_fresh_uid + 1
        prev_sample_times = {}
        prev_uid_times = {}
        prev_coal_by_time = {}
        prev_coal_times = []

    if clade_id_map is None:
        clade_id_map = {}
    if uid_bitmasks is None:
        uid_bitmasks = {}
    used_in_this_tree = set()

    # Process each node in reverse chronological order
    for node in tree.ageorder_node_iter():

        children = list(node.child_nodes())
        bitmask = int(node.edge.split_bitmask)
        age = float(node.age)

        if len(children) == 0:  # node is a sampled tip
            flags = SAMPLE_FLAG
            metadata = str(node.taxon.label)
            if bitmask in prev_sample_times:
                age = prev_sample_times[bitmask]
                node.age = age
            node_rows.append({'flags': flags, 'time': age, 'population': -1, 'metadata': metadata, 'unique_id': bitmask})
            node.unique_id = bitmask
            used_in_this_tree.add(bitmask)
        elif len(children) == 1:  # node is recombination event
            flags = RECOMB_FLAG
            node_rows.append({'flags': flags, 'time': age, 'population': -1, 'metadata': None, 'unique_id': recomb_id})
            node.unique_id = recomb_id
            used_in_this_tree.add(recomb_id)
            recomb_id -= 1  # decrement recombinant node unique id counter
        else:  # Coalescent node
            flags = 0
            clade_key = (bitmask, age)
            matched_uid = None

            if clade_key in clade_id_map and clade_id_map[clade_key] not in used_in_this_tree:
                matched_uid = clade_id_map[clade_key]
            elif (
                bitmask in prev_uid_times
                and math.isclose(prev_uid_times[bitmask], age, rel_tol=1e-9, abs_tol=1e-12)
                and bitmask not in used_in_this_tree
            ):
                matched_uid = bitmask
                age = prev_uid_times[bitmask]
                node.age = age
            elif age > 0.0 and prev_coal_times:
                # Ancestral coalescent events above a recombination share the same
                # coalescent timestamp (up to ~1e-11 floating-point roundoff from
                # branch-length subtraction/re-summation) even though their clade
                # bitmask differs by the moved subtree. Match only against unused
                # coalescent nodes whose descendant taxa overlap (highest Jaccard)
                # using O(log M) bisect windowing on sorted timestamps.
                best_score = (0.0, 0)
                matched_time = None
                rel_tol = 1e-9
                abs_tol = 1e-12
                tol = max(abs_tol, rel_tol * age / (1.0 - rel_tol)) * (1.0 + 1e-9)
                lo_idx = bisect.bisect_left(prev_coal_times, age - tol)
                hi_idx = bisect.bisect_right(prev_coal_times, age + tol)
                for pos in range(lo_idx, hi_idx):
                    prev_t = prev_coal_times[pos]
                    if not math.isclose(prev_t, age, rel_tol=rel_tol, abs_tol=abs_tol):
                        continue
                    for cand_uid in prev_coal_by_time[prev_t]:
                        if cand_uid in used_in_this_tree:
                            continue
                        cand_mask = uid_bitmasks.get(cand_uid, cand_uid if cand_uid < min_fresh_uid else 0)
                        overlap = (cand_mask & bitmask).bit_count()
                        if overlap == 0:
                            continue
                        union = (cand_mask | bitmask).bit_count()
                        score = (overlap / union if union else 0.0, overlap)
                        if score > best_score:
                            best_score = score
                            matched_uid = cand_uid
                            matched_time = prev_t
                if matched_uid is not None and matched_time is not None:
                    age = matched_time
                    node.age = age

            if matched_uid is not None:
                unique_id = matched_uid
            elif bitmask not in prev_uid_times and bitmask not in used_in_this_tree:
                unique_id = bitmask
            else:
                unique_id = next_fresh_uid
                next_fresh_uid += 1

            clade_id_map[clade_key] = unique_id
            uid_bitmasks[unique_id] = uid_bitmasks.get(unique_id, 0) | bitmask
            prev_uid_times[unique_id] = age
            used_in_this_tree.add(unique_id)

            node_rows.append({'flags': flags, 'time': age, 'population': -1, 'metadata': None, 'unique_id': unique_id})
            node.unique_id = unique_id

    nodes_df = pd.DataFrame(node_rows, columns=['flags', 'time', 'population', 'metadata', 'unique_id'])

    return nodes_df, tree


def tree2edgedf(tree, left, right, id_dict):
    """
        Converts tree into edges dataframe compatible with ts.tables.edges.
    """
    edge_rows = []
    for node in tree.ageorder_node_iter():
        children = list(node.child_nodes())
        parent_id = id_dict[node.unique_id]
        for child in children:
            child_id = id_dict[child.unique_id]
            edge_rows.append({
                'left': left,
                'right': right,
                'parent': parent_id,
                'child': child_id,
                'parent_unique_id': node.unique_id,
                'child_unique_id': child.unique_id,
            })
    edges_df = pd.DataFrame(
        edge_rows,
        columns=['left', 'right', 'parent', 'child', 'parent_unique_id', 'child_unique_id'],
    )

    return edges_df


def reindex_edgedf(edge_df, id_dict):
    """
        Reindex parent/child ids in edge table based on new id_dict
        id_dict maps unique_ids -> updated node ids
    """
    reindexed = edge_df.copy()
    try:
        reindexed['parent'] = [
            id_dict[int(unique_id)]
            for unique_id in reindexed['parent_unique_id']
        ]
        reindexed['child'] = [
            id_dict[int(unique_id)]
            for unique_id in reindexed['child_unique_id']
        ]
    except KeyError as e:
        raise KeyError(f"Could not reindex edge endpoint with unique_id {e}") from e

    return reindexed.astype({"parent": int, "child": int})


def df2TreeTables(edge_df, node_df, total_length, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """
        Convert pandas dataframe to sorted tskit TableCollection.
    """
    tables = _build_tables_from_dfs(edge_df, node_df, total_length, tree_units=tree_units)
    tables.sort()
    return tables


def treeTables2df(tables):
    """
        Convert tskit tree tables to pandas dataframe.
    """
    edges_dict = {
        'left': tables.edges.left,
        'right': tables.edges.right,
        'parent': tables.edges.parent,
        'child': tables.edges.child,
    }
    edges_df = pd.DataFrame.from_dict(edges_dict)

    decoded_metadata = []
    for node in tables.nodes:
        meta = node.metadata
        if isinstance(meta, dict):
            decoded_metadata.append(meta.get("name"))
        else:
            decoded_metadata.append(None)

    nodes_dict = {
        'flags': tables.nodes.flags,
        'population': tables.nodes.population,
        'individual': tables.nodes.individual,
        'time': tables.nodes.time,
        'metadata': decoded_metadata,
    }
    nodes_df = pd.DataFrame.from_dict(nodes_dict)

    return edges_df, nodes_df


def fix_time_constraints(edge_df, node_df, epsilon=None, max_iterations=200):
    """
        Fix time constraint violations by adjusting parent node times while keeping
        paired recombinant parents synchronized at identical timestamps.
        tskit requires that time[parent] > time[child] for all edges.
    """
    node_df = node_df.reset_index(drop=True).copy()
    times, total_fixes, iterations_used = _repair_node_times(
        node_df['time'].to_numpy(dtype=float, copy=True),
        node_df['flags'].to_numpy(dtype=np.int64, copy=False),
        edge_df['parent'],
        edge_df['child'],
        epsilon=epsilon,
        max_iterations=max_iterations,
        edge_left=edge_df['left'] if 'left' in edge_df.columns else None,
        edge_right=edge_df['right'] if 'right' in edge_df.columns else None,
    )
    node_df['time'] = times
    if total_fixes > 0:
        logging.info(f"Fixed {total_fixes} time constraint violations in {iterations_used} iteration(s)")

    return node_df
