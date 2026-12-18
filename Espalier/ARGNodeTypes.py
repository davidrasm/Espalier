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

import math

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


def _normalize_intervals(intervals):
    ordered = sorted(
        (float(left), float(right))
        for left, right in intervals
        if float(right) > float(left)
    )
    if not ordered:
        return ()
    merged = [ordered[0]]
    for left, right in ordered[1:]:
        prev_left, prev_right = merged[-1]
        if left <= prev_right:
            merged[-1] = (prev_left, max(prev_right, right))
        else:
            merged.append((left, right))
    return tuple(merged)


def _intervals_overlap(intervals_a, intervals_b):
    for la, ra in intervals_a:
        for lb, rb in intervals_b:
            if max(la, lb) < min(ra, rb):
                return True
    return False


def _min_interval_gap(intervals_a, intervals_b):
    best = math.inf
    for la, ra in intervals_a:
        for lb, rb in intervals_b:
            if ra <= lb:
                gap = lb - ra
            elif rb <= la:
                gap = la - rb
            else:
                return 0.0
            if gap < best:
                best = gap
    return best


def _cluster_records_by_time(records, rel_tol=1e-9, abs_tol=1e-12):
    """Group recombinant parent records whose timestamps match within math.isclose."""
    if not records:
        return []
    ordered = sorted(records, key=lambda rec: (rec["time"], rec["parent"]))
    clusters = [[ordered[0]]]
    for rec in ordered[1:]:
        if math.isclose(rec["time"], clusters[-1][0]["time"], rel_tol=rel_tol, abs_tol=abs_tol):
            clusters[-1].append(rec)
        else:
            clusters.append([rec])
    return clusters


def _pair_cluster_records(records, require_adjacent=False):
    """Pair recombinant parent records within a single equal-time cluster.

    Prefers disjoint, breakpoint-adjacent pairs (``gap == 0``), then smallest
    interval gap, then canonical parent ID order. Returns ``(pairs, leftovers)``.
    """
    n = len(records)
    if n < 2:
        return [], list(records)

    if n == 2 and not require_adjacent:
        a, b = sorted(records, key=lambda rec: rec["parent"])
        if not _intervals_overlap(a["merged_intervals"], b["merged_intervals"]):
            return [(a, b)], []
        return [], list(records)

    candidates = []
    for i in range(n):
        rec_i = records[i]
        for j in range(i + 1, n):
            rec_j = records[j]
            if _intervals_overlap(rec_i["merged_intervals"], rec_j["merged_intervals"]):
                continue
            gap = _min_interval_gap(rec_i["merged_intervals"], rec_j["merged_intervals"])
            is_adjacent = gap <= 1e-12
            if require_adjacent and not is_adjacent:
                continue
            p_lo, p_hi = sorted((rec_i["parent"], rec_j["parent"]))
            candidates.append((0 if is_adjacent else 1, gap, p_lo, p_hi, i, j))

    candidates.sort()
    used = set()
    pairs = []
    for _, _, _, _, i, j in candidates:
        if i in used or j in used:
            continue
        used.add(i)
        used.add(j)
        pair = tuple(sorted((records[i], records[j]), key=lambda rec: rec["parent"]))
        pairs.append(pair)

    leftovers = [records[idx] for idx in range(n) if idx not in used]
    return pairs, leftovers


def pair_recombination_events_from_arrays(
    flags,
    times,
    edges_child,
    edges_parent,
    edges_left,
    edges_right,
):
    """Identify paired recombination events and unpaired recombinant nodes from table arrays.

    Pairs equal-time twin recombinant parents on the same child (supporting
    multi-breakpoint children with multiple distinct recombination timestamps
    as well as simultaneous same-child splits), then pairs residual equal-time,
    breakpoint-adjacent recombinant nodes stacked along the same underlying
    recombinant lineage chain.
    """
    flags_arr = np.asarray(flags, dtype=np.uint64)
    recomb_node_ids = [
        int(idx)
        for idx in np.where((flags_arr & np.uint64(RECOMBINANT_FLAG)) != 0)[0]
    ]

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

    times_arr = np.asarray(times, dtype=float) if times is not None else None

    child_to_edge_indexes = {}
    children_by_parent = {}
    for edge_index, (child, parent) in enumerate(zip(edges_child, edges_parent)):
        c_id = int(child)
        p_id = int(parent)
        child_to_edge_indexes.setdefault(c_id, []).append(edge_index)
        children_by_parent.setdefault(p_id, set()).add(c_id)

    def _make_event(child_id, rec_a, rec_b):
        p_a, p_b = rec_a["parent"], rec_b["parent"]
        event = {
            "child": int(child_id),
            "parents": [p_a, p_b],
            "parent_intervals": [
                {"parent": p_a, "intervals": list(rec_a["intervals"])},
                {"parent": p_b, "intervals": list(rec_b["intervals"])},
            ],
            "parent_children": {
                p_a: int(rec_a["direct_child"]),
                p_b: int(rec_b["direct_child"]),
            },
        }
        if rec_a["time"] is not None:
            event["time"] = float(rec_a["time"])
        return event

    events = []
    paired_recomb_node_ids = set()
    residual_records = []

    # Pass 1: pair equal-time, breakpoint-adjacent twin recombinant parents
    # directly on each child so non-adjacent spans on the same child cannot
    # steal partners from stacked adjacent twins on the same base lineage.
    for child, edge_indexes in sorted(child_to_edge_indexes.items()):
        intervals_by_parent = {}
        for edge_index in edge_indexes:
            parent_id = int(edges_parent[edge_index])
            if is_recombinant(flags_arr[parent_id]):
                intervals_by_parent.setdefault(parent_id, []).append(
                    (float(edges_left[edge_index]), float(edges_right[edge_index]))
                )
        if not intervals_by_parent:
            continue

        records = [
            {
                "parent": parent_id,
                "direct_child": int(child),
                "intervals": intervals,
                "merged_intervals": _normalize_intervals(intervals),
                "time": float(times_arr[parent_id]) if times_arr is not None else None,
            }
            for parent_id, intervals in sorted(intervals_by_parent.items())
        ]

        if times_arr is not None:
            clusters = _cluster_records_by_time(records)
        else:
            clusters = [records]

        for cluster in clusters:
            pairs, leftovers = _pair_cluster_records(cluster, require_adjacent=True)
            for rec_a, rec_b in pairs:
                events.append(_make_event(child, rec_a, rec_b))
                paired_recomb_node_ids.add(rec_a["parent"])
                paired_recomb_node_ids.add(rec_b["parent"])
            residual_records.extend(leftovers)

    # Pass 2: pair residual equal-time, breakpoint-adjacent recombinant nodes
    # stacked on recombinant chains sharing the same underlying non-recombinant child.
    pass2_leftovers = []
    if residual_records and times_arr is not None:
        base_cache = {}

        def _base_lineage(node_id):
            if node_id in base_cache:
                return base_cache[node_id]
            cur = int(node_id)
            seen = {cur}
            while is_recombinant(flags_arr[cur]):
                cur_children = children_by_parent.get(cur)
                if not cur_children or len(cur_children) != 1:
                    break
                nxt = next(iter(cur_children))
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

        for base_child, base_recs in sorted(residuals_by_base.items()):
            for cluster in _cluster_records_by_time(base_recs):
                pairs, leftovers = _pair_cluster_records(cluster, require_adjacent=True)
                for rec_a, rec_b in pairs:
                    events.append(_make_event(base_child, rec_a, rec_b))
                    paired_recomb_node_ids.add(rec_a["parent"])
                    paired_recomb_node_ids.add(rec_b["parent"])
                pass2_leftovers.extend(leftovers)
    else:
        pass2_leftovers = residual_records

    # Pass 3: pair any remaining equal-time non-adjacent twin recombinant
    # parents directly on the same child (e.g. gapped ancestral material).
    unpaired_by_child = {}
    if pass2_leftovers:
        leftovers_by_child = {}
        for rec in pass2_leftovers:
            leftovers_by_child.setdefault(rec["direct_child"], []).append(rec)

        for child, child_recs in sorted(leftovers_by_child.items()):
            clusters = (
                _cluster_records_by_time(child_recs)
                if times_arr is not None
                else [child_recs]
            )
            for cluster in clusters:
                pairs, leftovers = _pair_cluster_records(cluster, require_adjacent=False)
                for rec_a, rec_b in pairs:
                    events.append(_make_event(child, rec_a, rec_b))
                    paired_recomb_node_ids.add(rec_a["parent"])
                    paired_recomb_node_ids.add(rec_b["parent"])
                for rec in leftovers:
                    unpaired_by_child.setdefault(rec["direct_child"], []).append(rec["parent"])

    events.sort(
        key=lambda ev: (
            ev["child"],
            ev.get("time", 0.0),
            ev["parents"],
        )
    )
    children_with_unpaired = [
        {
            "child": int(child_id),
            "parents": sorted(set(parent_ids)),
        }
        for child_id, parent_ids in sorted(unpaired_by_child.items())
    ]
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


def summarize_recombination_events(ts):
    """
    Summarize recombination events from TreeSequence edge structure.

    Recombination events are identified by pairing equal-time recombinant twin
    parents on the same child lineage (including multi-breakpoint children with
    multiple distinct recombination timestamps and stacked recombinant chains
    sharing a base lineage), while keeping genuinely unpaired recombinant nodes
    classified as unpaired.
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

    raw_summary = pair_recombination_events_from_arrays(
        flags=raw_flags,
        times=get_nodes_time(ts),
        edges_child=get_edges_child(ts),
        edges_parent=get_edges_parent(ts),
        edges_left=get_edges_left(ts),
        edges_right=get_edges_right(ts),
    )
    public_events = [
        {
            "child": ev["child"],
            "parents": ev["parents"],
            "parent_intervals": ev["parent_intervals"],
            **({"time": ev["time"]} if "time" in ev else {}),
        }
        for ev in raw_summary["events"]
    ]
    raw_summary["events"] = public_events
    return raw_summary


def count_recombination_events(ts):
    return summarize_recombination_events(ts)["n_events"]
