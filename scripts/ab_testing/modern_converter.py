"""
Compatibility wrapper for A/B testing against ``Espalier.ModernDendro2TSConverter``.

Re-exports the canonical modern converter symbols so ``scripts/ab_testing/run_comparison.py``
and legacy scripts exercise the production implementation without code drift.
"""

import logging
import time
from typing import Dict, Tuple

import tskit

from Espalier import Dendro2TSConverter
from Espalier.ARGNodeTypes import RECOMBINANT_FLAG, count_recombinant_nodes, get_nodes_flags
from Espalier.ModernDendro2TSConverter import (
    ConversionMetrics,
    convert,
    convert_with_metrics,
    fix_time_constraints_vectorized,
    prepare_tree_path,
)
from Espalier.TreeTime import TREE_UNITS_SUBSTITUTIONS

RECOMB_FLAG = RECOMBINANT_FLAG
convert_modern = convert_with_metrics


def convert_original(
    tree_path,
    tree_intervals,
    tree_units: str = TREE_UNITS_SUBSTITUTIONS,
) -> Tuple[tskit.TreeSequence, ConversionMetrics]:
    """Wrapper around ``Dendro2TSConverter.convert`` with metrics collection."""
    metrics = ConversionMetrics()

    start_total = time.perf_counter()
    merged_ts = Dendro2TSConverter.convert(tree_path, tree_intervals, tree_units=tree_units)
    metrics.total_time = time.perf_counter() - start_total

    metrics.n_nodes = merged_ts.num_nodes
    metrics.n_edges = merged_ts.num_edges
    metrics.n_recomb_nodes = count_recombinant_nodes(get_nodes_flags(merged_ts))

    logging.info(
        "[Original] Conversion complete: %s nodes, %s edges, %s recomb nodes (%.3fs)",
        metrics.n_nodes,
        metrics.n_edges,
        metrics.n_recomb_nodes,
        metrics.total_time,
    )
    return merged_ts, metrics


def compare_tree_sequences(
    ts_a: tskit.TreeSequence,
    ts_b: tskit.TreeSequence,
    label_a: str = "A",
    label_b: str = "B",
) -> Dict:
    """Compare two TreeSequences for structural equivalence and summary metrics."""
    results = {
        'equivalent': True,
        'differences': [],
        'metrics': {},
    }

    if ts_a.num_nodes != ts_b.num_nodes:
        results['equivalent'] = False
        results['differences'].append(f"Node count: {label_a}={ts_a.num_nodes}, {label_b}={ts_b.num_nodes}")

    if ts_a.num_edges != ts_b.num_edges:
        results['equivalent'] = False
        results['differences'].append(f"Edge count: {label_a}={ts_a.num_edges}, {label_b}={ts_b.num_edges}")

    if ts_a.num_trees != ts_b.num_trees:
        results['equivalent'] = False
        results['differences'].append(f"Tree count: {label_a}={ts_a.num_trees}, {label_b}={ts_b.num_trees}")

    recomb_a = count_recombinant_nodes(get_nodes_flags(ts_a))
    recomb_b = count_recombinant_nodes(get_nodes_flags(ts_b))
    if recomb_a != recomb_b:
        results['differences'].append(f"Recomb nodes: {label_a}={recomb_a}, {label_b}={recomb_b}")

    bp_a = list(ts_a.breakpoints())
    bp_b = list(ts_b.breakpoints())
    if bp_a != bp_b:
        results['differences'].append(f"Breakpoints differ: {label_a}={bp_a}, {label_b}={bp_b}")

    results['metrics'] = {
        f'{label_a}_nodes': ts_a.num_nodes,
        f'{label_b}_nodes': ts_b.num_nodes,
        f'{label_a}_edges': ts_a.num_edges,
        f'{label_b}_edges': ts_b.num_edges,
        f'{label_a}_trees': ts_a.num_trees,
        f'{label_b}_trees': ts_b.num_trees,
        f'{label_a}_recomb': recomb_a,
        f'{label_b}_recomb': recomb_b,
    }
    return results


__all__ = [
    "ConversionMetrics",
    "RECOMB_FLAG",
    "compare_tree_sequences",
    "convert",
    "convert_modern",
    "convert_original",
    "convert_with_metrics",
    "fix_time_constraints_vectorized",
    "prepare_tree_path",
]
