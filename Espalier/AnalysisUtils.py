##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
############################

import json
import math
import statistics
from pathlib import Path
from typing import Iterable, List, Optional, Sequence

import dendropy
import numpy as np
from Bio import AlignIO


DNA_STATE_BYTES = np.array([b"A", b"C", b"G", b"T"], dtype="S1")


def read_json(path):
    with open(path) as handle:
        return json.load(handle)


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(data, handle, indent=2, sort_keys=True)
        handle.write("\n")


def finite_values(values: Iterable[Optional[float]]) -> List[float]:
    return [
        value
        for value in values
        if value is not None and math.isfinite(value)
    ]


def mean(values: Iterable[Optional[float]], *, finite_only: bool = False) -> Optional[float]:
    values = finite_values(values) if finite_only else [value for value in values if value is not None]
    return statistics.fmean(values) if values else None


def median(values: Iterable[Optional[float]], *, finite_only: bool = False) -> Optional[float]:
    values = finite_values(values) if finite_only else [value for value in values if value is not None]
    return statistics.median(values) if values else None


def quantile(values: Iterable[Optional[float]], q: float) -> Optional[float]:
    values = sorted(finite_values(values))
    if not values:
        return None
    if len(values) == 1:
        return values[0]
    pos = (len(values) - 1) * q
    low = math.floor(pos)
    high = math.ceil(pos)
    if low == high:
        return values[int(pos)]
    return values[low] * (high - pos) + values[high] * (pos - low)


def value_summary(values: Iterable[Optional[float]], *, include_quantiles: bool = False):
    values = finite_values(values)
    summary = {
        "n": len(values),
        "mean": mean(values),
        "median": median(values),
        "min": min(values) if values else None,
        "max": max(values) if values else None,
    }
    if include_quantiles:
        summary["p10"] = quantile(values, 0.1)
        summary["p90"] = quantile(values, 0.9)
    return summary


def load_newick_tree(path, taxon_namespace=None) -> dendropy.Tree:
    return dendropy.Tree.get(
        path=str(path),
        schema="newick",
        rooting="default-rooted",
        preserve_underscores=True,
        taxon_namespace=taxon_namespace,
    )


def edge_lengths(
    tree: dendropy.Tree,
    *,
    internal_only: bool = False,
    terminal_only: bool = False,
) -> List[float]:
    lengths = []
    for edge in tree.postorder_edge_iter():
        if edge.length is None:
            continue
        head = edge.head_node
        if head is None:
            continue
        if internal_only and head.is_leaf():
            continue
        if terminal_only and not head.is_leaf():
            continue
        lengths.append(float(edge.length))
    return lengths


def alignment_array_from_fasta(seq_file) -> np.ndarray:
    alignment = AlignIO.read(str(seq_file), "fasta")
    rows = [
        np.frombuffer(str(record.seq).upper().encode("ascii"), dtype="S1")
        for record in alignment
    ]
    if rows:
        return np.vstack(rows)
    return np.empty((0, alignment.get_alignment_length()), dtype="S1")


def _valid_dna_mask(array: np.ndarray) -> np.ndarray:
    return np.isin(array, DNA_STATE_BYTES)


def pairwise_p_distances(
    array: np.ndarray,
    *,
    valid_mask: Optional[np.ndarray] = None,
) -> List[float]:
    """Return pairwise uncorrected distances with a reusable validity mask."""
    n_taxa = array.shape[0]
    if n_taxa < 2 or array.shape[1] == 0:
        return []

    valid = _valid_dna_mask(array) if valid_mask is None else valid_mask
    distances = []
    for idx in range(n_taxa - 1):
        comparable = valid[idx + 1:] & valid[idx]
        comparable_counts = comparable.sum(axis=1)
        has_comparable = comparable_counts > 0
        if not np.any(has_comparable):
            continue
        differences = ((array[idx + 1:] != array[idx]) & comparable).sum(axis=1)
        distances.extend(
            (differences[has_comparable] / comparable_counts[has_comparable]).tolist()
        )
    return distances


def summarize_alignment_array(array: np.ndarray, *, include_pairwise: bool = True):
    n_taxa, length = array.shape
    if length == 0:
        return {
            "taxa": n_taxa,
            "sites": length,
            "variable_sites": 0,
            "variable_site_fraction": None,
            "parsimony_informative_sites": 0,
            "parsimony_informative_fraction": None,
            "singleton_variable_sites": 0,
            "singleton_variable_fraction": None,
            "invariant_sites": 0,
            "invariant_fraction": None,
            "ambiguous_columns": 0,
            "unique_site_patterns": 0,
            "unique_site_pattern_fraction": None,
            "unique_sequence_count": 1 if n_taxa else 0,
            "max_identical_sequence_count": n_taxa,
            "pairwise_p_distances": [],
            "mean_pairwise_p_distance": None,
        }

    state_counts = np.stack(
        [(array == state).sum(axis=0) for state in DNA_STATE_BYTES],
        axis=0,
    )
    present_state_counts = (state_counts > 0).sum(axis=0)
    informative_state_counts = (state_counts >= 2).sum(axis=0)

    variable_mask = present_state_counts > 1
    pi_mask = informative_state_counts >= 2
    singleton_mask = variable_mask & ~pi_mask
    valid_mask = _valid_dna_mask(array)

    if n_taxa and array.dtype.kind == "S" and array.dtype.itemsize == 1:
        site_patterns = np.ascontiguousarray(array.T).view(f"S{n_taxa}").ravel()
        unique_site_patterns = np.unique(site_patterns).size
    else:
        unique_site_patterns = np.unique(array.T, axis=0).shape[0] if n_taxa else 0
    if n_taxa:
        if array.dtype.kind == "S" and array.dtype.itemsize == 1:
            sequences = np.ascontiguousarray(array).view(f"S{length}").ravel()
            _, sequence_counts = np.unique(sequences, return_counts=True)
        else:
            _, sequence_counts = np.unique(array, axis=0, return_counts=True)
        unique_sequence_count = len(sequence_counts)
        max_identical_sequence_count = int(sequence_counts.max())
    else:
        unique_sequence_count = 0
        max_identical_sequence_count = 0

    distances = (
        pairwise_p_distances(array, valid_mask=valid_mask)
        if include_pairwise
        else []
    )
    variable = int(variable_mask.sum())
    parsimony_informative = int(pi_mask.sum())
    singleton_variable = int(singleton_mask.sum())
    invariant = int((~variable_mask).sum())
    ambiguous_columns = int((~valid_mask).any(axis=0).sum())

    return {
        "taxa": n_taxa,
        "sites": length,
        "variable_sites": variable,
        "variable_site_fraction": variable / length,
        "parsimony_informative_sites": parsimony_informative,
        "parsimony_informative_fraction": parsimony_informative / length,
        "singleton_variable_sites": singleton_variable,
        "singleton_variable_fraction": singleton_variable / length,
        "invariant_sites": invariant,
        "invariant_fraction": invariant / length,
        "ambiguous_columns": ambiguous_columns,
        "unique_site_patterns": int(unique_site_patterns),
        "unique_site_pattern_fraction": int(unique_site_patterns) / length,
        "unique_sequence_count": unique_sequence_count,
        "max_identical_sequence_count": max_identical_sequence_count,
        "pairwise_p_distances": distances,
        "mean_pairwise_p_distance": mean(distances),
    }
