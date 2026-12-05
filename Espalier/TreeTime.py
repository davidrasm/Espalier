##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
##########################

"""Chronology, tree time-unit normalization, and taxon-preserving rooting utilities.

Espalier supports two distinct biological meanings for input tree branch lengths:
- ``"substitutions"`` (alias ``"divergence"``): ML trees whose branch lengths are
  in substitutions per site (non-clock; tips are treated as contemporaneous at
  time 0.0 unless explicit tip ages are provided, and internal node ages use the
  longest descendant path so no parent can be younger than any child).
- ``"dated"`` (aliases ``"time"``, ``"generations"``): time-calibrated trees
  whose branch lengths represent elapsed time (e.g. calendar years or coalescent
  generations). Root-to-tip distances preserve heterochronous tip sampling ages
  (most recent tip at time 0.0, older tips at positive ages).
"""

from __future__ import annotations

import math

from Bio import SeqIO
import dendropy
import numpy as np
from dendropy.calculate.phylogeneticdistance import PhylogeneticDistanceMatrix


TREE_UNITS_SUBSTITUTIONS = "substitutions"
TREE_UNITS_DATED = "dated"

_SUBSTITUTION_ALIASES = frozenset({
    "substitutions",
    "substitution",
    "subs",
    "divergence",
    "substitutions_per_site",
    "ml",
})
_DATED_ALIASES = frozenset({
    "dated",
    "time",
    "years",
    "calendar",
    "generations",
    "generation",
    "coalescent",
})


def normalize_tree_units(tree_units):
    """Map user-facing tree unit strings to ``'substitutions'`` or ``'dated'``."""
    if tree_units is None:
        return TREE_UNITS_SUBSTITUTIONS
    key = str(tree_units).strip().lower()
    if key in _SUBSTITUTION_ALIASES:
        return TREE_UNITS_SUBSTITUTIONS
    if key in _DATED_ALIASES:
        return TREE_UNITS_DATED
    raise ValueError(
        f"Unknown tree_units '{tree_units}'. Expected one of "
        "'substitutions'/'divergence' or 'dated'/'time'/'generations'."
    )


def extract_dated_tip_ages(tree):
    """Derive backwards-in-time tip ages from root-to-tip distances on a dated tree.

    The most recent sample (maximum root-to-tip distance) sits at age 0.0;
    earlier samples sit at positive ages equal to ``max_root_to_tip - dist(tip)``.
    On an ultrametric tree every tip receives age 0.0.
    """
    dists = {tree.seed_node: 0.0}
    for node in tree.preorder_node_iter():
        if node is tree.seed_node:
            continue
        length = node.edge.length
        step = max(0.0, float(length)) if length is not None and math.isfinite(float(length)) else 0.0
        dists[node] = dists[node.parent_node] + step

    leaf_dists = {
        leaf.taxon.label: dists[leaf]
        for leaf in tree.leaf_node_iter()
        if leaf.taxon is not None
    }
    if not leaf_dists:
        return {}
    max_dist = max(leaf_dists.values())
    tip_ages = {}
    for label, dist in leaf_dists.items():
        age = max_dist - dist
        # Collapse pure floating-point dust on ultrametric trees to exact 0.0.
        if abs(age) <= max(1e-12, 1e-12 * max_dist):
            age = 0.0
        tip_ages[label] = max(0.0, float(age))
    return tip_ages


def calc_consistent_node_ages(
    tree,
    tree_units=TREE_UNITS_SUBSTITUTIONS,
    tip_ages=None,
    embed=False,
    min_positive_edge=0.0,
):
    """Compute chronologically consistent node ages without DendroPy's first-child bug.

    Unlike ``dendropy.Tree.calc_node_ages(ultrametricity_precision=False)``, which
    pins every tip to 0.0 and computes each internal node's age exclusively from
    ``child[0]``, this routine:
    - Preserves heterochronous tip ages when ``tree_units`` is ``'dated'`` (or when
      ``tip_ages`` / cached ``leaf._tip_age`` are supplied).
    - Sets each internal node's age to ``max(child.age + child_edge_length)`` across
      all children, guaranteeing ``parent.age >= child.age`` for every edge.
    - When ``embed=True``, updates child edge lengths to ``parent.age - child.age``
      so DendroPy and ``tskit`` observe exact clock-consistent branch durations
      while keeping every original positive branch duration as a lower bound.

    Returns a dict mapping each node to its computed float age.
    """
    mode = normalize_tree_units(tree_units)
    resolved_tip_ages = {}
    if tip_ages is not None:
        resolved_tip_ages = {str(k): max(0.0, float(v)) for k, v in tip_ages.items()}
    elif mode == TREE_UNITS_DATED:
        # Respect already-recorded tip ages (e.g. on an extracted subtree whose
        # tips were all sampled earlier than the full tree's most recent tip).
        cached = {}
        all_cached = True
        for leaf in tree.leaf_node_iter():
            label = leaf.taxon.label if leaf.taxon is not None else None
            val = getattr(leaf, "_tip_age", None)
            if label is not None and val is not None and math.isfinite(float(val)):
                cached[label] = max(0.0, float(val))
            else:
                all_cached = False
                break
        resolved_tip_ages = cached if all_cached and cached else extract_dated_tip_ages(tree)

    ages = {}
    min_edge = max(0.0, float(min_positive_edge))
    for node in tree.postorder_node_iter():
        children = node.child_nodes()
        if not children:
            label = node.taxon.label if node.taxon is not None else None
            age = resolved_tip_ages.get(label, 0.0) if mode == TREE_UNITS_DATED or tip_ages is not None else 0.0
            ages[node] = float(age)
            node.age = float(age)
            if mode == TREE_UNITS_DATED or tip_ages is not None:
                node._tip_age = float(age)
        else:
            candidate_ages = []
            for child in children:
                raw_len = child.edge.length
                length = max(0.0, float(raw_len)) if raw_len is not None and math.isfinite(float(raw_len)) else 0.0
                if min_edge > 0.0 and length < min_edge:
                    length = min_edge
                candidate = ages[child] + length
                if min_edge > 0.0 and candidate <= ages[child]:
                    candidate = math.nextafter(ages[child], math.inf)
                candidate_ages.append(candidate)
            age = max(candidate_ages)
            ages[node] = float(age)
            node.age = float(age)

    if embed:
        for node in tree.postorder_node_iter():
            if node.parent_node is not None:
                diff = ages[node.parent_node] - ages[node]
                if diff < 0.0:
                    diff = 0.0
                node.edge.length = float(diff)
            else:
                if node.edge is not None and node.edge.length is None:
                    node.edge.length = 0.0

    return ages


def tree_branch_scale(trees):
    """Return the median positive non-root branch length across one or more trees."""
    if isinstance(trees, dendropy.Tree):
        trees = [trees]
    lengths = []
    for tree in trees:
        if tree is None:
            continue
        for node in tree.postorder_node_iter():
            if node.parent_node is None:
                continue
            val = node.edge.length
            if val is not None and math.isfinite(float(val)) and float(val) > 0.0:
                lengths.append(float(val))
    if not lengths:
        return 1.0
    return float(np.median(lengths))


def default_min_branch_length(trees, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """Choose a tiny scale-aware minimum branch separation for height reconciliation.

    Avoids the legacy hardcoded 0.01 floor that inflated substitution-scale viral
    trees by 10x-100x while still preventing exact zero-length parent/child ties.
    """
    normalize_tree_units(tree_units)
    scale = tree_branch_scale(trees)
    return float(max(1e-9, min(1e-4, scale * 1e-3)))


def default_jitter_dt(trees):
    """Choose a scale-aware coalescent jitter increment."""
    scale = tree_branch_scale(trees)
    return float(max(1e-9, min(1e-4, scale * 1e-4)))


def default_time_epsilon(times):
    """Choose a scale-aware epsilon for tskit parent > child time separation."""
    arr = np.asarray(times, dtype=float)
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return 1e-6
    span = float(np.max(finite) - np.min(finite))
    if span <= 0.0:
        return 1e-6
    return float(max(1e-12, min(1e-6, span * 1e-7)))


def estimate_tree_clock_scale(tree, seq_source, start_pos=None, end_pos=None, max_pairs=200):
    """Estimate a substitutions-per-site-per-tree-unit multiplier for dated trees.

    RAxML-NG always interprets branch lengths as expected substitutions per site.
    Passing a dated tree (in calendar years or coalescent generations) directly to
    ``raxml-ng --sitelh --opt-branches off`` causes numerical saturation
    (``exp(-t) -> 0``) and flattens topology likelihood differences to zero.

    Estimating ``scale = sum(d_JC(i, j)) / sum(patristic_time(i, j))`` across leaf
    pairs lets RAxML-NG evaluate dated topologies at their true divergence scale
    without modifying the tree's chronological branch lengths.
    """
    if isinstance(seq_source, dict):
        seq_map = {}
        for key, rec in seq_source.items():
            seq_str = str(rec.seq if hasattr(rec, "seq") else rec).upper()
            seq_map[key] = seq_str
    else:
        seq_map = {}
        for rec in SeqIO.parse(str(seq_source), "fasta"):
            key = rec.id.strip()
            seq_str = str(rec.seq).upper()
            seq_map[key] = seq_str
            seq_map[key.replace("_", " ")] = seq_str

    leaves = [
        lf for lf in tree.leaf_node_iter()
        if lf.taxon is not None and lf.taxon.label in seq_map
    ]
    if len(leaves) < 2:
        return 1.0

    # Deterministic pair sample across sorted leaf labels.
    leaves.sort(key=lambda lf: lf.taxon.label)
    pdm = PhylogeneticDistanceMatrix.from_tree(tree)

    n = len(leaves)
    total_pairs = n * (n - 1) // 2
    stride = max(1, total_pairs // max_pairs)

    valid_bases = {"A", "C", "G", "T"}
    sum_jc = 0.0
    sum_patristic = 0.0
    pair_idx = 0

    sliced = {}
    for lf in leaves:
        seq = seq_map[lf.taxon.label]
        s0 = 0 if start_pos is None else int(start_pos)
        s1 = len(seq) if end_pos is None else int(end_pos)
        sliced[lf.taxon.label] = seq[s0:s1]

    for i in range(n):
        t_i = leaves[i].taxon
        seq_i = sliced[t_i.label]
        for j in range(i + 1, n):
            if pair_idx % stride != 0:
                pair_idx += 1
                continue
            pair_idx += 1
            t_j = leaves[j].taxon
            patristic = float(pdm.patristic_distance(t_i, t_j))
            if not math.isfinite(patristic) or patristic <= 0.0:
                continue
            seq_j = sliced[t_j.label]
            compared = 0
            diffs = 0
            for a, b in zip(seq_i, seq_j):
                if a in valid_bases and b in valid_bases:
                    compared += 1
                    if a != b:
                        diffs += 1
            if compared == 0:
                continue
            p_dist = diffs / compared
            if p_dist <= 0.0:
                d_jc = 0.0
            else:
                # Cap below JC69 singularity (0.75) to avoid infinite distances on saturated pairs.
                p_capped = min(p_dist, 0.74)
                d_jc = -0.75 * math.log(1.0 - (4.0 / 3.0) * p_capped)
            sum_jc += d_jc
            sum_patristic += patristic

    if sum_patristic <= 0.0:
        return 1.0
    if sum_jc <= 0.0:
        # Completely identical sequences; scale tree down to tiny divergence rather than saturation.
        return float(max(1e-12, min(1.0, 1e-4 / sum_patristic)))
    scale = sum_jc / sum_patristic
    return float(max(1e-12, min(1e2, scale)))


_LEGACY_MIDPOINT = dendropy.Tree.reroot_at_midpoint


def _exact_edge_midpoint(tree):
    """Detect DendroPy's exact-edge midpoint case where a leaf can become root."""
    pdm = PhylogeneticDistanceMatrix.from_tree(tree)
    taxon_a, taxon_b = pdm.max_pairwise_distance_taxa()
    spanning = [
        node for node in tree.leaf_node_iter()
        if node.taxon is taxon_a or node.taxon is taxon_b
    ]
    if len(spanning) != 2:
        return None
    first = (
        spanning[1]
        if spanning[0].distance_from_root() < spanning[1].distance_from_root()
        else spanning[0]
    )
    remaining = float(pdm.patristic_distance(taxon_a, taxon_b)) / 2.0
    mrca = pdm.mrca(taxon_a, taxon_b)
    current = first
    while current is not mrca and current is not None:
        length = current.edge.length
        if length is None:
            return None
        if length > remaining:
            return None
        if length < remaining:
            remaining -= length
            current = current.parent_node
        else:
            return current, current.parent_node, remaining
    return None


def reroot_at_midpoint_preserving_taxa(
    tree,
    update_bipartitions=False,
    suppress_unifurcations=True,
    collapse_unrooted_basal_bifurcation=True,
):
    """Root ``tree`` at its midpoint without dropping a leaf on exact-edge ties.

    DendroPy's ``reroot_at_midpoint`` reseeds at ``current`` (head) rather than
    ``current.parent_node`` (tail) when ``remaining == current.edge.length``,
    which turns a terminal leaf into the root and loses that taxon on Newick
    serialization. All non-equality cases delegate directly to DendroPy.
    """
    equality = _exact_edge_midpoint(tree)
    if equality is None:
        return _LEGACY_MIDPOINT(
            tree,
            update_bipartitions=update_bipartitions,
            suppress_unifurcations=suppress_unifurcations,
            collapse_unrooted_basal_bifurcation=collapse_unrooted_basal_bifurcation,
        )

    _old_target, correct_target, _length = equality
    tree.reseed_at(
        correct_target,
        update_bipartitions=False,
        suppress_unifurcations=suppress_unifurcations,
    )
    tree.is_rooted = True
    if update_bipartitions:
        tree.update_bipartitions(
            suppress_unifurcations=False,
            collapse_unrooted_basal_bifurcation=collapse_unrooted_basal_bifurcation,
        )
    return tree.seed_node
