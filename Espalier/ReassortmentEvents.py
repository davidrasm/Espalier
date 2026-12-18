##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
############################

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Tuple
from weakref import WeakKeyDictionary

import dendropy

from Espalier import MAF


TaxonTuple = Tuple[str, ...]

_EXACT_CC_MAX_GROUPS = 9
_MULTITIP_JACCARD_THRESHOLD = 0.5
_LIFT_APPROX_JACCARD_THRESHOLD = 0.75
_PEEL_MIN_MST_EDGES = 2
_PEEL_MIN_REMAINING_TAXA = 4


class _TreeTaxaCache:
    """
        Cache taxon sets and topology signatures keyed on live tree/node objects.

        Entries must not be keyed by id(obj): MAF builds temporary component trees that
        are freed between comparisons, and CPython can reuse those addresses. A later
        component then falsely hits the stale cache and the cluster count drifts. Weak
        keys drop with the object, so address reuse cannot resurrect a dead entry.
    """

    def __init__(self):
        self._tree_taxa: WeakKeyDictionary = WeakKeyDictionary()
        self._node_taxa: WeakKeyDictionary = WeakKeyDictionary()
        self._node_taxa_sets: WeakKeyDictionary = WeakKeyDictionary()
        self._topology_signatures: WeakKeyDictionary = WeakKeyDictionary()

    def tree_taxa(self, tree: dendropy.Tree) -> TaxonTuple:
        cached = self._tree_taxa.get(tree)
        if cached is None:
            cached = tuple(
                sorted(leaf.taxon.label for leaf in tree.leaf_node_iter())
            )
            self._tree_taxa[tree] = cached
        return cached

    def taxa_under_node(self, node) -> TaxonTuple:
        cached = self._node_taxa.get(node)
        if cached is None:
            cached = tuple(
                sorted(leaf.taxon.label for leaf in node.leaf_iter())
            )
            self._node_taxa[node] = cached
        return cached

    def taxa_under_node_set(self, node) -> FrozenSet[str]:
        cached = self._node_taxa_sets.get(node)
        if cached is None:
            cached = frozenset(self.taxa_under_node(node))
            self._node_taxa_sets[node] = cached
        return cached

    def topology_signature(self, tree: dendropy.Tree) -> Tuple[TaxonTuple, ...]:
        cached = self._topology_signatures.get(tree)
        if cached is None:
            cached = _topology_signature(tree, self)
            self._topology_signatures[tree] = cached
        return cached


@dataclass(frozen=True, order=True)
class MAFEventSignature:
    moved_taxa: TaxonTuple
    attachment_contexts: Tuple[TaxonTuple, TaxonTuple]

    def to_dict(self) -> Dict[str, object]:
        return {
            "moved_taxa": list(self.moved_taxa),
            "attachment_contexts": [list(context) for context in self.attachment_contexts],
        }


@dataclass(frozen=True)
class PairwiseMAFEvent:
    signature: MAFEventSignature
    component_index: int
    component_count: int

    def to_dict(self) -> Dict[str, object]:
        data = self.signature.to_dict()
        data.update(
            {
                "component_index": self.component_index,
                "component_count": self.component_count,
            }
        )
        return data


def _topology_signature(
    tree: dendropy.Tree,
    cache: _TreeTaxaCache,
) -> Tuple[TaxonTuple, ...]:
    """
    Return a rooted-topology signature that ignores branch lengths.
    """

    all_taxa = cache.tree_taxa(tree)
    clades = []
    for node in tree.preorder_node_iter():
        taxa = cache.taxa_under_node(node)
        if 1 < len(taxa) < len(all_taxa):
            clades.append(taxa)
    return tuple(sorted(clades))


def _canonical_topology_key(
    signature: Tuple[TaxonTuple, ...],
) -> Tuple[Tuple[int, TaxonTuple], ...]:
    """
    Canonical clade-size-then-label ordering key for rooted topology signatures.
    """

    return tuple(sorted((len(clade), clade) for clade in signature))


def topology_signature(tree: dendropy.Tree) -> Tuple[TaxonTuple, ...]:
    """
    Return a rooted-topology signature that ignores branch lengths.
    """

    return _TreeTaxaCache().topology_signature(tree)


def _component_taxa(component: dendropy.Tree, cache: _TreeTaxaCache) -> TaxonTuple:
    return cache.tree_taxa(component)


def _jaccard(set_a: FrozenSet[str], set_b: FrozenSet[str]) -> float:
    union_len = len(set_a | set_b)
    if union_len == 0:
        return 1.0
    return len(set_a & set_b) / union_len


def _attachment_context(
    tree: dendropy.Tree,
    moved_taxa: Iterable[str],
    cache: _TreeTaxaCache,
) -> TaxonTuple:
    moved = frozenset(moved_taxa)
    all_taxa = cache.tree_taxa(tree)
    exact_node = None
    smallest_container = None
    smallest_container_size = None

    for node in tree.preorder_node_iter():
        taxa = cache.taxa_under_node_set(node)
        if not moved.issubset(taxa):
            continue
        if taxa == moved:
            exact_node = node
            break
        if smallest_container is None or len(taxa) < smallest_container_size:
            smallest_container = node
            smallest_container_size = len(taxa)

    if exact_node is not None:
        parent = exact_node.parent_node
        if parent is None:
            return all_taxa
        return cache.taxa_under_node(parent)

    if smallest_container is not None:
        return cache.taxa_under_node(smallest_container)

    raise ValueError("Moved taxa are not present in tree")


def _strict_signature(
    tree_a: dendropy.Tree,
    tree_b: dendropy.Tree,
    moved_taxa: TaxonTuple,
    cache: _TreeTaxaCache,
) -> MAFEventSignature:
    contexts = sorted(
        [
            _attachment_context(tree_a, moved_taxa, cache),
            _attachment_context(tree_b, moved_taxa, cache),
        ]
    )
    return MAFEventSignature(
        moved_taxa=tuple(sorted(moved_taxa)),
        attachment_contexts=(contexts[0], contexts[1]),
    )


def _symmetric_maf_cuts(
    tree_a: dendropy.Tree,
    tree_b: dendropy.Tree,
    cache: _TreeTaxaCache,
    _topology_a: Optional[Tuple[TaxonTuple, ...]] = None,
    _topology_b: Optional[Tuple[TaxonTuple, ...]] = None,
) -> Tuple[TaxonTuple, ...]:
    """
    Compute order-symmetric MAF cut taxa sets between two rooted trees.

    Evaluates ``MAF.get_maf_4cut`` in both directions and selects the canonical
    minimum by ``(len(cuts), sorted_cut_labels)``, guaranteeing identical cuts
    regardless of argument order.
    """

    topology_a = _topology_a if _topology_a is not None else cache.topology_signature(tree_a)
    topology_b = _topology_b if _topology_b is not None else cache.topology_signature(tree_b)
    if topology_a == topology_b:
        return ()

    forest_ab = MAF.get_maf_4cut(tree_a, tree_b)
    forest_ba = MAF.get_maf_4cut(tree_b, tree_a)
    cuts_ab = tuple(sorted(_component_taxa(comp, cache) for comp in forest_ab[:-1]))
    cuts_ba = tuple(sorted(_component_taxa(comp, cache) for comp in forest_ba[:-1]))
    if (len(cuts_ab), cuts_ab) <= (len(cuts_ba), cuts_ba):
        return cuts_ab
    return cuts_ba


def extract_maf_event_signatures(
    tree_a: dendropy.Tree,
    tree_b: dendropy.Tree,
    _cache: Optional[_TreeTaxaCache] = None,
    _topology_a: Optional[Tuple[TaxonTuple, ...]] = None,
    _topology_b: Optional[Tuple[TaxonTuple, ...]] = None,
) -> List[PairwiseMAFEvent]:
    """
    Extract symmetric MAF event signatures for the discordance between two trees.
    """

    cache = _cache or _TreeTaxaCache()
    cuts = _symmetric_maf_cuts(
        tree_a,
        tree_b,
        cache,
        _topology_a=_topology_a,
        _topology_b=_topology_b,
    )
    events = []
    for component_index, moved_taxa in enumerate(cuts):
        events.append(
            PairwiseMAFEvent(
                signature=_strict_signature(tree_a, tree_b, moved_taxa, cache),
                component_index=component_index,
                component_count=len(cuts),
            )
        )
    return events


def _default_segment_names(count: int) -> List[str]:
    return [f"segment_{idx + 1}" for idx in range(count)]


def _build_topology_groups(
    tree_path: Sequence[dendropy.Tree],
    segment_names: Sequence[str],
    cache: _TreeTaxaCache,
) -> List[Dict[str, object]]:
    """
    Group segments by identical rooted topology in strict segment-order-invariant order.

    Groups are sorted by descending segment multiplicity and then by canonical
    rooted topology signature (never by first-seen segment index), and group IDs
    are assigned after sorting so identical topology multisets always receive
    identical group IDs under any permutation of input segments.
    """

    groups_by_signature: Dict[Tuple[TaxonTuple, ...], Dict[str, object]] = {}
    for segment_index, tree in enumerate(tree_path):
        signature = cache.topology_signature(tree)
        group = groups_by_signature.setdefault(
            signature,
            {
                "group_id": "",
                "segment_indexes": [],
                "segment_names": [],
                "representative_index": segment_index,
                "topology_signature": [list(clade) for clade in signature],
                "_signature": signature,
                "_canonical_key": _canonical_topology_key(signature),
            },
        )
        group["segment_indexes"].append(segment_index)
        group["segment_names"].append(segment_names[segment_index])

    ordered_groups = sorted(
        groups_by_signature.values(),
        key=lambda item: (-len(item["segment_indexes"]), item["_canonical_key"]),
    )
    for group_idx, group in enumerate(ordered_groups, start=1):
        group["group_id"] = f"topology_{group_idx}"
    return ordered_groups


def _side_from_topology_groups(
    topology_group_ids: Iterable[str],
    topology_group_lookup: Dict[str, Dict[str, object]],
    segment_names: Sequence[str],
) -> Dict[str, object]:
    ordered_group_ids = sorted(topology_group_ids, key=_numeric_suffix)
    segment_indexes = sorted(
        {
            segment_index
            for group_id in ordered_group_ids
            for segment_index in topology_group_lookup[group_id]["segment_indexes"]
        }
    )
    return {
        "topology_group_ids": ordered_group_ids,
        "segment_indexes": segment_indexes,
        "segment_names": [segment_names[index] for index in segment_indexes],
    }


def _canonical_segment_set_split(
    side_a: Dict[str, object],
    side_b: Dict[str, object],
) -> List[Dict[str, object]]:
    return sorted(
        [side_a, side_b],
        key=lambda side: (
            tuple(_numeric_suffix(gid) for gid in side["topology_group_ids"]),
            tuple(side["segment_indexes"]),
        ),
    )


def _numeric_suffix(value: str) -> Tuple[str, int]:
    prefix, _, suffix = value.rpartition("_")
    if suffix.isdigit():
        return prefix, int(suffix)
    return value, -1


def _segment_set_events_from_clusters(
    event_clusters: Sequence[Dict[str, object]],
    topology_groups: Sequence[Dict[str, object]],
    segment_names: Sequence[str],
) -> List[Dict[str, object]]:
    """
    Project pairwise MAF clusters onto order-invariant segment-set splits.

    Each pairwise MAF observation says that two topology groups sit on opposite
    sides of the same event signature. A bipartite coloring over those
    observations gives the maximal segment sets supporting that signature.
    """

    topology_group_lookup = {
        group["group_id"]: group
        for group in topology_groups
    }
    segment_set_events = []

    for cluster in event_clusters:
        adjacency: Dict[str, set] = {}
        for observation in cluster["observations"]:
            group_a, group_b = observation["topology_group_ids"]
            adjacency.setdefault(group_a, set()).add(group_b)
            adjacency.setdefault(group_b, set()).add(group_a)

        visited = set()
        ordered_starts = sorted(adjacency, key=_numeric_suffix)
        emitted_component_index = 0
        for start in ordered_starts:
            if start in visited:
                continue
            emitted_component_index += 1

            colors = {start: 0}
            queue = deque([start])
            visited.add(start)
            ambiguous = False

            while queue:
                group_id = queue.popleft()
                for neighbor_id in sorted(adjacency[group_id], key=_numeric_suffix):
                    expected_color = 1 - colors[group_id]
                    if neighbor_id not in colors:
                        colors[neighbor_id] = expected_color
                        visited.add(neighbor_id)
                        queue.append(neighbor_id)
                    elif colors[neighbor_id] != expected_color:
                        ambiguous = True

            component_groups = set(colors)
            component_observation_count = sum(
                1
                for observation in cluster["observations"]
                if observation["topology_group_ids"][0] in component_groups
                and observation["topology_group_ids"][1] in component_groups
            )

            side_a_ids = [group_id for group_id, color in colors.items() if color == 0]
            side_b_ids = [group_id for group_id, color in colors.items() if color == 1]
            side_a = _side_from_topology_groups(
                side_a_ids,
                topology_group_lookup,
                segment_names,
            )
            side_b = _side_from_topology_groups(
                side_b_ids,
                topology_group_lookup,
                segment_names,
            )
            split = _canonical_segment_set_split(side_a, side_b)
            segment_indexes = sorted(
                {
                    index
                    for side in split
                    for index in side["segment_indexes"]
                }
            )

            segment_set_events.append(
                {
                    "segment_set_event_id": (
                        f"segment_set_event_{len(segment_set_events) + 1}"
                    ),
                    "source_maf_event_cluster_ids": [cluster["cluster_id"]],
                    "source_maf_event_cluster_count": 1,
                    "moved_taxa": cluster["moved_taxa"],
                    "attachment_contexts": cluster["attachment_contexts"],
                    "segment_set_split": split,
                    "segment_indexes": segment_indexes,
                    "segment_names": [
                        segment_names[index]
                        for index in segment_indexes
                    ],
                    "topology_group_ids": sorted(colors, key=_numeric_suffix),
                    "bipartite_segment_split": not ambiguous,
                    "pairwise_observation_count": component_observation_count,
                    "component_index": emitted_component_index,
                }
            )

    return segment_set_events


def _build_canonical_mst(
    n_groups: int,
    pair_cuts: Dict[Tuple[int, int], Tuple[TaxonTuple, ...]],
) -> Tuple[List[Tuple[int, int, Tuple[TaxonTuple, ...]]], Dict[int, set]]:
    """
    Build a deterministic Minimum Spanning Tree over canonical topology groups
    weighted by symmetric rSPR distance, breaking ties strictly by canonical
    cut sets and topology group indices.
    """

    edges = sorted(
        (len(pair_cuts[(i, j)]), pair_cuts[(i, j)], i, j)
        for i in range(n_groups)
        for j in range(i + 1, n_groups)
    )
    parent = list(range(n_groups))

    def _find(node: int) -> int:
        while parent[node] != node:
            parent[node] = parent[parent[node]]
            node = parent[node]
        return node

    mst_edges: List[Tuple[int, int, Tuple[TaxonTuple, ...]]] = []
    mst_adj: Dict[int, set] = defaultdict(set)
    for _weight, cuts, i, j in edges:
        root_i = _find(i)
        root_j = _find(j)
        if root_i != root_j:
            parent[root_i] = root_j
            mst_edges.append((i, j, cuts))
            mst_adj[i].add(j)
            mst_adj[j].add(i)
    return mst_edges, mst_adj


def _mst_edge_bipartition(
    n_groups: int,
    mst_adj: Dict[int, set],
    u: int,
    v: int,
) -> Tuple[List[int], List[int]]:
    side_u = {u}
    queue = deque([u])
    while queue:
        cur = queue.popleft()
        for neighbor in mst_adj[cur]:
            if (cur == u and neighbor == v) or (cur == v and neighbor == u):
                continue
            if neighbor not in side_u:
                side_u.add(neighbor)
                queue.append(neighbor)
    side_v = sorted(set(range(n_groups)) - side_u)
    return sorted(side_u), side_v


def _correlation_clustering_cost(
    clusters: Sequence[Sequence[int]],
    disagree_matrix: Sequence[Sequence[int]],
) -> int:
    cost = 0
    n_clusters = len(clusters)
    for ci in range(n_clusters):
        cl_a = clusters[ci]
        for idx_a in range(len(cl_a)):
            u = cl_a[idx_a]
            for idx_b in range(idx_a + 1, len(cl_a)):
                cost += disagree_matrix[u][cl_a[idx_b]]
        for cj in range(ci + 1, n_clusters):
            cl_b = clusters[cj]
            for u in cl_a:
                for v in cl_b:
                    cost += 1 - disagree_matrix[u][v]
    return cost


def _canonicalize_partition(clusters: Sequence[Sequence[int]]) -> List[List[int]]:
    return sorted([sorted(cluster) for cluster in clusters if cluster], key=lambda cl: cl[0])


def _exact_correlation_clustering(
    n_groups: int,
    disagree_matrix: Sequence[Sequence[int]],
    min_clusters: int = 2,
) -> List[List[int]]:
    """
    Exact minimum-cost correlation clustering for small topology-group counts.

    Minimizes the number of violated pairs:
      sum_{same state} D[i][j] + sum_{different state} (1 - D[i][j])
    with deterministic canonical tie-breaking (preferring fewer states, then
    lexicographically smallest canonical partition).
    """

    best_key: Optional[Tuple[int, int, Tuple[Tuple[int, ...], ...]]] = None
    best_part: Optional[Tuple[Tuple[int, ...], ...]] = None
    clusters: List[List[int]] = []

    def _backtrack(idx: int, current_cost: int) -> None:
        nonlocal best_key, best_part
        if best_key is not None and current_cost > best_key[0]:
            return
        if idx == n_groups:
            if len(clusters) < min_clusters:
                return
            part = tuple(tuple(cl) for cl in clusters)
            key = (current_cost, len(clusters), part)
            if best_key is None or key < best_key:
                best_key = key
                best_part = part
            return

        for ci, cl in enumerate(clusters):
            add_cost = 0
            for other_i, other_cl in enumerate(clusters):
                if other_i == ci:
                    for member in other_cl:
                        add_cost += disagree_matrix[idx][member]
                else:
                    for member in other_cl:
                        add_cost += 1 - disagree_matrix[idx][member]
            cl.append(idx)
            _backtrack(idx + 1, current_cost + add_cost)
            cl.pop()

        add_cost = 0
        for other_cl in clusters:
            for member in other_cl:
                add_cost += 1 - disagree_matrix[idx][member]
        clusters.append([idx])
        _backtrack(idx + 1, current_cost + add_cost)
        clusters.pop()

    _backtrack(0, 0)
    if best_part is None:
        return [[idx] for idx in range(n_groups)]
    return [list(cl) for cl in best_part]


def _greedy_correlation_clustering(
    n_groups: int,
    disagree_matrix: Sequence[Sequence[int]],
    min_clusters: int = 2,
) -> List[List[int]]:
    """
    Deterministic canonical correlation clustering for larger topology-group counts.
    """

    clusters: List[List[int]] = [[idx] for idx in range(n_groups)]

    while len(clusters) > min_clusters:
        best_merge = None
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                delta = 0
                for u in clusters[i]:
                    for v in clusters[j]:
                        delta += 2 * disagree_matrix[u][v] - 1
                if delta <= 0:
                    cand = (delta, i, j)
                    if best_merge is None or cand < best_merge:
                        best_merge = cand
        if best_merge is None:
            break
        _, i, j = best_merge
        clusters[i] = sorted(clusters[i] + clusters[j])
        clusters.pop(j)
        clusters = _canonicalize_partition(clusters)

    # Single-node deterministic local refinement to convergence.
    improved = True
    while improved:
        improved = False
        base_cost = _correlation_clustering_cost(clusters, disagree_matrix)
        best_move = None
        for src_i, src_cl in enumerate(clusters):
            if len(src_cl) == 1 and len(clusters) <= min_clusters:
                continue
            for node in src_cl:
                for dst_i in range(len(clusters) + 1):
                    if dst_i == src_i:
                        continue
                    candidate = [list(cl) for cl in clusters]
                    candidate[src_i].remove(node)
                    if dst_i == len(clusters):
                        candidate.append([node])
                    else:
                        candidate[dst_i].append(node)
                    candidate = _canonicalize_partition(candidate)
                    if len(candidate) < min_clusters:
                        continue
                    cand_cost = _correlation_clustering_cost(candidate, disagree_matrix)
                    if cand_cost < base_cost:
                        cand_part = tuple(tuple(cl) for cl in candidate)
                        move_key = (cand_cost, len(candidate), cand_part)
                        if best_move is None or move_key < best_move[0]:
                            best_move = (move_key, candidate)
        if best_move is not None:
            clusters = best_move[1]
            improved = True

    return _canonicalize_partition(clusters)


def _partition_position_states(
    n_groups: int,
    disagree_matrix: Sequence[Sequence[int]],
    min_clusters: int = 2,
) -> List[List[int]]:
    if n_groups <= 1:
        return [list(range(n_groups))] if n_groups == 1 else []
    if n_groups == 2:
        return [[0], [1]]
    if n_groups <= _EXACT_CC_MAX_GROUPS:
        return _exact_correlation_clustering(
            n_groups,
            disagree_matrix,
            min_clusters=min_clusters,
        )
    return _greedy_correlation_clustering(
        n_groups,
        disagree_matrix,
        min_clusters=min_clusters,
    )


def _lift_peeled_clade(
    group_trees: Sequence[dendropy.Tree],
    core_set: FrozenSet[str],
    peel_set: FrozenSet[str],
    n_all_taxa: int,
    cache: _TreeTaxaCache,
) -> FrozenSet[str]:
    """
    Map a multi-tip clade cut discovered after peeling mobile singletons back to
    its unpeeled ancestral clade across the original segment trees.

    For each tree, selects only the smallest clade (MRCA) whose unpeeled leaf set
    matches ``core_set``, avoiding ancestors that absorb unrelated peeled outgroups,
    and returns the canonical lower-median clade across matching trees.
    """

    exact_matches: List[FrozenSet[str]] = []
    for tree in group_trees:
        best_clade: Optional[FrozenSet[str]] = None
        for node in tree.postorder_node_iter():
            taxa = cache.taxa_under_node_set(node)
            if len(taxa) >= n_all_taxa:
                continue
            if (taxa - peel_set) == core_set:
                if best_clade is None or len(taxa) < len(best_clade):
                    best_clade = taxa
        if best_clade is not None:
            exact_matches.append(best_clade)

    if exact_matches:
        exact_matches.sort(key=lambda cl: (len(cl), tuple(sorted(cl))))
        return exact_matches[(len(exact_matches) - 1) // 2]

    approx_matches: List[FrozenSet[str]] = []
    for tree in group_trees:
        best_cand = None
        for node in tree.postorder_node_iter():
            taxa = cache.taxa_under_node_set(node)
            if len(taxa) >= n_all_taxa:
                continue
            unpeeled = taxa - peel_set
            if not unpeeled:
                continue
            score = _jaccard(unpeeled, core_set)
            if score >= _LIFT_APPROX_JACCARD_THRESHOLD:
                cand = (score, -len(taxa), tuple(sorted(taxa)), taxa)
                if best_cand is None or cand[:3] > best_cand[:3]:
                    best_cand = cand
        if best_cand is not None:
            approx_matches.append(best_cand[3])

    if approx_matches:
        approx_matches.sort(key=lambda cl: (len(cl), tuple(sorted(cl))))
        return approx_matches[(len(approx_matches) - 1) // 2]

    return core_set


def _select_anchor_state(
    states: Sequence[Sequence[int]],
    topology_groups: Sequence[Dict[str, object]],
) -> List[int]:
    """
    Deterministically select the anchor (reference) position state among ``m >= 2``
    states: largest total segment count, breaking ties by canonical topology order.
    """

    return list(
        max(
            states,
            key=lambda state: (
                sum(len(topology_groups[idx]["segment_indexes"]) for idx in state),
                tuple(-idx for idx in sorted(state)),
            ),
        )
    )


def cluster_reassortment_events(
    tree_path: Sequence[dendropy.Tree],
    segment_names: Optional[Sequence[str]] = None,
) -> Dict[str, object]:
    """
    Cluster reassortment events across unordered segment trees with strict
    segment-order invariance.

    Uses canonical topology grouping, symmetric pairwise MAF cuts, a canonical
    Minimum Spanning Tree (MST) over distinct topologies, multi-tip clade
    coalescing with mobile-singleton peeling to prevent ancestral clade
    shattering, and correlation clustering over position-state disagreement
    matrices to avoid all-pairs duplication and parent-perturbation inflation
    while preserving genuine multi-position clade moves (m positions -> m - 1 events).
    """

    if segment_names is None:
        segment_names = _default_segment_names(len(tree_path))
    if len(segment_names) != len(tree_path):
        raise ValueError("segment_names must match tree_path length")

    cache = _TreeTaxaCache()
    topology_groups = _build_topology_groups(tree_path, segment_names, cache)
    n_groups = len(topology_groups)

    public_topology_groups = [
        {
            key: value
            for key, value in group.items()
            if key not in {"representative_index", "_signature", "_canonical_key"}
        }
        for group in topology_groups
    ]

    if n_groups <= 1:
        return {
            "event_cluster_count": 0,
            "pairwise_maf_event_cluster_count": 0,
            "event_clusters": [],
            "segment_set_event_count": 0,
            "segment_set_events": [],
            "segment_topology_groups": public_topology_groups,
            "pairwise_comparisons": [],
        }

    group_trees = [tree_path[group["representative_index"]] for group in topology_groups]
    topology_group_lookup = {
        group["group_id"]: group
        for group in topology_groups
    }

    pair_cuts: Dict[Tuple[int, int], Tuple[TaxonTuple, ...]] = {}
    pair_events_map: Dict[Tuple[int, int], List[PairwiseMAFEvent]] = {}
    pairwise_comparisons = []

    for i in range(n_groups):
        for j in range(i + 1, n_groups):
            group_a = topology_groups[i]
            group_b = topology_groups[j]
            cuts = _symmetric_maf_cuts(
                group_trees[i],
                group_trees[j],
                cache,
                _topology_a=group_a["_signature"],
                _topology_b=group_b["_signature"],
            )
            pair_cuts[(i, j)] = cuts
            pair_cuts[(j, i)] = cuts

            pair_events = [
                PairwiseMAFEvent(
                    signature=_strict_signature(group_trees[i], group_trees[j], moved_taxa, cache),
                    component_index=component_index,
                    component_count=len(cuts),
                )
                for component_index, moved_taxa in enumerate(cuts)
            ]
            pair_events_map[(i, j)] = pair_events
            pair_events_map[(j, i)] = pair_events
            pairwise_comparisons.append(
                {
                    "topology_group_ids": [group_a["group_id"], group_b["group_id"]],
                    "segment_indexes": [group_a["segment_indexes"], group_b["segment_indexes"]],
                    "segment_names": [group_a["segment_names"], group_b["segment_names"]],
                    "event_signatures": [event.signature.to_dict() for event in pair_events],
                }
            )

    mst_edges, mst_adj = _build_canonical_mst(n_groups, pair_cuts)
    mst_edges_by_cut: Dict[TaxonTuple, List[Tuple[int, int]]] = defaultdict(list)
    singleton_mst_counts: Counter = Counter()
    for u, v, cuts in mst_edges:
        for cut in cuts:
            mst_edges_by_cut[cut].append((u, v))
            if len(cut) == 1:
                singleton_mst_counts[cut[0]] += 1

    singletons = sorted(cut for cut in mst_edges_by_cut if len(cut) == 1)
    raw_multitips = sorted(cut for cut in mst_edges_by_cut if len(cut) >= 2)

    # Mobile-singleton peeling pass: when nested downstream singletons move across
    # multiple MST edges, peeling them reveals intact ancestral multi-tip clade shifts
    # without mutating input trees.
    peeled_items: List[Dict[str, object]] = []
    peel_taxa = frozenset(
        taxon
        for taxon, count in singleton_mst_counts.items()
        if count >= _PEEL_MIN_MST_EDGES
    )
    all_taxa = frozenset(cache.tree_taxa(group_trees[0]))
    keep_taxa = sorted(all_taxa - peel_taxa)
    if peel_taxa and len(keep_taxa) >= _PEEL_MIN_REMAINING_TAXA:
        peeled_cache = _TreeTaxaCache()
        peeled_trees = []
        for tree in group_trees:
            cloned = tree.clone(depth=2)
            cloned.retain_taxa_with_labels(keep_taxa)
            peeled_trees.append(cloned)

        peeled_pair_cuts: Dict[Tuple[int, int], Tuple[TaxonTuple, ...]] = {}
        for i in range(n_groups):
            for j in range(i + 1, n_groups):
                pcuts = _symmetric_maf_cuts(peeled_trees[i], peeled_trees[j], peeled_cache)
                peeled_pair_cuts[(i, j)] = pcuts
                peeled_pair_cuts[(j, i)] = pcuts

        peeled_mst_edges, peeled_mst_adj = _build_canonical_mst(n_groups, peeled_pair_cuts)
        peeled_mst_edges_by_cut: Dict[TaxonTuple, List[Tuple[int, int]]] = defaultdict(list)
        for u, v, pcuts in peeled_mst_edges:
            for pcut in pcuts:
                if len(pcut) >= 2:
                    peeled_mst_edges_by_cut[pcut].append((u, v))

        for core_cut in sorted(peeled_mst_edges_by_cut):
            core_set = frozenset(core_cut)
            lifted_set = _lift_peeled_clade(
                group_trees,
                core_set,
                peel_taxa,
                len(all_taxa),
                cache,
            )
            peeled_items.append(
                {
                    "clade": tuple(sorted(lifted_set)),
                    "source": "peeled",
                    "core": core_set,
                    "mst_edges": peeled_mst_edges_by_cut[core_cut],
                    "adj": peeled_mst_adj,
                    "pcuts": peeled_pair_cuts,
                }
            )

    # Coalesce overlapping multi-tip cuts (both raw MST and peeled-lifted) into
    # unified multi-tip families so nested singletons do not duplicate a clade shift.
    multitip_items: List[Dict[str, object]] = [
        {
            "clade": cut,
            "source": "raw",
            "core": None,
            "mst_edges": mst_edges_by_cut[cut],
            "adj": mst_adj,
            "pcuts": None,
        }
        for cut in raw_multitips
    ] + peeled_items
    multitip_items.sort(
        key=lambda item: (-len(item["clade"]), 0 if item["source"] == "peeled" else 1, item["clade"])
    )

    multitip_families: List[List[Dict[str, object]]] = []
    assigned = [False] * len(multitip_items)
    for idx_i, item_i in enumerate(multitip_items):
        if assigned[idx_i]:
            continue
        assigned[idx_i] = True
        family = [item_i]
        rep_set = frozenset(item_i["clade"])
        for idx_j in range(idx_i + 1, len(multitip_items)):
            if assigned[idx_j]:
                continue
            cand_set = frozenset(multitip_items[idx_j]["clade"])
            if _jaccard(rep_set, cand_set) >= _MULTITIP_JACCARD_THRESHOLD:
                assigned[idx_j] = True
                family.append(multitip_items[idx_j])
        multitip_families.append(family)

    # Decompose each moved singleton and multi-tip family into m - 1 canonical
    # position-state splits across the G topology groups.
    raw_event_specs: List[Dict[str, object]] = []

    def _emit_states(
        moved_taxa: TaxonTuple,
        disagree_matrix: List[List[int]],
        total_disagreements: int,
        fallback_mst_edges: Sequence[Tuple[int, int]],
        fallback_adj: Dict[int, set],
    ) -> None:
        if total_disagreements == 0:
            return
        if total_disagreements == 1 and len(fallback_mst_edges) == 1:
            edge_u, edge_v = fallback_mst_edges[0]
            if edge_v in fallback_adj.get(edge_u, ()):
                states = list(_mst_edge_bipartition(n_groups, fallback_adj, edge_u, edge_v))
            else:
                states = _partition_position_states(n_groups, disagree_matrix, min_clusters=2)
        else:
            states = _partition_position_states(n_groups, disagree_matrix, min_clusters=2)

        if len(states) < 2:
            return

        anchor = _select_anchor_state(states, topology_groups)
        emitted_idx = 0
        for state in states:
            if state == anchor:
                continue
            emitted_idx += 1
            other_state = sorted(set(range(n_groups)) - set(state))
            side_a = _side_from_topology_groups(
                [topology_groups[idx]["group_id"] for idx in state],
                topology_group_lookup,
                segment_names,
            )
            side_b = _side_from_topology_groups(
                [topology_groups[idx]["group_id"] for idx in other_state],
                topology_group_lookup,
                segment_names,
            )
            split = _canonical_segment_set_split(side_a, side_b)
            side_0_indices = sorted(
                idx
                for idx in range(n_groups)
                if topology_groups[idx]["group_id"] in split[0]["topology_group_ids"]
            )
            side_1_indices = sorted(
                idx
                for idx in range(n_groups)
                if topology_groups[idx]["group_id"] in split[1]["topology_group_ids"]
            )

            # Collect pairwise observations supporting this split across side_0 x side_1.
            observations = []
            for idx_a in side_0_indices:
                for idx_b in side_1_indices:
                    if disagree_matrix[idx_a][idx_b] == 1:
                        lo, hi = (idx_a, idx_b) if idx_a < idx_b else (idx_b, idx_a)
                        group_lo = topology_groups[lo]
                        group_hi = topology_groups[hi]
                        cuts_pair = pair_cuts[(lo, hi)]
                        comp_index = 0
                        for c_idx, cut in enumerate(cuts_pair):
                            if cut == moved_taxa:
                                comp_index = c_idx
                                break
                        observations.append(
                            {
                                "topology_group_ids": [group_lo["group_id"], group_hi["group_id"]],
                                "segment_indexes": [group_lo["segment_indexes"], group_hi["segment_indexes"]],
                                "segment_names": [group_lo["segment_names"], group_hi["segment_names"]],
                                "component_index": comp_index,
                                "component_count": len(cuts_pair),
                            }
                        )
            if not observations:
                lo, hi = (
                    (side_0_indices[0], side_1_indices[0])
                    if side_0_indices[0] < side_1_indices[0]
                    else (side_1_indices[0], side_0_indices[0])
                )
                group_lo = topology_groups[lo]
                group_hi = topology_groups[hi]
                observations.append(
                    {
                        "topology_group_ids": [group_lo["group_id"], group_hi["group_id"]],
                        "segment_indexes": [group_lo["segment_indexes"], group_hi["segment_indexes"]],
                        "segment_names": [group_lo["segment_names"], group_hi["segment_names"]],
                        "component_index": 0,
                        "component_count": len(pair_cuts[(lo, hi)]),
                    }
                )

            signature = _strict_signature(
                group_trees[side_0_indices[0]],
                group_trees[side_1_indices[0]],
                moved_taxa,
                cache,
            )
            split_key = (
                moved_taxa,
                tuple(split[0]["topology_group_ids"]),
                tuple(split[1]["topology_group_ids"]),
            )
            raw_event_specs.append(
                {
                    "sort_key": split_key,
                    "moved_taxa": moved_taxa,
                    "signature": signature,
                    "split": split,
                    "observations": observations,
                    "component_index": emitted_idx,
                }
            )

    for cut in singletons:
        disagree_matrix = [[0] * n_groups for _ in range(n_groups)]
        total_d = 0
        for i in range(n_groups):
            for j in range(i + 1, n_groups):
                if cut in pair_cuts[(i, j)]:
                    disagree_matrix[i][j] = 1
                    disagree_matrix[j][i] = 1
                    total_d += 1
        _emit_states(
            cut,
            disagree_matrix,
            total_d,
            mst_edges_by_cut[cut],
            mst_adj,
        )

    for family in multitip_families:
        rep_clade = family[0]["clade"]
        rep_set = frozenset(rep_clade)
        disagree_matrix = [[0] * n_groups for _ in range(n_groups)]
        total_d = 0
        for i in range(n_groups):
            for j in range(i + 1, n_groups):
                matched = any(
                    _jaccard(frozenset(cut), rep_set) >= _MULTITIP_JACCARD_THRESHOLD
                    for cut in pair_cuts[(i, j)]
                    if len(cut) >= 2
                )
                if not matched:
                    for item in family:
                        if item["source"] == "peeled" and item["pcuts"] is not None:
                            if any(
                                _jaccard(frozenset(pcut), item["core"]) >= _MULTITIP_JACCARD_THRESHOLD
                                for pcut in item["pcuts"][(i, j)]
                                if len(pcut) >= 2
                            ):
                                matched = True
                                break
                if matched:
                    disagree_matrix[i][j] = 1
                    disagree_matrix[j][i] = 1
                    total_d += 1
        _emit_states(
            rep_clade,
            disagree_matrix,
            total_d,
            family[0]["mst_edges"],
            family[0]["adj"],
        )

    # Deduplicate any identical (moved_taxa, canonical_split) entries and sort canonically.
    deduped_specs: Dict[Tuple[object, ...], Dict[str, object]] = {}
    for spec in sorted(raw_event_specs, key=lambda item: item["sort_key"]):
        deduped_specs.setdefault(spec["sort_key"], spec)

    ordered_specs = sorted(deduped_specs.values(), key=lambda item: item["sort_key"])
    event_clusters = []
    segment_set_events = []

    for event_idx, spec in enumerate(ordered_specs, start=1):
        cluster_id = f"maf_event_{event_idx}"
        split = spec["split"]
        segment_indexes = sorted(
            {
                index
                for side in split
                for index in side["segment_indexes"]
            }
        )
        all_group_ids = sorted(
            {
                gid
                for side in split
                for gid in side["topology_group_ids"]
            },
            key=_numeric_suffix,
        )
        sig_dict = spec["signature"].to_dict()
        observations = spec["observations"]

        event_clusters.append(
            {
                "cluster_id": cluster_id,
                **sig_dict,
                "segment_indexes": segment_indexes,
                "segment_names": sorted(segment_names[index] for index in segment_indexes),
                "topology_group_ids": all_group_ids,
                "observations": observations,
            }
        )
        segment_set_events.append(
            {
                "segment_set_event_id": f"segment_set_event_{event_idx}",
                "source_maf_event_cluster_ids": [cluster_id],
                "source_maf_event_cluster_count": 1,
                "moved_taxa": sig_dict["moved_taxa"],
                "attachment_contexts": sig_dict["attachment_contexts"],
                "segment_set_split": split,
                "segment_indexes": segment_indexes,
                "segment_names": [segment_names[index] for index in segment_indexes],
                "topology_group_ids": all_group_ids,
                "bipartite_segment_split": True,
                "pairwise_observation_count": len(observations),
                "component_index": spec["component_index"],
            }
        )

    return {
        "event_cluster_count": len(event_clusters),
        "pairwise_maf_event_cluster_count": len(event_clusters),
        "event_clusters": event_clusters,
        "segment_set_event_count": len(segment_set_events),
        "segment_set_events": segment_set_events,
        "segment_topology_groups": public_topology_groups,
        "pairwise_comparisons": pairwise_comparisons,
    }
