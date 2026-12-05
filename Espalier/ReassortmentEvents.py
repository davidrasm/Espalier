##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
############################

from collections import deque
from dataclasses import dataclass
from itertools import combinations
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Tuple
from weakref import WeakKeyDictionary

import dendropy

from Espalier import MAF


TaxonTuple = Tuple[str, ...]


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


def topology_signature(tree: dendropy.Tree) -> Tuple[TaxonTuple, ...]:
    """
    Return a rooted-topology signature that ignores branch lengths.
    """

    return _TreeTaxaCache().topology_signature(tree)


def _component_taxa(component: dendropy.Tree, cache: _TreeTaxaCache) -> TaxonTuple:
    return cache.tree_taxa(component)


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


def extract_maf_event_signatures(
    tree_a: dendropy.Tree,
    tree_b: dendropy.Tree,
    _cache: Optional[_TreeTaxaCache] = None,
    _topology_a: Optional[Tuple[TaxonTuple, ...]] = None,
    _topology_b: Optional[Tuple[TaxonTuple, ...]] = None,
) -> List[PairwiseMAFEvent]:
    """
    Extract strict MAF event signatures for the discordance between two trees.
    """

    cache = _cache or _TreeTaxaCache()
    topology_a = _topology_a if _topology_a is not None else cache.topology_signature(tree_a)
    topology_b = _topology_b if _topology_b is not None else cache.topology_signature(tree_b)
    if topology_a == topology_b:
        return []

    forest = MAF.get_maf_4cut(tree_a, tree_b)
    components = list(forest[:-1])
    events = []
    for component_index, component in enumerate(components):
        moved_taxa = _component_taxa(component, cache)
        events.append(
            PairwiseMAFEvent(
                signature=_strict_signature(tree_a, tree_b, moved_taxa, cache),
                component_index=component_index,
                component_count=len(components),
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
    groups_by_signature: Dict[Tuple[TaxonTuple, ...], Dict[str, object]] = {}
    for segment_index, tree in enumerate(tree_path):
        signature = cache.topology_signature(tree)
        group = groups_by_signature.setdefault(
            signature,
            {
                "group_id": f"topology_{len(groups_by_signature) + 1}",
                "segment_indexes": [],
                "segment_names": [],
                "representative_index": segment_index,
                "topology_signature": [list(clade) for clade in signature],
                "_signature": signature,
            },
        )
        group["segment_indexes"].append(segment_index)
        group["segment_names"].append(segment_names[segment_index])

    return sorted(groups_by_signature.values(), key=lambda item: item["segment_indexes"][0])


def _side_from_topology_groups(
    topology_group_ids: Iterable[str],
    topology_group_lookup: Dict[str, Dict[str, object]],
    segment_names: Sequence[str],
) -> Dict[str, object]:
    segment_indexes = sorted(
        {
            segment_index
            for group_id in topology_group_ids
            for segment_index in topology_group_lookup[group_id]["segment_indexes"]
        }
    )
    return {
        "topology_group_ids": sorted(topology_group_ids),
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
            tuple(side["segment_indexes"]),
            tuple(side["topology_group_ids"]),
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
    Project strict pairwise MAF clusters onto order-invariant segment-set splits.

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
        for component_index, start in enumerate(ordered_starts, start=1):
            if start in visited:
                continue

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
                    "pairwise_observation_count": len(cluster["observations"]),
                    "component_index": component_index,
                }
            )

    return segment_set_events


def cluster_reassortment_events(
    tree_path: Sequence[dendropy.Tree],
    segment_names: Optional[Sequence[str]] = None,
) -> Dict[str, object]:
    """
    Cluster shared MAF signatures across unordered segment topology contrasts.
    """

    if segment_names is None:
        segment_names = _default_segment_names(len(tree_path))
    if len(segment_names) != len(tree_path):
        raise ValueError("segment_names must match tree_path length")

    cache = _TreeTaxaCache()
    topology_groups = _build_topology_groups(tree_path, segment_names, cache)
    clusters: Dict[MAFEventSignature, Dict[str, object]] = {}
    pairwise_comparisons = []

    for group_a, group_b in combinations(topology_groups, 2):
        idx_a = group_a["representative_index"]
        idx_b = group_b["representative_index"]
        pair_events = extract_maf_event_signatures(
            tree_path[idx_a],
            tree_path[idx_b],
            _cache=cache,
            _topology_a=group_a["_signature"],
            _topology_b=group_b["_signature"],
        )
        comparison = {
            "topology_group_ids": [group_a["group_id"], group_b["group_id"]],
            "segment_indexes": [group_a["segment_indexes"], group_b["segment_indexes"]],
            "segment_names": [group_a["segment_names"], group_b["segment_names"]],
            "event_signatures": [event.signature.to_dict() for event in pair_events],
        }
        pairwise_comparisons.append(comparison)

        for event in pair_events:
            cluster = clusters.setdefault(
                event.signature,
                {
                    "signature": event.signature,
                    "observations": [],
                    "segment_indexes": set(),
                    "segment_names": set(),
                    "topology_group_ids": set(),
                },
            )
            cluster["observations"].append(
                {
                    "topology_group_ids": [group_a["group_id"], group_b["group_id"]],
                    "segment_indexes": [group_a["segment_indexes"], group_b["segment_indexes"]],
                    "segment_names": [group_a["segment_names"], group_b["segment_names"]],
                    "component_index": event.component_index,
                    "component_count": event.component_count,
                }
            )
            cluster["segment_indexes"].update(group_a["segment_indexes"])
            cluster["segment_indexes"].update(group_b["segment_indexes"])
            cluster["segment_names"].update(group_a["segment_names"])
            cluster["segment_names"].update(group_b["segment_names"])
            cluster["topology_group_ids"].update([group_a["group_id"], group_b["group_id"]])

    event_clusters = []
    for cluster_index, signature in enumerate(sorted(clusters), start=1):
        cluster = clusters[signature]
        event_clusters.append(
            {
                "cluster_id": f"maf_event_{cluster_index}",
                **signature.to_dict(),
                "segment_indexes": sorted(cluster["segment_indexes"]),
                "segment_names": sorted(cluster["segment_names"]),
                "topology_group_ids": sorted(cluster["topology_group_ids"]),
                "observations": cluster["observations"],
            }
        )

    segment_set_events = _segment_set_events_from_clusters(
        event_clusters,
        topology_groups,
        segment_names,
    )

    return {
        "event_cluster_count": len(event_clusters),
        "pairwise_maf_event_cluster_count": len(event_clusters),
        "event_clusters": event_clusters,
        "segment_set_event_count": len(segment_set_events),
        "segment_set_events": segment_set_events,
        "segment_topology_groups": [
            {
                key: value
                for key, value in group.items()
                if key not in {"representative_index", "_signature"}
            }
            for group in topology_groups
        ],
        "pairwise_comparisons": pairwise_comparisons,
    }
