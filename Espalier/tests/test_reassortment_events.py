import dendropy

from Espalier.ReassortmentEvents import (
    cluster_reassortment_events,
    extract_maf_event_signatures,
    topology_signature,
)


def _tree(newick, taxa=None):
    if taxa is None:
        taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting="default-rooted",
        taxon_namespace=taxa,
        preserve_underscores=True,
    )


def _newick(tree):
    return tree.as_string(
        schema="newick",
        suppress_annotations=True,
        suppress_rooting=True,
    )


def test_identical_segment_trees_produce_zero_clusters():
    taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    tree_a = _tree("(((A,B),(C,D)),E);", taxa)
    tree_b = _tree("(((A,B),(C,D)),E);", taxa)

    summary = cluster_reassortment_events([tree_a, tree_b])

    assert summary["event_cluster_count"] == 0
    assert summary["event_clusters"] == []
    assert summary["segment_set_event_count"] == 0
    assert summary["segment_set_events"] == []
    assert len(summary["segment_topology_groups"]) == 1


def test_a_b_a_segment_pattern_collapses_to_one_cluster():
    taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    topology_a_1 = _tree("(((A,B),(C,D)),E);", taxa)
    topology_b = _tree("(((A,B),C),(D,E));", taxa)
    topology_a_2 = _tree("(((A,B),(C,D)),E);", taxa)

    summary = cluster_reassortment_events(
        [topology_a_1, topology_b, topology_a_2],
        segment_names=["T1", "T2", "T3"],
    )

    assert summary["event_cluster_count"] == 1
    assert summary["event_clusters"][0]["moved_taxa"] == ["D"]
    assert summary["event_clusters"][0]["segment_names"] == ["T1", "T2", "T3"]
    assert summary["segment_set_event_count"] == 1
    assert summary["segment_set_events"][0]["segment_set_split"] == [
        {
            "topology_group_ids": ["topology_1"],
            "segment_indexes": [0, 2],
            "segment_names": ["T1", "T3"],
        },
        {
            "topology_group_ids": ["topology_2"],
            "segment_indexes": [1],
            "segment_names": ["T2"],
        },
    ]
    assert len(summary["segment_topology_groups"]) == 2


def test_repeated_identical_maf_signatures_are_counted_once():
    taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    topology_a_1 = _tree("(((A,B),(C,D)),E);", taxa)
    topology_b_1 = _tree("(((A,B),C),(D,E));", taxa)
    topology_a_2 = _tree("(((A,B),(C,D)),E);", taxa)
    topology_b_2 = _tree("(((A,B),C),(D,E));", taxa)

    summary = cluster_reassortment_events(
        [topology_a_1, topology_b_1, topology_a_2, topology_b_2],
        segment_names=["T1", "T2", "T3", "T4"],
    )

    assert summary["event_cluster_count"] == 1
    assert summary["segment_set_event_count"] == 1
    assert summary["segment_set_events"][0]["segment_set_split"] == [
        {
            "topology_group_ids": ["topology_1"],
            "segment_indexes": [0, 2],
            "segment_names": ["T1", "T3"],
        },
        {
            "topology_group_ids": ["topology_2"],
            "segment_indexes": [1, 3],
            "segment_names": ["T2", "T4"],
        },
    ]
    assert len(summary["event_clusters"][0]["observations"]) == 1


def test_different_moved_subtrees_produce_separate_signatures():
    taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    topology_a = _tree("(((A,B),(C,D)),E);", taxa)
    topology_b = _tree("(((A,B),C),(D,E));", taxa)
    topology_c = _tree("(((A,B),D),(C,E));", taxa)

    events_ab = extract_maf_event_signatures(topology_a, topology_b)
    events_ac = extract_maf_event_signatures(topology_a, topology_c)

    assert {event.signature for event in events_ab} != {
        event.signature for event in events_ac
    }


def test_signature_extraction_does_not_mutate_input_trees():
    taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    topology_a = _tree("(((A,B),(C,D)),E);", taxa)
    topology_b = _tree("(((A,B),C),(D,E));", taxa)
    before_a = _newick(topology_a)
    before_b = _newick(topology_b)

    extract_maf_event_signatures(topology_a, topology_b)

    assert _newick(topology_a) == before_a
    assert _newick(topology_b) == before_b
    assert topology_signature(topology_a) != topology_signature(topology_b)


def test_cluster_counts_are_stable_across_repeated_calls():
    """
        Temporary MAF components used to be cached by id(), which CPython can reuse after
        GC. That made the same tree path report different cluster counts across calls.
    """

    taxa = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    trees = [
        _tree("(((A,B),(C,D)),E);", taxa),
        _tree("(((A,B),C),(D,E));", taxa),
        _tree("(((A,B),(C,D)),E);", taxa),
        _tree("(((A,C),(B,D)),E);", taxa),
    ]

    counts = []
    for _ in range(12):
        summary = cluster_reassortment_events(
            [tree.clone(depth=2) for tree in trees],
            segment_names=["T1", "T2", "T3", "T4"],
        )
        counts.append(
            (
                summary["event_cluster_count"],
                summary["pairwise_maf_event_cluster_count"],
                summary["segment_set_event_count"],
                len(summary["segment_topology_groups"]),
            )
        )

    assert len(set(counts)) == 1
    assert counts[0][0] > 0

