from pathlib import Path
import random

import dendropy
import numpy as np
import pytest
import tskit

from Espalier.ARGBuilder import _jitter_coal_times, add_path_rec_nodes
from Espalier.ARGNodeTypes import (
    RECOMBINANT_FLAG,
    SAMPLE_FLAG,
    pair_recombination_events_from_arrays,
    summarize_recombination_events,
)
import Espalier.ModernDendro2TSConverter as ModernConverter
from Espalier.ReassortmentEvents import (
    cluster_reassortment_events,
    extract_maf_event_signatures,
)
from Espalier.Reconciler import reconcile_linked_heights
from Espalier.SCARLikelihood import BoundarySCAR, SCAR


COALRE_MCC_DIR = Path(
    "/Users/ricardorivero/.gemini/antigravity/brain/"
    "fe34aafa-5150-484c-8561-783af0487e6f/scratch/flu_h3n2_swine_2010_2/"
    "extracted/espalier_calibration_H3N2_swine_2010.2/coalre_groundtruth/"
    "mcc_segment_trees"
)
FLU_SEGMENTS_CANON = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]


def _mk_tree(newick, taxon_namespace):
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting="default-rooted",
        taxon_namespace=taxon_namespace,
        preserve_underscores=True,
    )


def _event_fingerprint(summary):
    """Canonical segment-order-invariant fingerprint of clustered reassortment events."""
    rows = []
    for ev in summary["segment_set_events"]:
        split_fp = tuple(
            (
                tuple(side["topology_group_ids"]),
                tuple(sorted(side["segment_names"])),
            )
            for side in ev["segment_set_split"]
        )
        rows.append(
            (
                ev["segment_set_event_id"],
                tuple(ev["moved_taxa"]),
                tuple(tuple(ctx) for ctx in ev["attachment_contexts"]),
                split_fp,
                ev["bipartite_segment_split"],
                ev["pairwise_observation_count"],
                ev["component_index"],
            )
        )
    return (
        summary["segment_set_event_count"],
        summary["event_cluster_count"],
        tuple(rows),
    )


# ---------------------------------------------------------------------------
# 1. ReassortmentEvents.cluster_reassortment_events
# ---------------------------------------------------------------------------


def test_identical_eight_segment_trees_produce_zero_events():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    base = _mk_tree("(((T1,T2),(T3,T4)),((T5,T6),(T7,T8)));", ns)
    trees = [base.clone(depth=2) for _ in range(8)]

    summary = cluster_reassortment_events(trees, segment_names=FLU_SEGMENTS_CANON)

    assert summary["segment_set_event_count"] == 0
    assert summary["event_cluster_count"] == 0
    assert summary["segment_set_events"] == []
    assert summary["event_clusters"] == []
    assert len(summary["segment_topology_groups"]) == 1


def test_extract_maf_event_signatures_is_symmetric():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    t1 = _mk_tree("(((T1,T2),T3),(((T5,T6),T4),(T7,T8)));", ns)
    t3 = _mk_tree("(((T1,T2),T4),((T5,T6),((T7,T8),T3)));", ns)

    ev_13 = extract_maf_event_signatures(t1, t3)
    ev_31 = extract_maf_event_signatures(t3, t1)

    assert [e.signature for e in ev_13] == [e.signature for e in ev_31]
    assert len(ev_13) == 2


def test_non_adjacent_co_transfer_across_eight_segments_is_one_order_invariant_event():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    t0 = _mk_tree("(((T1,T2),(T3,T4)),((T5,T6),(T7,T8)));", ns)
    t1 = _mk_tree("(((T1,T2),T3),(((T5,T6),T4),(T7,T8)));", ns)

    # PB2 (idx 0) and PA (idx 2) co-transfer non-adjacently
    by_seg = {
        seg: (t1 if seg in {"PB2", "PA"} else t0)
        for seg in FLU_SEGMENTS_CANON
    }

    canon = cluster_reassortment_events(
        [by_seg[s] for s in FLU_SEGMENTS_CANON],
        segment_names=FLU_SEGMENTS_CANON,
    )
    assert canon["segment_set_event_count"] == 1
    assert canon["event_cluster_count"] == 1
    ev = canon["segment_set_events"][0]
    assert ev["moved_taxa"] == ["T4"]
    split_sets = {frozenset(side["segment_names"]) for side in ev["segment_set_split"]}
    assert split_sets == {
        frozenset(["PB2", "PA"]),
        frozenset(["PB1", "HA", "NP", "NA", "MP", "NS"]),
    }

    for perm in [sorted(FLU_SEGMENTS_CANON), list(reversed(FLU_SEGMENTS_CANON))]:
        other = cluster_reassortment_events([by_seg[s] for s in perm], segment_names=perm)
        assert _event_fingerprint(other) == _event_fingerprint(canon)


def test_three_independent_events_with_parent_perturbation_exact_and_order_invariant():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    t0 = _mk_tree("(((T1,T2),(T3,T4)),((T5,T6),(T7,T8)));", ns)
    t1 = _mk_tree("(((T1,T2),T3),(((T5,T6),T4),(T7,T8)));", ns)  # T4 moved
    t2 = _mk_tree("((((T1,T2),T6),(T3,T4)),(T5,(T7,T8)));", ns)  # T6 moved
    t3 = _mk_tree("(((T1,T2),T4),((T5,T6),((T7,T8),T3)));", ns)  # T3 moved (perturbs T4 parent!)

    by_seg = {
        "PB2": t0,
        "PB1": t0,
        "PA": t0,
        "HA": t0,
        "NP": t0,
        "NA": t1,
        "MP": t2,
        "NS": t3,
    }
    canon = cluster_reassortment_events(
        [by_seg[s] for s in FLU_SEGMENTS_CANON],
        segment_names=FLU_SEGMENTS_CANON,
    )
    assert canon["segment_set_event_count"] == 3
    assert canon["event_cluster_count"] == 3
    assert [ev["moved_taxa"] for ev in canon["segment_set_events"]] == [["T3"], ["T4"], ["T6"]]

    rng = random.Random(17)
    for perm in [sorted(FLU_SEGMENTS_CANON), list(reversed(FLU_SEGMENTS_CANON))]:
        other = cluster_reassortment_events([by_seg[s] for s in perm], segment_names=perm)
        assert _event_fingerprint(other) == _event_fingerprint(canon)
    for _ in range(5):
        perm = list(FLU_SEGMENTS_CANON)
        rng.shuffle(perm)
        other = cluster_reassortment_events([by_seg[s] for s in perm], segment_names=perm)
        assert _event_fingerprint(other) == _event_fingerprint(canon)


def test_two_overlapping_events_four_cycle_collapses_to_two_not_three():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    t00 = _mk_tree("(((T1,T2),(T3,T4)),((T5,T6),(T7,T8)));", ns)
    t10 = _mk_tree("(((T1,T2),T3),(((T5,T6),T4),(T7,T8)));", ns)   # T4 moved
    t01 = _mk_tree("((((T1,T2),T6),(T3,T4)),(T5,(T7,T8)));", ns)   # T6 moved
    t11 = _mk_tree("((((T1,T2),T6),T3),((T5,T4),(T7,T8)));", ns)   # Both T4 & T6 moved

    by_seg = {
        "PB2": t00,
        "PB1": t00,
        "PA": t10,
        "HA": t10,
        "NP": t01,
        "NA": t01,
        "MP": t11,
        "NS": t11,
    }
    summary = cluster_reassortment_events(
        [by_seg[s] for s in FLU_SEGMENTS_CANON],
        segment_names=FLU_SEGMENTS_CANON,
    )
    assert summary["segment_set_event_count"] == 2
    assert summary["event_cluster_count"] == 2
    events_by_taxon = {tuple(ev["moved_taxa"]): ev for ev in summary["segment_set_events"]}
    assert set(events_by_taxon) == {("T4",), ("T6",)}

    t4_split = {frozenset(side["segment_names"]) for side in events_by_taxon[("T4",)]["segment_set_split"]}
    t6_split = {frozenset(side["segment_names"]) for side in events_by_taxon[("T6",)]["segment_set_split"]}
    assert t4_split == {frozenset(["PA", "HA", "MP", "NS"]), frozenset(["PB2", "PB1", "NP", "NA"])}
    assert t6_split == {frozenset(["NP", "NA", "MP", "NS"]), frozenset(["PB2", "PB1", "PA", "HA"])}


def test_single_clade_in_three_distinct_positions_counts_two_moves_not_three():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    pos_a = _mk_tree("(((T1,T2),(T3,T4)),((T5,T6),(T7,T8)));", ns)
    pos_b = _mk_tree("(((T1,T2),T3),(((T5,T6),T4),(T7,T8)));", ns)
    pos_c = _mk_tree("(((T1,T2),T3),((T5,T6),((T7,T8),T4)));", ns)

    by_seg = {
        "PB2": pos_a,
        "PB1": pos_a,
        "PA": pos_a,
        "HA": pos_a,
        "NP": pos_b,
        "NA": pos_b,
        "MP": pos_c,
        "NS": pos_c,
    }
    canon = cluster_reassortment_events(
        [by_seg[s] for s in FLU_SEGMENTS_CANON],
        segment_names=FLU_SEGMENTS_CANON,
    )
    assert canon["segment_set_event_count"] == 2
    assert canon["event_cluster_count"] == 2
    assert [ev["moved_taxa"] for ev in canon["segment_set_events"]] == [["T4"], ["T4"]]

    rev = list(reversed(FLU_SEGMENTS_CANON))
    rev_summary = cluster_reassortment_events([by_seg[s] for s in rev], segment_names=rev)
    assert _event_fingerprint(rev_summary) == _event_fingerprint(canon)


def test_major_multitip_clade_preserved_with_nested_downstream_singletons():
    ns = dendropy.TaxonNamespace([f"C{i}" for i in range(1, 7)] + [f"B{i}" for i in range(1, 9)])

    def make_tree(c_moved, c1_moved, c2_moved):
        c_body = "((C3,C4),(C5,C6))"
        left_tips = []
        if not c1_moved:
            left_tips.append("C1")
        if not c2_moved:
            left_tips.append("C2")
        if len(left_tips) == 2:
            c_clade = f"((C1,C2),{c_body})"
        elif len(left_tips) == 1:
            c_clade = f"({left_tips[0]},{c_body})"
        else:
            c_clade = c_body
        b4 = "(B4,C2)" if c2_moved else "B4"
        b5 = "(B5,C1)" if c1_moved else "B5"
        left_side = f"((B1,B2),(B3,{b4}))" if c_moved else f"(((B1,B2),{c_clade}),(B3,{b4}))"
        right_side = f"(({b5},B6),((B7,B8),{c_clade}))" if c_moved else f"(({b5},B6),(B7,B8))"
        return _mk_tree(f"({left_side},{right_side});", ns)

    by_seg = {
        "PB2": make_tree(True, False, False),
        "PB1": make_tree(False, True, False),
        "PA": make_tree(True, False, True),
        "HA": make_tree(True, True, False),
        "NP": make_tree(False, True, False),
        "NA": make_tree(False, False, True),
        "MP": make_tree(False, False, True),
        "NS": make_tree(False, False, False),
    }

    canon = cluster_reassortment_events(
        [by_seg[s] for s in FLU_SEGMENTS_CANON],
        segment_names=FLU_SEGMENTS_CANON,
    )
    assert canon["segment_set_event_count"] == 3
    events_by_moved = {tuple(ev["moved_taxa"]): ev for ev in canon["segment_set_events"]}
    assert set(events_by_moved) == {
        ("C1",),
        ("C2",),
        ("C1", "C2", "C3", "C4", "C5", "C6"),
    }
    clade_split = {
        frozenset(side["segment_names"])
        for side in events_by_moved[("C1", "C2", "C3", "C4", "C5", "C6")]["segment_set_split"]
    }
    assert clade_split == {
        frozenset(["PB2", "PA", "HA"]),
        frozenset(["PB1", "NP", "NA", "MP", "NS"]),
    }

    alpha = sorted(FLU_SEGMENTS_CANON)
    alpha_summary = cluster_reassortment_events([by_seg[s] for s in alpha], segment_names=alpha)
    assert _event_fingerprint(alpha_summary) == _event_fingerprint(canon)


def test_large_group_greedy_correlation_clustering_is_order_invariant():
    """Verify G > 9 topology groups hit the canonical greedy correlation path cleanly."""
    taxa = [f"T{i}" for i in range(1, 13)]
    ns = dendropy.TaxonNamespace(taxa)
    base_nwk = "(((T1,T2),(T3,T4)),(((T5,T6),(T7,T8)),((T9,T10),(T11,T12))));"
    # Create 11 distinct topologies: base + 10 single-taxon moves
    trees_by_seg = {"S0": _mk_tree(base_nwk, ns)}
    moves = [
        ("S1", "(((T2),(T3,T4)),(((T5,T6),(T7,T8)),(((T9,T10),T1),(T11,T12))));"),
        ("S2", "(((T1),(T3,T4)),(((T5,T6),(T7,T8)),(((T9,T10),T2),(T11,T12))));"),
        ("S3", "(((T1,T2),(T4)),(((T5,T6),(T7,T8)),(((T9,T10),T3),(T11,T12))));"),
        ("S4", "(((T1,T2),(T3)),(((T5,T6),(T7,T8)),(((T9,T10),T4),(T11,T12))));"),
        ("S5", "((((T1,T2),T5),(T3,T4)),(((T6),(T7,T8)),((T9,T10),(T11,T12))));"),
        ("S6", "((((T1,T2),T6),(T3,T4)),(((T5),(T7,T8)),((T9,T10),(T11,T12))));"),
        ("S7", "((((T1,T2),T7),(T3,T4)),(((T5,T6),(T8)),((T9,T10),(T11,T12))));"),
        ("S8", "((((T1,T2),T8),(T3,T4)),(((T5,T6),(T7)),((T9,T10),(T11,T12))));"),
        ("S9", "((((T1,T2),T9),(T3,T4)),(((T5,T6),(T7,T8)),((T10),(T11,T12))));"),
        ("S10", "((((T1,T2),T10),(T3,T4)),(((T5,T6),(T7,T8)),((T9),(T11,T12))));"),
    ]
    for seg_name, nwk in moves:
        tree = _mk_tree(nwk, ns)
        tree.suppress_unifurcations()
        trees_by_seg[seg_name] = tree

    names = list(trees_by_seg)
    fwd = cluster_reassortment_events([trees_by_seg[s] for s in names], segment_names=names)
    rev_names = list(reversed(names))
    rev = cluster_reassortment_events([trees_by_seg[s] for s in rev_names], segment_names=rev_names)

    assert len(fwd["segment_topology_groups"]) == 11
    assert fwd["segment_set_event_count"] == 10
    assert _event_fingerprint(fwd) == _event_fingerprint(rev)


def test_deep_ladderized_tree_peeling_does_not_hit_recursion_error():
    """250-taxon ladderized seasonal-flu-like trees with mobile-singleton peeling must not raise RecursionError."""
    n_taxa = 250
    ns = dendropy.TaxonNamespace([f"T{i:03d}" for i in range(n_taxa)])

    def _build_ladder(order):
        tree = dendropy.Tree(taxon_namespace=ns, is_rooted=True)
        curr = tree.seed_node
        for idx in order[:-1]:
            curr.new_child(taxon=ns[idx], edge_length=0.05)
            nxt = curr.new_child(edge_length=0.05)
            curr = nxt
        curr.taxon = ns[order[-1]]
        return tree

    base_order = list(range(n_taxa))
    # Move a mobile singleton (T000) to two distinct deep positions across segments so
    # singleton_mst_counts[T000] >= 2 triggers the peeling pass (which clones every tree).
    pos_a = base_order[1:120] + [0] + base_order[120:]
    pos_b = base_order[1:220] + [0] + base_order[220:]

    t0 = _build_ladder(base_order)
    t1 = _build_ladder(pos_a)
    t2 = _build_ladder(pos_b)
    t3 = _build_ladder(base_order)

    res = cluster_reassortment_events([t0, t1, t2, t3], segment_names=["S1", "S2", "S3", "S4"])
    assert res["segment_set_event_count"] == 2
    assert len(res["segment_topology_groups"]) == 3


def test_coalre_h3n2_mcc_trees_order_invariance_and_v2_0001_recovery():
    if not COALRE_MCC_DIR.exists():
        pytest.skip("CoalRe H3N2 MCC calibration trees not present in scratch workspace")

    tns = dendropy.TaxonNamespace()
    mcc_trees = {
        seg: dendropy.Tree.get(
            path=str(COALRE_MCC_DIR / f"{seg}.nwk"),
            schema="newick",
            rooting="default-rooted",
            taxon_namespace=tns,
            preserve_underscores=True,
        )
        for seg in FLU_SEGMENTS_CANON
    }

    canon = cluster_reassortment_events(
        [mcc_trees[s] for s in FLU_SEGMENTS_CANON],
        segment_names=FLU_SEGMENTS_CANON,
    )
    canon_fp = _event_fingerprint(canon)

    # Event count must be in CoalRe's realistic range (15-50 vs old 249-296 explosion).
    assert 15 <= canon["segment_set_event_count"] <= 50

    # 100% bit-for-bit identical across alpha, reversed, and random permutations.
    rng = random.Random(2026)
    perms = [sorted(FLU_SEGMENTS_CANON), list(reversed(FLU_SEGMENTS_CANON))]
    for _ in range(4):
        p = list(FLU_SEGMENTS_CANON)
        rng.shuffle(p)
        perms.append(p)
    for perm in perms:
        perm_summary = cluster_reassortment_events(
            [mcc_trees[s] for s in perm],
            segment_names=perm,
        )
        assert _event_fingerprint(perm_summary) == canon_fp

    # Verify V2_0001 (the 13-tip retained clade PA,HA,MP vs PB2,PB1,NP,NA,NS) is recovered.
    v2_0001_tips = {
        "A_swine_Arkansas_A02861470_2023",
        "A_swine_Indiana_A02636041_2021",
        "A_swine_Indiana_A02758602_2023",
        "A_swine_Indiana_A02861538_2023",
        "A_swine_Indiana_A02861589_2023",
        "A_swine_Indiana_A02861694_2023",
        "A_swine_Indiana_A02862840_2024",
        "A_swine_Indiana_A02862935_2024",
        "A_swine_OH_OH23-28739_2023",
        "A_swine_Ohio_22TOSU3704_2022",
        "A_swine_Ohio_A02861391_2023",
        "A_swine_Ohio_A02861681_2023",
        "A_swine_Ohio_A02862213_2024",
    }
    donated = {"PA", "HA", "MP"}
    recipient = {"PB2", "PB1", "NP", "NA", "NS"}
    v2_0001_hits = []
    for ev in canon["segment_set_events"]:
        moved = set(ev["moved_taxa"])
        jacc = len(moved & v2_0001_tips) / len(moved | v2_0001_tips)
        if jacc < 0.5:
            continue
        s0 = set(ev["segment_set_split"][0]["segment_names"])
        s1 = set(ev["segment_set_split"][1]["segment_names"])
        if (s0 & donated and s1 & recipient) or (s1 & donated and s0 & recipient):
            v2_0001_hits.append((ev["segment_set_event_id"], jacc))
    assert v2_0001_hits, "Expected V2_0001 13-tip clade event to be recovered on CoalRe MCC trees"

    # Whole-genome exposure & rate are also bit-for-bit order invariant and match CoalRe scale.
    exp_canon = BoundarySCAR.compute_genome_exposure_from_trees([mcc_trees[s] for s in FLU_SEGMENTS_CANON])
    exp_rev = BoundarySCAR.compute_genome_exposure_from_trees(
        [mcc_trees[s] for s in reversed(FLU_SEGMENTS_CANON)]
    )
    assert exp_canon == exp_rev
    assert exp_canon == pytest.approx(52.329, abs=0.05)

    bscar = BoundarySCAR(0.1, [[0]], 1.0, 8000, [1000 * i for i in range(1, 8)], bounds=(0.0, 100.0))
    genome_rate, diag = bscar.estimate_genome_rate_from_event_count(
        canon["segment_set_event_count"],
        exp_canon,
    )
    assert 0.2 <= genome_rate <= 1.2
    assert diag["per_boundary_rate"] == pytest.approx(genome_rate / 7.0, rel=1e-12)


# ---------------------------------------------------------------------------
# 2. BoundarySCAR whole-genome exposure, CoalRe rate & gap-opportunity fix
# ---------------------------------------------------------------------------


def test_boundary_scar_opportunities_ignore_unoccupied_gaps():
    bscar = BoundarySCAR(
        rec_rate=0.1,
        M=[[0]],
        Ne=1.0,
        genome_length=8000,
        boundary_positions=[1000, 2000, 3000, 4000, 5000, 6000, 7000],
    )
    # Full contiguous genome: all 7 boundaries covered
    assert bscar._opportunities_from_intervals([(0, 8000)]) == 7
    # Touching segments merge cleanly across shared boundary 1000
    assert bscar._opportunities_from_intervals([(0, 1000), (1000, 2000)]) == 1
    # Single-segment gap [1000, 2000): boundaries 1000 and 2000 touch carried segments
    assert bscar._opportunities_from_intervals([(0, 1000), (2000, 3000)]) == 2
    # Interior multi-segment gap [3000, 5000): boundary 4000 is strictly inside the unoccupied
    # gap and must NOT be counted (6 boundaries touch carried material, not 7!)
    assert bscar._opportunities_from_intervals([(0, 3000), (5000, 8000)]) == 6
    # Wide gap [1000, 7000): interior empty-gap boundaries 2000..6000 are excluded (only 1000, 7000)
    assert bscar._opportunities_from_intervals([(0, 1000), (7000, 8000)]) == 2
    # End truncation [2000, 8000): 3000, 4000, 5000, 6000, 7000 (5 boundaries)
    assert bscar._opportunities_from_intervals([(2000, 8000)]) == 5

    # Uniform SCAR (recombination mode) behavior must remain untouched
    scar = SCAR(rec_rate=1e-3, M=[[0]], Ne=1.0, genome_length=8000)
    assert scar._opportunities_from_intervals([(0, 1000), (2000, 3000)]) == 2999.0


def test_boundary_scar_genome_exposure_and_coalre_comparable_rate():
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    # 8 trees with distinct exact total branch lengths (12, 18, ..., 54 -> mean = 33.0)
    trees = [
        _mk_tree(f"((A:{L / 6:.1f},B:{L / 6:.1f}):{L / 6:.1f},(C:{L / 6:.1f},D:{L / 6:.1f}):{L / 6:.1f});", ns)
        for L in [12.0, 18.0, 24.0, 30.0, 36.0, 42.0, 48.0, 54.0]
    ]
    mean_len = 33.0
    expected_obs_exp = (1.0 - 2.0 ** (1 - 8)) * mean_len

    exp_fwd = BoundarySCAR.compute_genome_exposure_from_trees(trees)
    exp_rev = BoundarySCAR.compute_genome_exposure_from_trees(list(reversed(trees)))
    exp_raw = BoundarySCAR.compute_genome_exposure_from_trees(trees, use_coalre_observability=False)

    assert exp_fwd == exp_rev
    assert exp_fwd == pytest.approx(expected_obs_exp, rel=1e-12)
    assert exp_raw == pytest.approx(mean_len, rel=1e-12)
    assert BoundarySCAR.compute_genome_exposure_from_trees([]) == 0.0
    assert BoundarySCAR.compute_genome_exposure_from_trees([trees[0]], n_segments=1) == 0.0

    bscar = BoundarySCAR(
        rec_rate=0.1,
        M=[[0]],
        Ne=1.0,
        genome_length=8000,
        boundary_positions=[1000 * i for i in range(1, 8)],
        bounds=(0.0, 5.0),
    )
    genome_rate, diag = bscar.estimate_genome_rate_from_event_count(3, exp_fwd)
    assert genome_rate == pytest.approx(3.0 / expected_obs_exp, rel=1e-12)
    assert diag["per_boundary_rate"] == pytest.approx(genome_rate / 7.0, rel=1e-12)
    assert diag["status"] == "interior"
    assert diag["n_segments"] == 8
    assert diag["n_boundaries"] == 7

    # Clipping at upper bound & zero-exposure unidentifiability
    clipped, diag_clip = bscar.estimate_genome_rate_from_event_count(1000, exp_fwd, bounds=(0.0, 2.0))
    assert clipped == 2.0
    assert diag_clip["status"] == "hit_upper_bound"
    assert diag_clip["per_boundary_rate"] == pytest.approx(2.0 / 7.0, rel=1e-12)

    none_rate, diag_zero = bscar.estimate_genome_rate_from_event_count(3, 0.0)
    assert none_rate is None
    assert diag_zero["status"] == "unidentifiable_rate"


# ---------------------------------------------------------------------------
# 3. ARGNodeTypes midpoint stacked-twin pairing (0 orphans)
# ---------------------------------------------------------------------------


def test_midpoint_stacked_twins_eight_segment_repro_has_zero_orphans():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(1, 9)])
    t0 = _mk_tree("(((T1:1,T2:1):1,(T3:1,T4:1):1):1,((T5:1,T6:1):1,(T7:1,T8:1):1):1);", ns)
    t1 = _mk_tree("(((T1:1,T2:1):1,T3:2):1,(((T5:1,T6:1):0.5,T4:1.5):0.5,(T7:1,T8:1):1):1);", ns)
    t2 = _mk_tree("((((T1:1,T2:1):0.5,T6:1.5):0.5,(T3:1,T4:1):1):1,(T5:2,(T7:1,T8:1):1):1);", ns)

    path = [tree.clone(depth=2) for tree in [t0, t1, t0, t2, t0, t1, t0, t0]]
    path = reconcile_linked_heights(path, tree_units="dated")
    path = _jitter_coal_times(path, tree_units="dated")
    path, _ = add_path_rec_nodes(path, time_placement="midpoint", tree_units="dated")
    intervals = [(i * 1000, (i + 1) * 1000) for i in range(8)]
    ts = ModernConverter.convert(path, intervals, tree_units="dated")

    summary = summarize_recombination_events(ts)
    assert summary["unpaired_recomb_node_ids"] == []
    assert summary["n_events"] == 6
    assert summary["n_recomb_nodes"] == 12


def test_pair_recombination_events_pass_ordering_preserves_gapped_direct_pairs():
    """
    Verify Pass 1 (adjacent direct) -> Pass 2 (adjacent stacked) -> Pass 3 (non-adjacent direct):
    - Stacked equal-time adjacent twins are NOT stolen by non-adjacent spans on the base child.
    - Genuine gapped equal-time direct pairs on another child still pair cleanly in Pass 3.
    """
    # Child 0 (base): has non-adjacent direct recombinant parents p2=[2000,3000) and p4=[6000,7000)
    # at t=1.0, plus earlier stacked chain nodes r_a=[1000,2000) and r_b=[5000,6000) at t=0.5 whose
    # parents p1=[1000,2000) and p3=[5000,6000) are ALSO at t=1.0.
    # Child 1: has a single gapped direct recombination pair g1=[0,100), g2=[200,300) at t=2.0.
    flags = np.array(
        [
            SAMPLE_FLAG,      # 0: base child A
            SAMPLE_FLAG,      # 1: child B (gapped direct pair)
            RECOMBINANT_FLAG, # 2: stacked intermediate r_a (t=0.5)
            RECOMBINANT_FLAG, # 3: stacked intermediate r_b (t=0.5)
            RECOMBINANT_FLAG, # 4: p1 [1000, 2000) @ t=1.0 (child=2)
            RECOMBINANT_FLAG, # 5: p2 [2000, 3000) @ t=1.0 (child=0)
            RECOMBINANT_FLAG, # 6: p3 [5000, 6000) @ t=1.0 (child=3)
            RECOMBINANT_FLAG, # 7: p4 [6000, 7000) @ t=1.0 (child=0)
            RECOMBINANT_FLAG, # 8: g1 [0, 100) @ t=2.0 (child=1)
            RECOMBINANT_FLAG, # 9: g2 [200, 300) @ t=2.0 (child=1)
            RECOMBINANT_FLAG, # 10: stacked partner for r_a [0, 1000) @ t=0.5 (child=0)
            RECOMBINANT_FLAG, # 11: stacked partner for r_b [4000, 5000) @ t=0.5 (child=0)
        ],
        dtype=np.uint64,
    )
    times = np.array([0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 0.5, 0.5], dtype=float)
    edges = [
        # (child, parent, left, right)
        (0, 10, 0.0, 1000.0),
        (0, 2, 1000.0, 2000.0),
        (0, 11, 4000.0, 5000.0),
        (0, 3, 5000.0, 6000.0),
        (2, 4, 1000.0, 2000.0),
        (0, 5, 2000.0, 3000.0),
        (3, 6, 5000.0, 6000.0),
        (0, 7, 6000.0, 7000.0),
        (1, 8, 0.0, 100.0),
        (1, 9, 200.0, 300.0),
    ]
    summary = pair_recombination_events_from_arrays(
        flags=flags,
        times=times,
        edges_child=np.array([e[0] for e in edges]),
        edges_parent=np.array([e[1] for e in edges]),
        edges_left=np.array([e[2] for e in edges]),
        edges_right=np.array([e[3] for e in edges]),
    )
    assert summary["unpaired_recomb_node_ids"] == []
    assert summary["n_events"] == 5
    paired_sets = {tuple(ev["parents"]) for ev in summary["events"]}
    assert paired_sets == {(2, 10), (3, 11), (4, 5), (6, 7), (8, 9)}


# ---------------------------------------------------------------------------
# 4. ModernDendro2TSConverter extend_haplotypes n_events guard
# ---------------------------------------------------------------------------


def test_modern_converter_rejects_extend_haplotypes_when_n_events_changes(monkeypatch):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    t0 = _mk_tree("((A:1.0,B:1.0):1.0,(C:1.0,D:1.0):1.0);", ns)
    t1 = _mk_tree("((A:1.0,C:1.0):1.0,(B:1.0,D:1.0):1.0);", ns)
    path = reconcile_linked_heights([t0, t1], tree_units="dated")
    path = _jitter_coal_times(path, tree_units="dated")
    path, _ = add_path_rec_nodes(path, time_placement="midpoint", tree_units="dated")

    # Build a valid reference ts with 1 recombination event, and a synthetic "bad" extended ts
    # that has <= edges and 0 unpaired nodes but drops n_events from 1 -> 0.
    bad_tables = tskit.TableCollection(200.0)
    s0 = bad_tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    s1 = bad_tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    root = bad_tables.nodes.add_row(flags=0, time=2.0)
    bad_tables.edges.add_row(0.0, 200.0, root, s0)
    bad_tables.edges.add_row(0.0, 200.0, root, s1)
    bad_tables.sort()
    dropped_event_ts = bad_tables.tree_sequence()

    class _WrappedTS:
        def __init__(self, inner, extended):
            self._inner = inner
            self._extended = extended

        def extend_haplotypes(self):
            return self._extended

        def __getattr__(self, name):
            return getattr(self._inner, name)

    real_build_tables = ModernConverter._build_tables_from_dfs

    def _patched_build_tables(*args, **kwargs):
        tables = real_build_tables(*args, **kwargs)
        orig_ts_fn = tables.tree_sequence

        class _TablesProxy:
            def __init__(self, wrapped):
                self._wrapped = wrapped

            def tree_sequence(self):
                return _WrappedTS(orig_ts_fn(), dropped_event_ts)

            def __getattr__(self, name):
                return getattr(self._wrapped, name)

        return _TablesProxy(tables)

    monkeypatch.setattr(ModernConverter, "_build_tables_from_dfs", _patched_build_tables)
    ts, _metrics = ModernConverter.convert_with_metrics(
        path, [(0, 100), (100, 200)], tree_units="dated"
    )
    summary = summarize_recombination_events(ts)
    assert summary["n_events"] >= 1
    assert ts is not dropped_event_ts
