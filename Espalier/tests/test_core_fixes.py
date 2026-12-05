"""Regression and verification tests for core Espalier fixes:
- Reconciler batching, state deduplication, and child-order invariance
- SCAR analytical single-deme speed, exact zero-event MLE, short-interval handling,
  stuck-lineage retirement, and gap-aware BoundarySCAR
- Explicit dated vs. substitution tree units (including heterochronous dated trees,
  multi-clock segment trees, and dated-tree RAxML clock scaling)
- Globally bottom-up height reconciliation, cycle-free Dendro2TS conversion,
  twin-parent time synchronization, and taxon-preserving midpoint rooting
- Compatibility with David's SPRTester LRT on dev-lrt
"""

import math
import time

import dendropy
import numpy as np
import pytest
import tskit

from Espalier import Dendro2TSConverter, MAF, ModernDendro2TSConverter, TreeOps, Utils
from Espalier.ARGBuilder import (
    ARGBuilder,
    _jitter_coal_times,
    add_path_rec_nodes,
)
from Espalier.ARGNodeTypes import RECOMBINANT_FLAG, SAMPLE_FLAG, summarize_recombination_events
from Espalier.RAxML import RAxMLRunner, serialize_tree_for_raxml
from Espalier.Reconciler import (
    Reconciler,
    attach_subtree,
    canonicalize_tree,
    find_attachment_edge,
    reconcile_linked_heights,
    tree_state_key,
)
from Espalier.SCARLikelihood import BoundarySCAR, SCAR
from Espalier.SPRTester import SPRTester
from Espalier.TreeTime import (
    calc_consistent_node_ages,
    estimate_tree_clock_scale,
    normalize_tree_units,
    reroot_at_midpoint_preserving_taxa,
)
from Espalier.tests.conftest import has_raxml


def _tree(newick, namespace=None):
    ns = namespace if namespace is not None else dendropy.TaxonNamespace()
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting="force-rooted",
        taxon_namespace=ns,
        preserve_underscores=True,
    )


def test_reconciler_deduplicates_identical_candidate_states(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    ref = _tree("((A:1.0,B:1.0):1.0,(C:1.0,(D:1.0,E:1.0):1.0):1.0);", ns)
    alt = _tree("((A:1.0,C:1.0):1.0,(B:1.0,(D:1.0,E:1.0):1.0):1.0);", ns)
    seq_file = tmp_path / "seqs.fasta"
    seq_file.write_text("".join(f">{t}\nACGTACGTAC\n" for t in ("A", "B", "C", "D", "E")))

    class _ConstantScorer:
        max_batch_trees = 32

        def __init__(self):
            self.trees_scored = 0

        def get_site_likelihoods_batch(self, trees_or_files, seq_file, **kwargs):
            self.trees_scored += len(list(trees_or_files))
            return [np.full(10, -1.0) for _ in range(len(list(trees_or_files)))]

    scorer = _ConstantScorer()
    rec = Reconciler(scorer, lower_bound_ratio=0.1, temp_dir=str(tmp_path), deduplicate=True)
    maf = MAF.get_maf_4cut(ref, alt)
    # Identical MAF of 1 component needs 0 expansions; test with real MAF.
    sampled = rec(ref.clone(depth=2), alt.clone(depth=2), maf.clone(), str(seq_file))
    assert len(sampled) >= 1
    # All returned trees must have unique canonical state keys.
    keys = [tree_state_key(nd.tree) for nd in sampled]
    assert len(keys) == len(set(keys))


def test_attach_subtree_is_invariant_to_sibling_child_order():
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    guide_a = _tree("((A:0.2,B:0.8):0.4,(C:0.3,D:0.3):0.9);", ns)
    guide_b = _tree("((C:0.3,D:0.3):0.9,(B:0.8,A:0.2):0.4);", ns)

    rec_a = _tree("((A:0.2,B:0.8):0.4,C:1.2);", ns)
    rec_b = _tree("(C:1.2,(B:0.8,A:0.2):0.4);", ns)
    sub_a = _tree("D:0.3;", ns)
    sub_b = _tree("D:0.3;", ns)

    edge_a = find_attachment_edge(rec_a, guide_a, sub_a)
    edge_b = find_attachment_edge(rec_b, guide_b, sub_b)
    out_a = canonicalize_tree(attach_subtree(rec_a, sub_a, guide_a, edge_a))
    out_b = canonicalize_tree(attach_subtree(rec_b, sub_b, guide_b, edge_b))
    assert tree_state_key(out_a) == tree_state_key(out_b)


def test_find_attachment_edge_handles_root_attachment_without_tail_node():
    ns = dendropy.TaxonNamespace(["A", "B", "C"])
    guide = _tree("((A:1.0,B:1.0):1.0,C:2.0);", ns)
    rec = _tree("(A:1.0,B:1.0);", ns)
    sub = _tree("C:2.0;", ns)
    # Force subtree to include all taxa in guide so Step 1 hits root edge (tail_node is None).
    edge = find_attachment_edge(rec, guide, guide.clone(depth=2))
    assert edge is rec.seed_node.edge

    # Normal attachment above root at deep scale (Ne=5000) must stay positive.
    rec_deep = _tree("(A:2000.0,B:2000.0);", ns)
    sub_deep = _tree("C:5000.0;", ns)
    guide_deep = _tree("((A:2000.0,B:2000.0):3500.0,C:5500.0);", ns)
    edge_deep = find_attachment_edge(rec_deep, guide_deep, sub_deep)
    merged = attach_subtree(rec_deep, sub_deep, guide_deep, edge_deep, tree_units="dated")
    for e in merged.postorder_edge_iter():
        if e.length is not None:
            assert e.length >= 0.0


def test_scar_exact_zero_event_mle_no_floor_and_infinite_upper_bound():
    tables = tskit.TableCollection(1000)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    s1 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    root = tables.nodes.add_row(flags=0, time=2.5)
    tables.edges.add_row(0, 1000, root, s0)
    tables.edges.add_row(0, 1000, root, s1)
    tables.sort()
    ts = tables.tree_sequence()

    scar = SCAR(1e-4, [[0]], 1.0, 1000, bounds=(0.0, np.inf))
    mle = scar.opt_MLE(ts)
    assert mle == 0.0
    assert scar.last_rate_estimate_status == "hit_lower_bound"
    assert scar.last_opt_result.success is True
    assert math.isfinite(scar.last_opt_result.fun)


def test_scar_interior_small_rate_not_misclassified_as_lower_bound():
    tables = tskit.TableCollection(1000)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    r1 = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=5.0)
    r2 = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=5.0)
    root = tables.nodes.add_row(flags=0, time=10.0)
    tables.edges.add_row(0, 500, r1, s0)
    tables.edges.add_row(500, 1000, r2, s0)
    tables.edges.add_row(0, 500, root, r1)
    tables.edges.add_row(500, 1000, root, r2)
    tables.sort()
    ts = tables.tree_sequence()

    # Exposure: s0 carries 999 links over [0, 5] plus r1 (499) & r2 (499) over [5, 10] -> 9985.
    scar = SCAR(1e-3, [[0]], 1.0, 1000, bounds=(0.0, 10.0))
    mle = scar.opt_MLE(ts)
    assert mle == pytest.approx(1.0 / (999.0 * 5.0 + 2.0 * 499.0 * 5.0), rel=1e-12)
    assert scar.last_rate_estimate_status == "interior"


def test_scar_short_substitution_intervals_not_skipped_and_high_ne_is_fast():
    msprime = pytest.importorskip("msprime")

    # Tiny substitution-scale tree where t_elapsed = 1e-9 (< numpy isclose default atol=1e-8).
    tables = tskit.TableCollection(100)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    s1 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    root = tables.nodes.add_row(flags=0, time=1e-9)
    tables.edges.add_row(0, 100, root, s0)
    tables.edges.add_row(0, 100, root, s1)
    tables.sort()
    tiny_ts = tables.tree_sequence()
    scar_tiny = SCAR(1e-3, [[0]], 1.0, 100, bounds=(0.0, 1.0))
    exp_tiny = scar_tiny.compute_recomb_exposure(tiny_ts)
    assert exp_tiny == pytest.approx(2.0 * 99.0 * 1e-9, rel=1e-9)

    # High-Ne single-population ARG should match known_ancestral_states=True and run fast.
    ts_big = msprime.sim_ancestry(
        samples=16,
        ploidy=1,
        sequence_length=2000,
        recombination_rate=1e-5,
        population_size=2000.0,
        record_full_arg=True,
        random_seed=97,
    )
    scar_unknown = SCAR(1e-5, [[0]], 2000.0, 2000, bounds=(0.0, 1.0), known_ancestral_states=False)
    scar_known = SCAR(1e-5, [[0]], 2000.0, 2000, bounds=(0.0, 1.0), known_ancestral_states=True)
    t0 = time.perf_counter()
    nll_u = scar_unknown.compute_neg_log_like(1e-5, ts_big)
    elapsed = time.perf_counter() - t0
    nll_k = scar_known.compute_neg_log_like(1e-5, ts_big)
    assert nll_u == pytest.approx(nll_k, rel=1e-12)
    assert elapsed < 0.5


def test_boundary_scar_gap_aware_opportunities_and_no_stuck_lineage_exposure():
    # Lineage carries [0, 100) and [200, 300) across a gap -> both boundaries 100 and 200 eligible.
    model = BoundarySCAR(0.1, [[0]], 1.0, 300, [100, 200], bounds=(0.0, 1.0))
    children = np.array([0, 0])
    lefts = np.array([0.0, 200.0])
    rights = np.array([100.0, 300.0])
    assert model._get_line_recomb_opportunities(0, children, rights, lefts) == 2

    # Unpaired recombinant node must not leave child stuck accumulating phantom exposure up to root.
    tables = tskit.TableCollection(200)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    s1 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    r_unpaired = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    root = tables.nodes.add_row(flags=0, time=1000.0)
    tables.edges.add_row(0, 100, r_unpaired, s0)
    tables.edges.add_row(100, 200, root, s0)
    tables.edges.add_row(0, 100, root, r_unpaired)
    tables.edges.add_row(0, 200, root, s1)
    tables.sort()
    ts = tables.tree_sequence()
    bscar = BoundarySCAR(0.1, [[0]], 1.0, 200, [100], bounds=(0.0, 10.0))
    exp = bscar.compute_recomb_exposure(ts)
    # Max possible exposure on 2 samples up to t=1000 with 1 boundary is 2000.
    assert exp <= 2000.0 + 1e-6


def test_heterochronous_dated_trees_preserve_tip_ages_and_zero_time_fixes():
    ns = dendropy.TaxonNamespace(["T2023a", "T2023b", "T2018", "T2012"])
    # Root at 13 years before 2023: T2023a/b at 0, T2018 at 5, T2012 at 11.
    t1 = _tree("(T2012:2.0,(T2018:5.0,(T2023a:3.0,T2023b:3.0):7.0):3.0);", ns)
    t2 = _tree("(T2018:8.0,(T2012:1.0,(T2023a:3.0,T2023b:3.0):9.0):1.0);", ns)

    path = reconcile_linked_heights([t1, t2], tree_units="dated")
    path = _jitter_coal_times(path, tree_units="dated")
    path_rec, n_added = add_path_rec_nodes(path, time_placement="midpoint", tree_units="dated")
    assert n_added >= 2

    ts, metrics = ModernDendro2TSConverter.convert_with_metrics(
        path_rec, [(0, 500), (500, 1000)], tree_units="dated"
    )
    tip_times = sorted(round(float(ts.node(u).time), 6) for u in ts.samples())
    assert tip_times == [0.0, 0.0, 5.0, 11.0]
    assert metrics.n_time_fixes == 0


def test_substitution_trees_avoid_0_01_inflation_and_handle_different_segment_scales():
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    # Viral substitution-scale trees (root ~0.001) with 10x clock difference across segments.
    t1 = _tree("((A:0.0002,B:0.0005):0.0005,(C:0.0001,D:0.0004):0.0006);", ns)
    t2 = _tree("((A:0.0020,C:0.0050):0.0050,(B:0.0010,D:0.0040):0.0060);", ns)

    path = reconcile_linked_heights([t1, t2], tree_units="substitutions")
    # Root ages must stay near 0.001-0.01 instead of being inflated by legacy 0.01 per edge.
    calc_consistent_node_ages(path[0], tree_units="substitutions")
    assert path[0].seed_node.age < 0.015
    for tr in path:
        for e in tr.postorder_edge_iter():
            if e.length is not None:
                assert e.length >= 0.0

    path = _jitter_coal_times(path, tree_units="substitutions")
    path_rec, _ = add_path_rec_nodes(path, time_placement="midpoint", tree_units="substitutions")
    ts, _ = ModernDendro2TSConverter.convert_with_metrics(
        path_rec, [(0, 100), (100, 200)], tree_units="substitutions"
    )
    # Every paired recombinant event must keep twin parents at equal time.
    summary = summarize_recombination_events(ts)
    for event in summary["events"]:
        p1, p2 = event["parents"]
        assert ts.node(p1).time == ts.node(p2).time


def test_tree2nodesdf_does_not_merge_disjoint_clades_with_identical_timestamps():
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    # In t1, (A,B) coalesces at t=1.0; in t2, completely disjoint (E,F) also coalesces at t=1.0.
    t1 = _tree("(((A:1.0,B:1.0):2.0,(C:2.0,D:2.0):1.0):2.0,(E:4.0,F:4.0):1.0);", ns)
    t2 = _tree("(((A:4.0,B:4.0):1.0,(C:2.0,D:2.0):3.0):1.0,(E:1.0,F:1.0):5.0);", ns)

    clade_map, uid_masks = {}, {}
    df1, _ = Dendro2TSConverter.tree2nodesdf(t1, clade_id_map=clade_map, uid_bitmasks=uid_masks)
    df2, _ = Dendro2TSConverter.tree2nodesdf(
        t2, prev_node_df=df1, clade_id_map=clade_map, uid_bitmasks=uid_masks
    )
    uid_ab_t1 = int(df1.loc[(df1["flags"] == 0) & (df1["time"] == 1.0), "unique_id"].iloc[0])
    uid_ef_t2 = int(df2.loc[(df2["flags"] == 0) & (df2["time"] == 1.0), "unique_id"].iloc[0])
    assert uid_ab_t1 != uid_ef_t2


def test_reroot_at_midpoint_preserving_taxa_handles_exact_edge_tie():
    # Diameter is 4.0 (A to C); midpoint is 2.0, landing exactly at internal node tail of A:2.0.
    tree = _tree("(A:2.0,(B:1.0,C:2.0):0.0);")
    before = sorted(lf.taxon.label for lf in tree.leaf_node_iter())
    reroot_at_midpoint_preserving_taxa(tree)
    after = sorted(lf.taxon.label for lf in tree.leaf_node_iter())
    assert after == before


def test_serialize_tree_for_raxml_does_not_mutate_input_tree():
    tree = _tree("((tax_1:100.0,tax_2:100.0):50.0,(tax_3:0.0,tax_4:150.0):0.0);")
    before = [e.length for e in tree.postorder_edge_iter()]
    newick = serialize_tree_for_raxml(tree, min_branch_length=1e-9, branch_scale=1e-4)
    after = [e.length for e in tree.postorder_edge_iter()]
    assert after == before
    assert "'" not in newick
    assert "tax_1" in newick


def test_estimate_tree_clock_scale_recovers_order_of_magnitude():
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    dated_tree = _tree("((A:1000.0,B:1000.0):1000.0,(C:1000.0,D:1000.0):1000.0);", ns)
    # ~10% divergence across 2000-4000 generations -> scale ~3e-5 subs/site/gen.
    seq_dict = {
        "A": "A" * 95 + "C" * 5,
        "B": "A" * 95 + "G" * 5,
        "C": "A" * 80 + "T" * 20,
        "D": "A" * 80 + "G" * 15 + "T" * 5,
    }
    scale = estimate_tree_clock_scale(dated_tree, seq_dict)
    assert 1e-6 < scale < 1e-3


def test_normalize_tree_units_aliases():
    assert normalize_tree_units("substitutions") == "substitutions"
    assert normalize_tree_units("divergence") == "substitutions"
    assert normalize_tree_units("dated") == "dated"
    assert normalize_tree_units("time") == "dated"
    assert normalize_tree_units("generations") == "dated"
    with pytest.raises(ValueError):
        normalize_tree_units("invalid_unit")


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_spr_tester_lrt_runs_cleanly_on_discordant_pair(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    # Single SPR moving F from sister of (A,B) to sister of (D,E).
    t1 = _tree("(((A:0.05,B:0.05):0.05,F:0.10):0.05,(C:0.10,(D:0.05,E:0.05):0.05):0.05);", ns)
    t2 = _tree("((A:0.05,B:0.05):0.10,(C:0.10,((D:0.05,E:0.05):0.05,F:0.10):0.05):0.05);", ns)
    base = "ACGT" * 20
    s1 = tmp_path / "s1.fasta"
    s2 = tmp_path / "s2.fasta"
    # Segment 1 strongly groups (A, B, F) vs (C, D, E); segment 2 groups (A, B) vs (C, D, E, F).
    s1.write_text(
        f">A\n{'A' * 30 + 'C' * 10 + base}\n"
        f">B\n{'A' * 30 + 'C' * 10 + base}\n"
        f">F\n{'A' * 30 + 'G' * 10 + base}\n"
        f">C\n{'T' * 30 + 'G' * 10 + base}\n"
        f">D\n{'T' * 30 + 'T' * 10 + base}\n"
        f">E\n{'T' * 30 + 'T' * 10 + base}\n"
    )
    s2.write_text(
        f">A\n{'A' * 30 + 'C' * 10 + base}\n"
        f">B\n{'A' * 30 + 'C' * 10 + base}\n"
        f">C\n{'T' * 30 + 'G' * 10 + base}\n"
        f">D\n{'T' * 30 + 'T' * 10 + base}\n"
        f">E\n{'T' * 30 + 'T' * 10 + base}\n"
        f">F\n{'T' * 30 + 'T' * 10 + base}\n"
    )
    maf = MAF.get_maf_4cut(t1, t2)
    raxml = RAxMLRunner(temp_dir=str(tmp_path))
    tester = SPRTester(raxml, temp_dir=str(tmp_path))
    df = tester(t1, str(s1), t2, str(s2), maf)
    assert len(df) == len(maf) - 1
    assert np.isfinite(df["lambda"].to_numpy()).all()
    assert (df["p_value"].to_numpy() < 0.05).all()


def test_attach_subtree_preserves_exact_non_ultrametric_substitution_branches():
    """Regrafting a deeper heterochronous clade onto a shallower sister must not zero branches."""
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    # Guide tree is strongly non-ultrametric: C has a long tip branch (0.08) while A,B are short (0.005).
    guide = _tree("(((A:0.005,B:0.005):0.003,C:0.080):0.010,D:0.004);", ns)
    # Remove C from guide (suppressing its parent merges 0.003 + 0.010 = 0.013 onto (A,B)).
    rec = _tree("((A:0.005,B:0.005):0.013,D:0.004);", ns)
    sub = _tree("C:0.080;", ns)

    edge = find_attachment_edge(rec, guide, sub)
    rebuilt = attach_subtree(rec, sub, guide, edge, tree_units="substitutions")

    def clade_lengths(tree):
        out = {}
        for nd in tree.postorder_node_iter():
            if nd.is_leaf():
                cl = frozenset([nd.taxon.label])
            else:
                cl = frozenset().union(*(out[ch][0] for ch in nd.child_node_iter()))
            out[nd] = (cl, nd.edge_length)
        return {cl: el for cl, el in out.values() if el is not None}

    expected = clade_lengths(guide)
    actual = clade_lengths(rebuilt)
    assert set(actual) == set(expected)
    for clade, exp_len in expected.items():
        assert actual[clade] == pytest.approx(exp_len, abs=1e-12)


def test_maf_4cut_components_strictly_agree_and_are_invariant_to_sibling_order():
    ns = dendropy.TaxonNamespace(list("abcdefgh"))
    t1 = _tree("(b,((c,((d,(e,f)),(g,a))),h));", ns)
    t2 = _tree("((h,(f,b)),((c,(e,(a,d))),g));", ns)
    forest = MAF.get_maf_4cut(t1, t2)

    # Every returned component must strictly agree in rooted topology between t1 and t2.
    for comp in forest:
        taxa = [lf.taxon.label for lf in comp.leaf_node_iter()]
        if len(taxa) <= 2:
            continue
        sub1 = t1.extract_tree_with_taxa_labels(taxa)
        sub2 = t2.extract_tree_with_taxa_labels(taxa)
        sub1.encode_bipartitions()
        sub2.encode_bipartitions()
        assert set(sub1.split_bitmask_edge_map) == set(sub2.split_bitmask_edge_map)

    # Reversing every internal node's child list must not change the MAF distance.
    t1_rev = t1.clone(depth=2)
    t2_rev = t2.clone(depth=2)
    for tr in (t1_rev, t2_rev):
        for nd in tr.preorder_node_iter():
            nd.set_child_nodes(list(reversed(nd.child_nodes())))
    assert MAF.get_spr_dist(t1, t2) == MAF.get_spr_dist(t1_rev, t2_rev)


def test_rspr_array_deduplicates_identical_topologies():
    from Espalier.ARGBuilder import _get_rSPR_array

    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    t1a = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)
    t1b = _tree("((D:0.3,C:0.3):0.4,(B:0.2,A:0.2):0.4);", ns)  # identical topology, swapped order & lengths
    t2 = _tree("(((A:0.1,C:0.1):0.1,B:0.2):0.1,D:0.3);", ns)

    arr = _get_rSPR_array([[t1a, t1b], [t1b, t2]])
    assert arr[1][0, 0] == 0.0
    assert arr[1][1, 0] == 0.0
    assert arr[1][0, 1] == arr[1][1, 1] == MAF.get_spr_dist(t1a, t2)


def test_reconciler_does_not_retain_parent_chain_references(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)
    alt = _tree("((A:0.1,C:0.1):0.2,(B:0.1,D:0.1):0.2);", ns)
    seq_file = tmp_path / "seqs.fasta"
    seq_file.write_text(">A\nAAAA\n>B\nAAAA\n>C\nTTTT\n>D\nTTTT\n")

    class _ConstRAxML:
        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.zeros(4) for _ in trees]

    reconciler = Reconciler(_ConstRAxML(), lower_bound_ratio=0.1, prior_gamma=0.0, temp_dir=str(tmp_path))
    maf = MAF.get_maf_4cut(ref, alt)
    sampled = reconciler(ref, alt, maf, str(seq_file))
    assert sampled
    assert all(node.parent is None for node in sampled)


def test_pareto_beam_preserves_parsimonious_hull_endpoints():
    from Espalier.Reconciler import ReconciledTree, select_pareto_beam

    # Many noisy high-alt_steps trees with tiny +0.05 gains must not evict the k=0 or elbow k=1 trees.
    candidates = [
        ReconciledTree(like=-100.0, alt_steps=0),
        ReconciledTree(like=-90.0, alt_steps=1),   # strong elbow (+10 logL for 1 SPR)
        ReconciledTree(like=-89.9, alt_steps=2),
        ReconciledTree(like=-89.8, alt_steps=3),
        ReconciledTree(like=-89.7, alt_steps=4),
        ReconciledTree(like=-89.6, alt_steps=5),
        ReconciledTree(like=-95.0, alt_steps=4),   # strictly dominated by k=1
    ]
    selected = select_pareto_beam(candidates, beam_width=3)
    kept_k = {nd.alt_steps for nd in selected}
    assert {0, 1, 5} == kept_k


def test_min_alt_logl_gain_collapses_weak_polytomy_splits(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)
    alt = _tree("((A:0.1,C:0.1):0.2,(B:0.1,D:0.1):0.2);", ns)
    seq_file = tmp_path / "seqs.fasta"
    seq_file.write_text(">A\nAAAA\n>B\nAAAA\n>C\nTTTT\n>D\nTTTT\n")

    # Alt beats ref by only +0.5 logL (below min_alt_logl_gain=2.0).
    class _WeakAltRAxML:
        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            scores = []
            for tr in trees:
                # Identify whether (A, B) is a clade (ref) or not (alt).
                is_ref = any(
                    {lf.taxon.label for lf in nd.leaf_iter()} == {"A", "B"}
                    for nd in tr.internal_nodes()
                )
                val = -10.0 if is_ref else -9.5
                scores.append(np.array([val, 0.0, 0.0, 0.0]))
            return scores

    maf = MAF.get_maf_4cut(ref, alt)
    rec = Reconciler(
        _WeakAltRAxML(),
        lower_bound_ratio=0.1,
        prior_gamma=0.0,
        min_alt_logl_gain=2.0,
        beam_mode="pareto",
        temp_dir=str(tmp_path),
    )
    sampled = rec(ref, alt, maf, str(seq_file))
    assert len(sampled) == 1
    assert sampled[0].alt_steps == 0
    assert MAF.get_spr_dist(ref, sampled[0].tree) == 0
