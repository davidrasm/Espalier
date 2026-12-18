"""Tests for zero-copy tskit accessors, time_units, JSON tip metadata,
shared topological time repair, bisect coalescent matching, and ab_testing wrapper."""

import math
from types import SimpleNamespace

import dendropy
import numpy as np
import pandas as pd
import pytest
import tskit

from Espalier import Dendro2TSConverter, ModernDendro2TSConverter
from Espalier.ARGBuilder import _jitter_coal_times, add_path_rec_nodes
from Espalier.ARGNodeTypes import (
    RECOMBINANT_FLAG,
    SAMPLE_FLAG,
    count_recombination_events,
    summarize_recombination_events,
)
from Espalier.Reconciler import reconcile_linked_heights
from Espalier.SCARLikelihood import BoundarySCAR, SCAR
import scripts.ab_testing.modern_converter as ab_modern_converter


def _tree(newick, namespace=None):
    ns = namespace if namespace is not None else dendropy.TaxonNamespace()
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting="force-rooted",
        taxon_namespace=ns,
        preserve_underscores=True,
    )


def _make_recombinant_ts():
    """Build a small valid recombinant TreeSequence with 1 paired recombination event."""
    tables = tskit.TableCollection(1000.0)
    tables.time_units = "years"
    tables.nodes.metadata_schema = tskit.MetadataSchema.permissive_json()
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0, population=-1, metadata={"name": "A"})
    s1 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0, population=-1, metadata={"name": "B"})
    r1 = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0, population=-1, metadata={})
    r2 = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0, population=-1, metadata={})
    c1 = tables.nodes.add_row(flags=0, time=5.0, population=-1, metadata={})
    root = tables.nodes.add_row(flags=0, time=8.0, population=-1, metadata={})

    tables.edges.add_row(0.0, 500.0, r1, s0)
    tables.edges.add_row(500.0, 1000.0, r2, s0)
    tables.edges.add_row(0.0, 500.0, c1, r1)
    tables.edges.add_row(0.0, 1000.0, c1, s1)
    tables.edges.add_row(0.0, 1000.0, root, c1)
    tables.edges.add_row(500.0, 1000.0, root, r2)
    tables.sort()
    return tables.tree_sequence()


class _NoTablesProxy:
    """Proxy wrapping a real tskit.TreeSequence that fails if `.tables` is accessed."""

    def __init__(self, ts):
        self._ts = ts

    @property
    def tables(self):
        raise AssertionError("Hot path must not access ts.tables on a real TreeSequence")

    def __getattr__(self, name):
        return getattr(self._ts, name)


def _make_mock_ts_from_real(ts):
    """Lightweight mock TreeSequence exposing ONLY ts.tables.{nodes,edges} and num_populations."""
    raw = ts.dump_tables()
    mock_nodes = SimpleNamespace(
        flags=raw.nodes.flags.copy(),
        time=raw.nodes.time.copy(),
        population=raw.nodes.population.copy(),
    )
    mock_edges = SimpleNamespace(
        child=raw.edges.child.copy(),
        parent=raw.edges.parent.copy(),
        left=raw.edges.left.copy(),
        right=raw.edges.right.copy(),
    )
    return SimpleNamespace(
        num_populations=ts.num_populations,
        tables=SimpleNamespace(nodes=mock_nodes, edges=mock_edges),
    )


def _prepared_two_segment_path(tree_units="substitutions"):
    ns = dendropy.TaxonNamespace(["Iso_A/2020", "Iso_B/2021", "42", "Iso_D"])
    t1 = _tree("((Iso_A/2020:1.0,Iso_B/2021:1.0):2.0,(42:1.5,Iso_D:1.5):1.5);", ns)
    t2 = _tree("((Iso_A/2020:1.0,42:1.0):2.0,(Iso_B/2021:1.5,Iso_D:1.5):1.5);", ns)
    mode = Dendro2TSConverter._normalize_converter_tree_units(tree_units)
    path = reconcile_linked_heights([t1, t2], tree_units=mode)
    path = _jitter_coal_times(path, tree_units=mode)
    path, _ = add_path_rec_nodes(path, time_placement="midpoint", tree_units=mode)
    return path, [(0, 500), (500, 1000)], {"Iso_A/2020", "Iso_B/2021", "42", "Iso_D"}


# ---------------------------------------------------------------------------
# 1. Zero-copy direct array accessors & mock fallback
# ---------------------------------------------------------------------------

def test_scar_and_arg_node_types_never_touch_ts_tables_on_real_tree_sequence():
    ts = _make_recombinant_ts()
    proxy = _NoTablesProxy(ts)

    # Sanity check: proxy actually guards `.tables`.
    with pytest.raises(AssertionError, match="must not access ts.tables"):
        _ = proxy.tables

    # SCARLikelihood (finite evaluation + opt_MLE)
    scar = SCAR(1e-4, [[0]], 1.0, 1000, bounds=(0.0, 10.0))
    nll_real = scar.compute_neg_log_like(1e-4, ts)
    nll_proxy = scar.compute_neg_log_like(1e-4, proxy)
    assert math.isfinite(nll_proxy)
    assert nll_proxy == pytest.approx(nll_real, rel=1e-12)

    mle_real = scar.opt_MLE(ts)
    mle_proxy = scar.opt_MLE(proxy)
    assert mle_proxy == pytest.approx(mle_real, rel=1e-12)

    # Nonfinite error path (rate=0 with an observed recombination event -> event_prob=0)
    # must also avoid touching ts.tables.nodes[idx].
    nonfinite_nll = scar.compute_neg_log_like(0.0, proxy)
    assert nonfinite_nll == np.inf
    assert scar.last_likelihood_diagnostics["status"] == "nonfinite"
    assert scar.last_likelihood_diagnostics["first_nonfinite_event"]["flags"] == RECOMBINANT_FLAG

    # BoundarySCAR
    bscar = BoundarySCAR(0.1, [[0]], 1.0, 1000, [500], bounds=(0.0, 10.0))
    bnll_real = bscar.compute_neg_log_like(0.1, ts)
    bnll_proxy = bscar.compute_neg_log_like(0.1, proxy)
    assert math.isfinite(bnll_proxy)
    assert bnll_proxy == pytest.approx(bnll_real, rel=1e-12)
    assert bscar.opt_MLE(proxy) == pytest.approx(bscar.opt_MLE(ts), rel=1e-12)

    # ARGNodeTypes helpers
    summary_proxy = summarize_recombination_events(proxy)
    assert summary_proxy == summarize_recombination_events(ts)
    assert summary_proxy["n_events"] == 1
    assert count_recombination_events(proxy) == 1


def test_scar_and_arg_node_types_fall_back_cleanly_for_mock_ts_objects():
    ts = _make_recombinant_ts()
    mock_ts = _make_mock_ts_from_real(ts)
    assert not hasattr(mock_ts, "edges_child")
    assert not hasattr(mock_ts, "nodes_flags")

    scar = SCAR(1e-4, [[0]], 1.0, 1000, bounds=(0.0, 10.0))
    assert scar.compute_neg_log_like(1e-4, mock_ts) == pytest.approx(
        scar.compute_neg_log_like(1e-4, ts), rel=1e-12
    )
    assert scar.opt_MLE(mock_ts) == pytest.approx(scar.opt_MLE(ts), rel=1e-12)
    # Nonfinite error path also works on lightweight mocks without indexing tables.nodes[idx].
    assert scar.compute_neg_log_like(0.0, mock_ts) == np.inf
    assert scar.last_likelihood_diagnostics["status"] == "nonfinite"

    bscar = BoundarySCAR(0.1, [[0]], 1.0, 1000, [500], bounds=(0.0, 10.0))
    assert bscar.compute_neg_log_like(0.1, mock_ts) == pytest.approx(
        bscar.compute_neg_log_like(0.1, ts), rel=1e-12
    )

    assert summarize_recombination_events(mock_ts) == summarize_recombination_events(ts)
    assert count_recombination_events(mock_ts) == 1

    # Minimal nodes-only mock (no edges attribute) and None input
    nodes_only_mock = SimpleNamespace(
        tables=SimpleNamespace(nodes=SimpleNamespace(flags=np.array([SAMPLE_FLAG, RECOMBINANT_FLAG])))
    )
    res_nodes_only = summarize_recombination_events(nodes_only_mock)
    assert res_nodes_only["n_events"] == 0
    assert res_nodes_only["n_recomb_nodes"] == 1
    assert summarize_recombination_events(None)["n_events"] == 0


# ---------------------------------------------------------------------------
# 2. tskit time_units and tip isolate JSON metadata round-trip
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    ("tree_units", "expected_tskit_units"),
    [
        ("dated", "years"),
        ("time", "years"),
        ("years", "years"),
        ("generations", "generations"),
        ("substitutions", "uncalibrated"),
        ("divergence", "uncalibrated"),
        ("uncalibrated", "uncalibrated"),
    ],
)
@pytest.mark.parametrize(
    "converter_fn",
    [ModernDendro2TSConverter.convert, Dendro2TSConverter.convert],
    ids=["modern", "legacy"],
)
def test_converters_set_tskit_time_units_explicitly(tree_units, expected_tskit_units, converter_fn):
    path, intervals, _ = _prepared_two_segment_path(tree_units=tree_units)
    ts = converter_fn(path, intervals, tree_units=tree_units)
    assert ts.time_units == expected_tskit_units


def test_resolve_tskit_time_units_rejects_unknown_string():
    with pytest.raises(ValueError, match="Unknown tree_units"):
        Dendro2TSConverter.resolve_tskit_time_units("lightyears")


@pytest.mark.parametrize(
    "converter_fn",
    [ModernDendro2TSConverter.convert, Dendro2TSConverter.convert],
    ids=["modern", "legacy"],
)
def test_tip_isolate_metadata_round_trips_through_dump_and_load(tmp_path, converter_fn):
    path, intervals, expected_taxa = _prepared_two_segment_path(tree_units="years")
    ts = converter_fn(path, intervals, tree_units="years")

    assert ts.time_units == "years"
    assert ts.tables.nodes.metadata_schema == tskit.MetadataSchema.permissive_json()

    sample_ids = set(int(u) for u in ts.samples())
    tip_names = {ts.node(u).metadata["name"] for u in sample_ids}
    assert tip_names == expected_taxa

    for node in ts.nodes():
        if node.id not in sample_ids:
            assert node.metadata == {}

    ts_path = tmp_path / "roundtrip.trees"
    ts.dump(str(ts_path))
    loaded = tskit.load(str(ts_path))

    assert loaded.time_units == "years"
    assert {loaded.node(u).metadata["name"] for u in loaded.samples()} == expected_taxa
    for node in loaded.nodes():
        if node.id not in sample_ids:
            assert node.metadata == {}

    # treeTables2df preserves decoded tip names from permissive_json tables
    _, nodes_df = Dendro2TSConverter.treeTables2df(loaded.dump_tables())
    decoded_tip_names = {
        nodes_df.loc[u, "metadata"] for u in sample_ids
    }
    assert decoded_tip_names == expected_taxa


# ---------------------------------------------------------------------------
# 3. Legacy Dendro2TSConverter topological time repair & dead code removal
# ---------------------------------------------------------------------------

def test_legacy_fix_time_constraints_uses_twin_preserving_topological_repair():
    # Node layout:
    # - Nodes 0, 1 (samples at 0.0) -> node 2 (valid long branch at time=100.0)
    # - Node 3 (sample at 10.0) -> paired recombinant twins 4, 5 (initially inverted below child!)
    # - Chain above twin 4: 4 -> 6 -> 7 -> 8 (all inverted so 1 iterative pass cannot finish)
    # - Node 9 (parent of 5 and 8) also inverted
    node_df = pd.DataFrame(
        [
            {"flags": SAMPLE_FLAG, "time": 0.0, "population": -1, "metadata": "T0"},
            {"flags": SAMPLE_FLAG, "time": 0.0, "population": -1, "metadata": "T1"},
            {"flags": 0, "time": 100.0, "population": -1, "metadata": None},
            {"flags": SAMPLE_FLAG, "time": 10.0, "population": -1, "metadata": "T2"},
            {"flags": RECOMBINANT_FLAG, "time": 5.0, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 4.0, "population": -1, "metadata": None},
            {"flags": 0, "time": 3.0, "population": -1, "metadata": None},
            {"flags": 0, "time": 2.0, "population": -1, "metadata": None},
            {"flags": 0, "time": 1.0, "population": -1, "metadata": None},
            {"flags": 0, "time": 0.5, "population": -1, "metadata": None},
        ]
    )
    edge_df = pd.DataFrame(
        [
            {"left": 0.0, "right": 100.0, "parent": 2, "child": 0},
            {"left": 0.0, "right": 100.0, "parent": 2, "child": 1},
            {"left": 0.0, "right": 50.0, "parent": 4, "child": 3},
            {"left": 50.0, "right": 100.0, "parent": 5, "child": 3},
            {"left": 0.0, "right": 50.0, "parent": 6, "child": 4},
            {"left": 0.0, "right": 50.0, "parent": 7, "child": 6},
            {"left": 0.0, "right": 50.0, "parent": 8, "child": 7},
            {"left": 0.0, "right": 50.0, "parent": 9, "child": 8},
            {"left": 50.0, "right": 100.0, "parent": 9, "child": 5},
        ]
    )

    # Force fallback into _topological_time_repair by capping max_iterations=1.
    eps = 1e-4
    repaired_df = Dendro2TSConverter.fix_time_constraints(
        edge_df, node_df, epsilon=eps, max_iterations=1
    )
    times = repaired_df["time"].to_numpy()

    # Valid long branch MUST NOT be collapsed to 0, eps, 2*eps, ...
    assert times[2] == pytest.approx(100.0)
    assert times[0] == 0.0
    assert times[1] == 0.0
    assert times[3] == 10.0

    # Paired recombinant twins must stay equal and strictly above child 3.
    assert times[4] == times[5]
    assert times[4] > times[3]

    # Every parent-child edge must satisfy time[parent] > time[child].
    for parent, child in zip(edge_df["parent"], edge_df["child"]):
        assert times[int(parent)] > times[int(child)]

    # Must match ModernDendro2TSConverter.fix_time_constraints_vectorized identically.
    tables = Dendro2TSConverter._build_tables_from_dfs(edge_df, node_df, 100.0)
    repaired_tables, _, _ = ModernDendro2TSConverter.fix_time_constraints_vectorized(
        tables, epsilon=eps, max_iterations=1
    )
    np.testing.assert_allclose(times, repaired_tables.nodes.time, rtol=0.0, atol=1e-15)


def test_dead_legacy_methods_removed_from_dendro2ts_converter():
    for removed in (
        "check_time_constraints",
        "check_parent_child_intervals",
        "postorder_check",
        "preorder_check",
    ):
        assert not hasattr(Dendro2TSConverter, removed)


# ---------------------------------------------------------------------------
# 4. O(N log N) bisect coalescent timestamp lookup in tree2nodesdf
# ---------------------------------------------------------------------------

def test_tree2nodesdf_bisect_lookup_matches_within_tolerance_and_rejects_outside():
    ns = dendropy.TaxonNamespace([f"T{i}" for i in range(8)])
    # Base tree with several distinct coalescent times including root at t=10.0
    # and internal clades at t=1.0, 2.0, 4.0, 6.0.
    t1 = _tree(
        "(((T0:1.0,T1:1.0):1.0,(T2:1.5,T3:1.5):0.5):4.0,((T4:2.0,T5:2.0):2.0,(T6:0.5,T7:0.5):3.5):2.0);",
        ns,
    )
    # Second tree moves T7 across the tree (changing ancestral bitmasks) while
    # preserving coalescent times up to tiny floating-point roundoff (~5e-10 relative),
    # and shifts one clade outside tolerance (1e-6 relative).
    # t1 has: (T0,T1)@1.0, (T2,T3)@1.5, (T0..T3)@2.0, (T4,T5)@2.0, (T6,T7)@0.5, (T4..T7)@4.0, root@6.0
    # In t2: move T7 to attach near T0,T1 so (T0..T3,T7) has age 2.0 + 5e-10 (within rel_tol=1e-9),
    # (T4,T5,T6) has age 4.0 - 5e-10 (within rel_tol=1e-9), and root has age 6.0 + 1e-5 (outside tol).
    t2 = _tree(
        "((((T0:1.0,T1:1.0):0.2,T7:1.2):0.8000000005,(T2:1.5,T3:1.5):0.5000000005):4.0000099995,"
        "((T4:2.0,T5:2.0):1.9999999995,T6:3.9999999995):2.0000100005);",
        ns,
    )

    clade_map, uid_masks = {}, {}
    df1, _ = Dendro2TSConverter.tree2nodesdf(t1, clade_id_map=clade_map, uid_bitmasks=uid_masks)
    df2, _ = Dendro2TSConverter.tree2nodesdf(
        t2, prev_node_df=df1, clade_id_map=clade_map, uid_bitmasks=uid_masks
    )

    # Identify unique_ids by age in df1 and df2.
    def coal_uids_near(df, target, tol=1e-4):
        sub = df[(df["flags"] == 0) & (np.abs(df["time"] - target) <= tol)]
        return set(int(x) for x in sub["unique_id"])

    # Clade (T4, T5, T6) at ~4.0 (diff -5e-10, within rel_tol=1e-9) should match (T4..T7)@4.0 in df1.
    uids_4_t1 = coal_uids_near(df1, 4.0, tol=1e-8)
    uids_4_t2 = coal_uids_near(df2, 4.0, tol=1e-8)
    assert uids_4_t1 == uids_4_t2
    # Matched node should snap to previous exact timestamp 4.0.
    assert float(df2.loc[df2["unique_id"] == next(iter(uids_4_t2)), "time"].iloc[0]) == 4.0

    # Clade (T0..T3, T7) at 2.0 + 5e-10 should match (T0..T3)@2.0 in df1 (higher Jaccard than (T4,T5)@2.0).
    uids_2_t1 = coal_uids_near(df1, 2.0, tol=1e-8)
    uids_2_t2 = coal_uids_near(df2, 2.0, tol=1e-8)
    assert uids_2_t2.issubset(uids_2_t1)

    # Root shifted by +1e-5 (outside rel_tol=1e-9, abs_tol=1e-12) must NOT merge with old root.
    uids_root_t1 = coal_uids_near(df1, 6.0, tol=1e-3)
    uids_root_t2 = coal_uids_near(df2, 6.0, tol=1e-3)
    assert uids_root_t1.isdisjoint(uids_root_t2)


# ---------------------------------------------------------------------------
# 5. scripts/ab_testing/modern_converter.py compatibility wrapper
# ---------------------------------------------------------------------------

def test_ab_testing_modern_converter_wrapper_compatibility():
    assert ab_modern_converter.ConversionMetrics is ModernDendro2TSConverter.ConversionMetrics
    assert ab_modern_converter.prepare_tree_path is ModernDendro2TSConverter.prepare_tree_path
    assert (
        ab_modern_converter.fix_time_constraints_vectorized
        is ModernDendro2TSConverter.fix_time_constraints_vectorized
    )
    assert ab_modern_converter.convert is ModernDendro2TSConverter.convert
    assert ab_modern_converter.convert_with_metrics is ModernDendro2TSConverter.convert_with_metrics
    assert ab_modern_converter.convert_modern is ModernDendro2TSConverter.convert_with_metrics
    assert ab_modern_converter.RECOMB_FLAG == RECOMBINANT_FLAG

    path_orig, intervals, expected_taxa = _prepared_two_segment_path(tree_units="years")
    path_mod = [tr.clone(depth=2) for tr in path_orig]

    ts_orig, metrics_orig = ab_modern_converter.convert_original(
        path_orig, intervals, tree_units="years"
    )
    ts_mod, metrics_mod = ab_modern_converter.convert_modern(
        path_mod, intervals, tree_units="years"
    )

    assert isinstance(metrics_orig, ModernDendro2TSConverter.ConversionMetrics)
    assert isinstance(metrics_mod, ModernDendro2TSConverter.ConversionMetrics)
    assert ts_orig.time_units == "years"
    assert ts_mod.time_units == "years"
    assert {ts_mod.node(u).metadata["name"] for u in ts_mod.samples()} == expected_taxa

    # compare_tree_sequences must also operate zero-copy without touching .tables
    comparison = ab_modern_converter.compare_tree_sequences(
        _NoTablesProxy(ts_orig),
        _NoTablesProxy(ts_mod),
        label_a="Original",
        label_b="Modern",
    )
    assert "metrics" in comparison
    assert comparison["metrics"]["Original_trees"] == ts_orig.num_trees
    assert comparison["metrics"]["Modern_trees"] == ts_mod.num_trees


# ---------------------------------------------------------------------------
# 6. Multi-breakpoint recombinant pairing & SCAR timing accuracy (#12 item 2)
# ---------------------------------------------------------------------------

def test_multi_breakpoint_child_two_distinct_timestamps_exact_scar_and_boundary_mle():
    tables = tskit.TableCollection(400.0)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    r1a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r1b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r2a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=5.0)
    r2b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=5.0)
    root = tables.nodes.add_row(flags=0, time=10.0)

    tables.edges.add_row(0.0, 100.0, r1a, s0)
    tables.edges.add_row(100.0, 200.0, r1b, s0)
    tables.edges.add_row(200.0, 300.0, r2a, s0)
    tables.edges.add_row(300.0, 400.0, r2b, s0)
    tables.edges.add_row(0.0, 100.0, root, r1a)
    tables.edges.add_row(100.0, 200.0, root, r1b)
    tables.edges.add_row(200.0, 300.0, root, r2a)
    tables.edges.add_row(300.0, 400.0, root, r2b)
    tables.sort()
    ts = tables.tree_sequence()
    proxy = _NoTablesProxy(ts)

    summary = summarize_recombination_events(proxy)
    assert summary["n_events"] == 2
    assert summary["n_recomb_nodes"] == 4
    assert summary["paired_recomb_node_ids"] == sorted([r1a, r1b, r2a, r2b])
    assert summary["unpaired_recomb_node_ids"] == []
    assert summary["children_with_unpaired_recomb_parents"] == []
    assert [ev["parents"] for ev in summary["events"]] == [[r1a, r1b], [r2a, r2b]]
    assert [ev["time"] for ev in summary["events"]] == [2.0, 5.0]

    # Exact uniform SCAR accounting:
    # [0, 2): k=1 (s0: 399 links) -> exposure 798, coal_wait 0
    # t=2:    event_prob = r * 399
    # [2, 5): k=3 (s0: 199, r1a: 99, r1b: 99 -> 397 links) -> exposure 1191, coal_wait -3*3=-9
    # t=5:    event_prob = r * 199
    # [5,10): k=4 (r1a, r1b, r2a, r2b -> 396 links) -> exposure 1980, coal_wait -6*5=-30
    # Total exposure = 3969.0, coal_wait = -39.0, observed events = 2.
    scar = SCAR(1e-3, [[0]], 1.0, 400, bounds=(0.0, 10.0))
    rate = 1e-3
    nll = scar.compute_neg_log_like(rate, proxy)
    expected_exposure = 399.0 * 2.0 + 397.0 * 3.0 + 396.0 * 5.0
    expected_nll = -(
        math.log(rate * 399.0)
        + math.log(rate * 199.0)
        - 39.0
        - rate * expected_exposure
    )
    assert scar.last_likelihood_diagnostics["observed_recombination_events"] == 2
    assert scar.last_likelihood_diagnostics["recomb_exposure"] == pytest.approx(expected_exposure, rel=1e-12)
    assert nll == pytest.approx(expected_nll, rel=1e-12)
    assert scar.opt_MLE(proxy) == pytest.approx(2.0 / expected_exposure, rel=1e-12)

    # Exact BoundarySCAR accounting with boundaries [100, 200, 300]:
    # [0, 2): s0 has 3 boundaries -> 6.0
    # [2, 5): s0 keeps remaining [200, 400) -> 1 boundary (300) -> 3.0; r1a, r1b have 0
    # [5,10): all 4 parents have 0 boundaries -> 0.0
    # Total exposure = 9.0, 2 events (1 compatible boundary each at t=2 and t=5).
    bscar = BoundarySCAR(0.1, [[0]], 1.0, 400, [100, 200, 300], bounds=(0.0, 10.0))
    bnll = bscar.compute_neg_log_like(0.1, proxy)
    expected_bnll = -(2.0 * math.log(0.1 * 1.0) - 39.0 - 0.1 * 9.0)
    assert bscar.last_likelihood_diagnostics["observed_recombination_events"] == 2
    assert bscar.last_likelihood_diagnostics["recomb_exposure"] == pytest.approx(9.0, rel=1e-12)
    assert bnll == pytest.approx(expected_bnll, rel=1e-12)
    assert bscar.opt_MLE(proxy) == pytest.approx(2.0 / 9.0, rel=1e-12)


def test_multi_breakpoint_child_three_distinct_timestamps_exact_exposure_and_mle():
    tables = tskit.TableCollection(600.0)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    r1a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    r1b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    r2a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r2b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r3a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=3.0)
    r3b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=3.0)
    root = tables.nodes.add_row(flags=0, time=5.0)

    for left, right, parent in (
        (0.0, 100.0, r1a),
        (100.0, 200.0, r1b),
        (200.0, 300.0, r2a),
        (300.0, 400.0, r2b),
        (400.0, 500.0, r3a),
        (500.0, 600.0, r3b),
    ):
        tables.edges.add_row(left, right, parent, s0)
        tables.edges.add_row(left, right, root, parent)
    tables.sort()
    ts = tables.tree_sequence()

    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 3
    assert summary["n_recomb_nodes"] == 6
    assert summary["unpaired_recomb_node_ids"] == []
    assert [ev["time"] for ev in summary["events"]] == [1.0, 2.0, 3.0]

    # Uniform SCAR:
    # [0,1): k=1 (599 links) -> exp=599, pairs=0
    # [1,2): k=3 (399 + 2*99 = 597) -> exp=597, pairs=3
    # [2,3): k=5 (199 + 4*99 = 595) -> exp=595, pairs=10
    # [3,5): k=6 (6*99 = 594) -> exp=1188, pairs=15 (dt=2 -> -30)
    # Total exp = 2979, total coal_wait = -(0 + 3 + 10 + 30) = -43.
    scar = SCAR(1e-3, [[0]], 1.0, 600, bounds=(0.0, 10.0))
    rate = 1e-3
    nll = scar.compute_neg_log_like(rate, ts)
    expected_exp = 599.0 + 597.0 + 595.0 + 594.0 * 2.0
    expected_nll = -(
        math.log(rate * 599.0)
        + math.log(rate * 399.0)
        + math.log(rate * 199.0)
        - 43.0
        - rate * expected_exp
    )
    assert scar.last_likelihood_diagnostics["observed_recombination_events"] == 3
    assert scar.last_likelihood_diagnostics["recomb_exposure"] == pytest.approx(expected_exp, rel=1e-12)
    assert nll == pytest.approx(expected_nll, rel=1e-12)
    assert scar.opt_MLE(ts) == pytest.approx(3.0 / expected_exp, rel=1e-12)

    # BoundarySCAR with boundaries [100, 200, 300, 400, 500]:
    # [0,1): 5 boundaries -> 5.0; [1,2): 3 -> 3.0; [2,3): 1 -> 1.0; [3,5): 0 -> 0.0.
    bscar = BoundarySCAR(0.1, [[0]], 1.0, 600, [100, 200, 300, 400, 500], bounds=(0.0, 10.0))
    assert bscar.opt_MLE(ts) == pytest.approx(3.0 / 9.0, rel=1e-12)
    assert bscar.last_likelihood_diagnostics["observed_recombination_events"] == 3
    assert bscar.last_likelihood_diagnostics["recomb_exposure"] == pytest.approx(9.0, rel=1e-12)


def test_multi_breakpoint_mixed_paired_and_unpaired_on_same_child():
    tables = tskit.TableCollection(500.0)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    r1a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    r1b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    r_unpaired = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r2a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=3.0)
    r2b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=3.0)
    root = tables.nodes.add_row(flags=0, time=5.0)

    for left, right, parent in (
        (0.0, 100.0, r1a),
        (100.0, 200.0, r1b),
        (200.0, 300.0, r_unpaired),
        (300.0, 400.0, r2a),
        (400.0, 500.0, r2b),
    ):
        tables.edges.add_row(left, right, parent, s0)
        tables.edges.add_row(left, right, root, parent)
    tables.sort()
    ts = tables.tree_sequence()

    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 2
    assert summary["n_recomb_nodes"] == 5
    assert summary["paired_recomb_node_ids"] == sorted([r1a, r1b, r2a, r2b])
    assert summary["unpaired_recomb_node_ids"] == [r_unpaired]
    assert summary["children_with_unpaired_recomb_parents"] == [
        {"child": s0, "parents": [r_unpaired]}
    ]

    # BoundarySCAR with boundaries [100, 200, 300, 400]:
    # [0, 1): s0 carries [0, 500) -> 4 boundaries -> 4.0
    # [1, 2): s0 carries [200, 500) -> 2 boundaries (300, 400) -> 2.0; r1a, r1b -> 0
    # [2, 3): r_unpaired takes [200, 300) without counting an event;
    #         s0 carries [300, 500) -> 1 boundary (400) -> 1.0
    # [3, 5): all 5 parents carry single segments -> 0 boundaries
    # Total exposure = 7.0, observed_recombination_events = 2.
    bscar = BoundarySCAR(0.1, [[0]], 1.0, 500, [100, 200, 300, 400], bounds=(0.0, 10.0))
    mle = bscar.opt_MLE(ts)
    assert bscar.last_likelihood_diagnostics["status"] == "finite"
    assert bscar.last_likelihood_diagnostics["observed_recombination_events"] == 2
    assert bscar.last_likelihood_diagnostics["recomb_exposure"] == pytest.approx(7.0, rel=1e-12)
    assert mle == pytest.approx(2.0 / 7.0, rel=1e-12)

    scar = SCAR(1e-3, [[0]], 1.0, 500, bounds=(0.0, 10.0))
    scar_mle = scar.opt_MLE(ts)
    assert scar.last_likelihood_diagnostics["status"] == "finite"
    assert scar.last_likelihood_diagnostics["observed_recombination_events"] == 2
    assert scar_mle == pytest.approx(2.0 / scar.last_likelihood_diagnostics["recomb_exposure"], rel=1e-12)


def test_stacked_espalier_multi_segment_arg_agrees_between_summary_and_scar():
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E"])
    t0 = _tree("(((A:1.0,B:1.0):1.0,C:2.0):1.0,(D:1.5,E:1.5):1.5);", ns)
    t1 = _tree("((B:2.0,(A:1.0,C:1.0):1.0):1.0,(D:1.5,E:1.5):1.5);", ns)
    t2 = _tree("((B:2.0,(A:1.0,C:1.0):1.0):1.0,(D:1.5,E:1.5):1.5);", ns)
    t3 = _tree("((B:2.0,C:2.0):1.0,((A:0.8,D:0.8):0.7,E:1.5):1.5);", ns)

    path = reconcile_linked_heights([t0, t1, t2, t3], tree_units="dated")
    path = _jitter_coal_times(path, tree_units="dated")
    path, _ = add_path_rec_nodes(path, rng=np.random.default_rng(7), tree_units="dated")
    ts = ModernDendro2TSConverter.convert(
        path, [(0, 100), (100, 200), (200, 300), (300, 400)], tree_units="dated"
    )

    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 2
    assert summary["unpaired_recomb_node_ids"] == []

    scar = SCAR(1e-3, [[0]], 1.0, 400, bounds=(0.0, 10.0))
    scar_mle = scar.opt_MLE(ts)
    assert scar.last_likelihood_diagnostics["status"] == "finite"
    assert scar.last_likelihood_diagnostics["observed_recombination_events"] == 2
    assert scar_mle > 0.0

    bscar = BoundarySCAR(0.1, [[0]], 1.0, 400, [100, 200, 300], bounds=(0.0, 10.0))
    bscar_mle = bscar.opt_MLE(ts)
    assert bscar.last_likelihood_diagnostics["status"] == "finite"
    assert bscar.last_likelihood_diagnostics["observed_recombination_events"] == 2
    assert bscar_mle > 0.0


def test_simultaneous_two_recomb_pairs_on_same_child_and_multi_pair_twin_repair():
    tables = tskit.TableCollection(400.0)
    s0 = tables.nodes.add_row(flags=SAMPLE_FLAG, time=0.0)
    r1a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r1b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r2a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r2b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    root = tables.nodes.add_row(flags=0, time=5.0)

    for left, right, parent in (
        (0.0, 100.0, r1a),
        (100.0, 200.0, r1b),
        (200.0, 300.0, r2a),
        (300.0, 400.0, r2b),
    ):
        tables.edges.add_row(left, right, parent, s0)
        tables.edges.add_row(left, right, root, parent)
    tables.sort()
    ts = tables.tree_sequence()

    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 2
    assert summary["unpaired_recomb_node_ids"] == []
    assert [ev["parents"] for ev in summary["events"]] == [[r1a, r1b], [r2a, r2b]]

    bscar = BoundarySCAR(0.1, [[0]], 1.0, 400, [100, 200, 300], bounds=(0.0, 10.0))
    assert bscar.opt_MLE(ts) == pytest.approx(2.0 / (3.0 * 2.0), rel=1e-12)
    assert bscar.last_likelihood_diagnostics["observed_recombination_events"] == 2

    # Multi-pair twin preservation in Dendro2TSConverter.fix_time_constraints:
    # Child 0 at t=5.0 has two equal-time recombinant pairs inverted below child 0.
    node_df = pd.DataFrame(
        [
            {"flags": SAMPLE_FLAG, "time": 5.0, "population": -1, "metadata": "T0"},
            {"flags": RECOMBINANT_FLAG, "time": 1.0, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 1.0, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 3.0, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 3.0, "population": -1, "metadata": None},
            {"flags": 0, "time": 10.0, "population": -1, "metadata": None},
        ]
    )
    edge_df = pd.DataFrame(
        [
            {"left": 0.0, "right": 100.0, "parent": 1, "child": 0},
            {"left": 100.0, "right": 200.0, "parent": 2, "child": 0},
            {"left": 200.0, "right": 300.0, "parent": 3, "child": 0},
            {"left": 300.0, "right": 400.0, "parent": 4, "child": 0},
            {"left": 0.0, "right": 100.0, "parent": 5, "child": 1},
            {"left": 100.0, "right": 200.0, "parent": 5, "child": 2},
            {"left": 200.0, "right": 300.0, "parent": 5, "child": 3},
            {"left": 300.0, "right": 400.0, "parent": 5, "child": 4},
        ]
    )
    repaired = Dendro2TSConverter.fix_time_constraints(edge_df, node_df, epsilon=1e-3)
    times = repaired["time"].to_numpy()
    assert times[1] == times[2] and times[1] > times[0]
    assert times[3] == times[4] and times[3] > times[0]
    assert times[5] == pytest.approx(10.0)


def test_repair_node_times_synchronizes_pass2_stacked_chain_recombinant_twins():
    """Regression for #24 P2: stacked-chain recombinant twins stay synchronized during time repair."""
    # Graph:
    #   c(0) @ 0.0 -> r1_L(1) @ 1.0 [0, 100)
    #   c(0) @ 0.0 -> r1_R(2) @ 1.0 [100, 200)
    #   r1_R(2) @ 1.0 -> r2_L(3) @ 0.5 [100, 200)   (inverted below r1_R!)
    #   c(0) @ 0.0 -> r2_R(4) @ 0.5 [200, 300)      (Pass-2 stacked twin of r2_L)
    #   root(5) @ 5.0 above all recombinant nodes
    node_df = pd.DataFrame(
        [
            {"flags": SAMPLE_FLAG, "time": 0.0, "population": -1, "metadata": "C"},
            {"flags": RECOMBINANT_FLAG, "time": 1.0, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 1.0, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 0.5, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 0.5, "population": -1, "metadata": None},
            {"flags": 0, "time": 5.0, "population": -1, "metadata": None},
        ]
    )
    edge_df = pd.DataFrame(
        [
            {"left": 0.0, "right": 100.0, "parent": 1, "child": 0},
            {"left": 100.0, "right": 200.0, "parent": 2, "child": 0},
            {"left": 100.0, "right": 200.0, "parent": 3, "child": 2},
            {"left": 200.0, "right": 300.0, "parent": 4, "child": 0},
            {"left": 0.0, "right": 100.0, "parent": 5, "child": 1},
            {"left": 100.0, "right": 200.0, "parent": 5, "child": 3},
            {"left": 200.0, "right": 300.0, "parent": 5, "child": 4},
        ]
    )

    eps = 1e-3
    repaired_df = Dendro2TSConverter.fix_time_constraints(edge_df, node_df, epsilon=eps)
    times = repaired_df["time"].to_numpy()

    assert times[1] == pytest.approx(times[2])
    assert times[3] == pytest.approx(times[4])
    assert times[3] > times[2]
    assert times[5] > times[3]

    # Modern vectorized path must produce identical synchronized times and preserve 2 paired events.
    tables = Dendro2TSConverter._build_tables_from_dfs(edge_df, node_df, 300.0)
    repaired_tables, _, _ = ModernDendro2TSConverter.fix_time_constraints_vectorized(
        tables, epsilon=eps
    )
    np.testing.assert_allclose(times, repaired_tables.nodes.time, rtol=0.0, atol=1e-15)
    repaired_tables.sort()
    ts = repaired_tables.tree_sequence()
    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 2
    assert summary["unpaired_recomb_node_ids"] == []


def test_repair_node_times_does_not_merge_unrelated_non_adjacent_unpaired_recomb_parents():
    """Regression for #29 Must-fix 2: Pass-3 fallback must not teleport unrelated non-adjacent parents."""
    # Child 0 at t=0.25 has two unrelated unpaired recombinant parents:
    #   r1(1) @ t=0.20 on [0, 100) under coalescent node p1(3) @ t=1.0
    #   r2(2) @ t=5.00 on [200, 300) under root(4) @ t=6.0
    # Because [0, 100) and [200, 300) are not breakpoint-adjacent (gap=100), r1 must
    # NOT be linked to r2 or teleported to t=5.0.
    node_df = pd.DataFrame(
        [
            {"flags": SAMPLE_FLAG, "time": 0.25, "population": -1, "metadata": "C"},
            {"flags": RECOMBINANT_FLAG, "time": 0.20, "population": -1, "metadata": None},
            {"flags": RECOMBINANT_FLAG, "time": 5.00, "population": -1, "metadata": None},
            {"flags": 0, "time": 1.00, "population": -1, "metadata": None},
            {"flags": 0, "time": 6.00, "population": -1, "metadata": None},
        ]
    )
    edge_df = pd.DataFrame(
        [
            {"left": 0.0, "right": 100.0, "parent": 1, "child": 0},
            {"left": 200.0, "right": 300.0, "parent": 2, "child": 0},
            {"left": 0.0, "right": 100.0, "parent": 3, "child": 1},
            {"left": 0.0, "right": 100.0, "parent": 4, "child": 3},
            {"left": 200.0, "right": 300.0, "parent": 4, "child": 2},
        ]
    )

    eps = 1e-3
    repaired_df = Dendro2TSConverter.fix_time_constraints(edge_df, node_df, epsilon=eps)
    times = repaired_df["time"].to_numpy()

    assert times[1] == pytest.approx(0.25 + eps)
    assert times[2] == pytest.approx(5.00)
    assert times[3] == pytest.approx(1.00)
    assert times[4] == pytest.approx(6.00)

    tables = Dendro2TSConverter._build_tables_from_dfs(edge_df, node_df, 300.0)
    repaired_tables, _, _ = ModernDendro2TSConverter.fix_time_constraints_vectorized(
        tables, epsilon=eps
    )
    np.testing.assert_allclose(times, repaired_tables.nodes.time, rtol=0.0, atol=1e-15)
    repaired_tables.sort()
    ts = repaired_tables.tree_sequence()
    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 0
    assert summary["unpaired_recomb_node_ids"] == [1, 2]


