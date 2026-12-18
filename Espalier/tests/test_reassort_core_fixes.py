"""Unit and regression tests for reassortment core fixes across TreeOps, Reconciler, and ARGBuilder."""

import math
from collections import namedtuple

from Bio import SeqIO
import dendropy
import numpy as np
import pytest

from Espalier import ARGBuilder as ARGBuilderMod
from Espalier import MAF, ModernDendro2TSConverter, TreeOps
from Espalier.ARGBuilder import (
    ARGBuilder,
    _ORIG_BUILD_TRELLIS,
    _ORIG_GET_LIKE_ARRAY,
    _ORIG_GET_OR_BUILD_TRELLIS_BUNDLE,
    _ORIG_GET_RECOMB_TRANS_PROBS,
    _ORIG_GET_RSPR_ARRAY,
    _ORIG_GET_SPR_DIST,
    _ORIG_VITERBI,
    _jitter_coal_times,
    _rooted_topology_key,
    add_path_rec_nodes,
)
from Espalier.RAxML import RAxMLRunner
from Espalier.Reconciler import (
    ReconciledTree,
    Reconciler,
    _ORIG_SCORE_CANDIDATES,
    attach_subtree,
    find_attachment_edge,
    reconcile_linked_heights,
)
from Espalier.TreeTime import (
    calc_consistent_node_ages,
    estimate_tree_clock_scale,
    extract_dated_tip_ages,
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


def _roundtrip_tip_ages(tree):
    nwk = tree.as_string(schema="newick", suppress_annotations=True, suppress_rooting=True)
    reloaded = _tree(nwk)
    return extract_dated_tip_ages(reloaded)


# ---------------------------------------------------------------------------
# 1. Dated tip-age preservation in attach_subtree, add_deep_root, reconcile_linked_heights
# ---------------------------------------------------------------------------


def test_add_deep_root_sets_dummy_tip_age_and_preserves_historical_clade_ages():
    ns = dendropy.TaxonNamespace(["M1", "M2", "H3"])
    # Historical-only partial subtree: M1/M2 sampled at age 2.0, H3 at age 5.0; root at age 7.0.
    tree = _tree("((M1:2.0,M2:2.0):3.0,H3:2.0);", ns)
    for lf in tree.leaf_node_iter():
        lf._tip_age = 5.0 if lf.taxon.label == "H3" else 2.0

    deep = TreeOps.add_deep_root(tree, reroot=True, min_root_height=8.0, tree_units="dated")
    dummy = deep.find_node_with_taxon_label("dummy")
    assert dummy is not None
    assert getattr(dummy, "_tip_age", None) == 0.0

    # Recomputing node ages on the deep-rooted tree must NOT reset historical tips to 0.0.
    calc_consistent_node_ages(deep, tree_units="dated")
    ages = {lf.taxon.label: float(lf.age) for lf in deep.leaf_node_iter()}
    assert ages["dummy"] == pytest.approx(0.0, abs=1e-12)
    assert ages["M1"] == pytest.approx(2.0, abs=1e-12)
    assert ages["M2"] == pytest.approx(2.0, abs=1e-12)
    assert ages["H3"] == pytest.approx(5.0, abs=1e-12)


def test_attach_subtree_and_reconciler_dated_preserve_historical_tip_ages_with_zero_drift(
    tmp_path,
):
    """Regression for #37 item 3 / #38: historical tips (up to 5.76 yr) must not teleport to t=0."""
    ns = dendropy.TaxonNamespace(["T2024a", "T2024b", "M1", "M2", "H3", "H4"])
    # Exact calendar tip ages: T2024a=0, T2024b=0, M1=2.0, M2=2.0, H3=5.0, H4=5.76; root at 10.0.
    expected_tip_ages = {
        "T2024a": 0.0,
        "T2024b": 0.0,
        "M1": 2.0,
        "M2": 2.0,
        "H3": 5.0,
        "H4": 5.76,
    }
    # ref: (((T2024a:3, T2024b:3):3 -> age 6, (M1:2, M2:2):2 -> age 6):4 -> root 10, (H3:2, H4:1.24):3 -> age 7..10)
    ref = _tree(
        "(((T2024a:3.0,T2024b:3.0):3.0,(M1:2.0,M2:2.0):2.0):4.0,(H3:2.0,H4:1.24):3.0);",
        ns,
    )
    # alt: move H3 into the historical (M1, M2) clade and attach H4 near T2024a (forcing sister extraction
    # of historical clades AND deep-root regrafts) at exact root age 10.0.
    alt = _tree(
        "(((T2024a:3.0,T2024b:3.0):4.0,H4:1.24):3.0,((M1:2.0,M2:2.0):2.0,H3:1.0):4.0);",
        ns,
    )
    assert extract_dated_tip_ages(ref) == pytest.approx(expected_tip_ages, abs=1e-12)
    assert extract_dated_tip_ages(alt) == pytest.approx(expected_tip_ages, abs=1e-12)

    # 1. Direct attach_subtree check when attachment_sister_node is the historical (M1, M2) clade.
    rec_part = _tree("((T2024a:3.0,T2024b:3.0):3.0,(M1:2.0,M2:2.0):2.0);", ns)
    calc_consistent_node_ages(rec_part, tree_units="dated")
    sub_h3 = _tree("H3:1.0;", ns)
    sub_h3.find_node_with_taxon_label("H3")._tip_age = 5.0
    edge = find_attachment_edge(rec_part, alt, sub_h3)
    merged = attach_subtree(rec_part, sub_h3, alt, edge, tree_units="dated")
    for lf in merged.leaf_node_iter():
        assert float(getattr(lf, "_tip_age")) == pytest.approx(
            expected_tip_ages[lf.taxon.label], abs=1e-12
        )
    merged_rt = _roundtrip_tip_ages(merged)
    for label, age in merged_rt.items():
        assert age == pytest.approx(expected_tip_ages[label], abs=1e-12)

    # 2. Direct attach_subtree when max_height < min_height (older historical tip regrafted below younger parent).
    rec_young = _tree("(((T2024a:2.0,T2024b:2.0):2.0,M1:2.0):6.0,M2:8.0);", ns)
    calc_consistent_node_ages(rec_young, tree_units="dated")
    # Attach H4 (age 5.76) onto T2024a under (T2024a, T2024b) whose parent age is only 2.0 < 5.76!
    guide_young = _tree("((((T2024a:6.0,H4:0.24):1.0,T2024b:7.0):1.0,M1:6.0):2.0,M2:8.0);", ns)
    sub_h4 = _tree("H4:0.24;", ns)
    sub_h4.find_node_with_taxon_label("H4")._tip_age = 5.76
    edge_young = find_attachment_edge(rec_young, guide_young, sub_h4)
    merged_young = attach_subtree(rec_young, sub_h4, guide_young, edge_young, tree_units="dated")
    rt_young = _roundtrip_tip_ages(merged_young)
    for label, age in rt_young.items():
        assert age == pytest.approx(expected_tip_ages[label], abs=1e-12)

    # 3. Full Reconciler end-to-end in dated mode + ModernDendro2TSConverter.
    seq_file = tmp_path / "dated.fasta"
    seq_file.write_text("".join(f">{t}\nACGTACGTAC\n" for t in expected_tip_ages))

    class _ConstantScorer:
        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.full(10, -1.0) for _ in trees]

    maf = MAF.get_maf_4cut(ref, alt)
    assert len(maf) >= 2
    rec = Reconciler(
        _ConstantScorer(),
        lower_bound_ratio=0.1,
        prior_gamma=0.0,
        tree_units="dated",
        independent_segments=True,
        temp_dir=str(tmp_path),
    )
    sampled = rec(ref, alt, TreeOps.clone_tree_list(maf), str(seq_file))
    assert sampled
    for nd in sampled:
        rt_ages = _roundtrip_tip_ages(nd.tree)
        for label, exp_age in expected_tip_ages.items():
            assert rt_ages[label] == pytest.approx(exp_age, abs=1e-9), (
                f"Historical tip {label} drifted: got {rt_ages[label]}, expected {exp_age}"
            )

    # Convert a 2-segment dated path through height reconciliation + TS converter: 0 tip error, 0 time fixes.
    path = dendropy.TreeList(
        [TreeOps.clone_tree(ref), TreeOps.clone_tree(sampled[0].tree)],
        taxon_namespace=ns,
    )
    path = reconcile_linked_heights(path, tree_units="dated")
    path = _jitter_coal_times(path, tree_units="dated")
    path_rec, _ = add_path_rec_nodes(path, time_placement="midpoint", tree_units="dated")
    ts, metrics = ModernDendro2TSConverter.convert_with_metrics(
        path_rec, [(0, 500), (500, 1000)], tree_units="dated"
    )
    assert metrics.n_time_fixes == 0
    ts_tip_times = sorted(round(float(ts.node(u).time), 6) for u in ts.samples())
    assert ts_tip_times == sorted(expected_tip_ages.values())


def test_reconcile_linked_heights_dated_harmonizes_tip_ages_order_invariantly():
    """Median tip-age harmonization must be 100% segment-order invariant with zero child>=parent errors."""
    ns = dendropy.TaxonNamespace(["T0", "T1", "M1", "H3"])
    # Four segments with slight heterochronous tip-age jitter across segments:
    # H3 ages: [5.0, 5.4, 4.8, 5.0] -> median 5.0
    # M1 ages: [2.0, 2.2, 1.8, 2.0] -> median 2.0
    # T0, T1:  [0.0, 0.0, 0.0, 0.0] -> median 0.0
    raw_trees = [
        _tree("(H3:5.0,(M1:6.0,(T0:4.0,T1:4.0):4.0):2.0);", ns),      # H3=5.0, M1=2.0
        _tree("(M1:7.8,(H3:2.6,(T0:4.0,T1:4.0):4.0):2.0);", ns),      # H3=5.4, M1=2.2
        _tree("(H3:5.2,(M1:6.2,(T0:4.0,T1:4.0):4.0):2.0);", ns),      # H3=4.8, M1=1.8
        _tree("((H3:3.0,M1:6.0):2.0,(T0:4.0,T1:4.0):6.0);", ns),      # H3=5.0, M1=2.0
    ]

    orders = [
        [0, 1, 2, 3],
        [3, 2, 1, 0],
        [1, 3, 0, 2],
    ]
    observed_ts_times = []
    for order in orders:
        path = [TreeOps.clone_tree(raw_trees[idx]) for idx in order]
        reconciled = reconcile_linked_heights(path, tree_units="dated")
        for tr in reconciled:
            rt = _roundtrip_tip_ages(tr)
            assert rt["T0"] == pytest.approx(0.0, abs=1e-9)
            assert rt["T1"] == pytest.approx(0.0, abs=1e-9)
            assert rt["M1"] == pytest.approx(2.0, abs=1e-9)
            assert rt["H3"] == pytest.approx(5.0, abs=1e-9)
            for edge in tr.postorder_edge_iter():
                if edge.length is not None:
                    assert edge.length >= 0.0

        jittered = _jitter_coal_times(reconciled, tree_units="dated")
        path_rec, _ = add_path_rec_nodes(
            jittered, rng=np.random.default_rng(7), tree_units="dated"
        )
        intervals = [(i * 100, (i + 1) * 100) for i in range(4)]
        ts, metrics = ModernDendro2TSConverter.convert_with_metrics(
            path_rec, intervals, tree_units="dated"
        )
        assert metrics.n_time_fixes == 0
        observed_ts_times.append(sorted(round(float(ts.node(u).time), 6) for u in ts.samples()))

    assert observed_ts_times[0] == [0.0, 0.0, 2.0, 5.0]
    assert observed_ts_times[1] == observed_ts_times[0]
    assert observed_ts_times[2] == observed_ts_times[0]


# ---------------------------------------------------------------------------
# 2. independent_segments isolation, ref branch-scale normalization, polytomies
# ---------------------------------------------------------------------------


def test_reconciler_independent_segments_zero_flanking_leakage_across_prior_gammas(tmp_path):
    """With independent_segments=True, flanking sites must contribute exactly 0 regardless of prior_gamma."""
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.05,B:0.05):0.05,(C:0.05,D:0.05):0.05);", ns)
    alt = _tree("((A:0.05,C:0.05):0.05,(B:0.05,D:0.05):0.05);", ns)
    maf = MAF.get_maf_4cut(ref, alt)

    # Concat alignment: seg0 [0, 20) is all 'A', seg1 [20, 40) is all 'C', seg2 [40, 60) is all 'G'.
    concat_fa = tmp_path / "concat.fa"
    seg1_only_fa = tmp_path / "seg1_only.fa"
    concat_fa.write_text("".join(f">{t}\n{'A'*20}{'C'*20}{'G'*20}\n" for t in ("A", "B", "C", "D")))
    seg1_only_fa.write_text("".join(f">{t}\n{'C'*20}\n" for t in ("A", "B", "C", "D")))

    seen_lengths = []
    seen_seqs = []

    class _SiteMarkerRAxML:
        def get_site_likelihoods_batch(self, trees, subset_seq_file, **_kw):
            records = list(SeqIO.parse(subset_seq_file, "fasta"))
            seq_str = str(records[0].seq)
            seen_lengths.append(len(seq_str))
            seen_seqs.append(seq_str)
            # Assign distinct per-base scores so any leaked 'A' or 'G' immediately changes logL.
            base_score = {"A": -100.0, "C": -1.0, "G": -50.0, "T": -10.0}
            arr = np.array([base_score[ch] for ch in seq_str], dtype=float)
            return [arr.copy() for _ in trees]

    for prior_gamma in (0.0, 1e-4, 0.1):
        seen_lengths.clear()
        seen_seqs.clear()
        rec = Reconciler(
            _SiteMarkerRAxML(),
            lower_bound_ratio=0.1,
            prior_gamma=prior_gamma,
            independent_segments=True,
            temp_dir=str(tmp_path),
        )
        sampled_from_concat = rec(
            ref, alt, TreeOps.clone_tree_list(maf), str(concat_fa), start_pos=20, end_pos=40
        )
        assert seen_lengths and all(n == 20 for n in seen_lengths)
        assert all(s == "C" * 20 for s in seen_seqs)

        sampled_direct = rec(
            ref, alt, TreeOps.clone_tree_list(maf), str(seg1_only_fa)
        )
        # Score must equal exactly 20 * (-1.0) = -20.0 with zero leakage from A (-100) or G (-50).
        assert sampled_from_concat[0].like == pytest.approx(-20.0, abs=1e-12)
        assert sampled_direct[0].like == pytest.approx(-20.0, abs=1e-12)


def test_reconciler_independent_segments_eliminates_ref_branch_scale_bias_on_slow_segment(
    tmp_path,
):
    """3x-slower MP-like segment must not penalize ref regrafts due to HA-like ref branch scale."""
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    # ref (HA-like) is 3x longer than alt (MP-like); alt has one weak/noisy SPR move.
    ref_ha = _tree(
        "(((A:0.045,B:0.045):0.045,C:0.09):0.03,(D:0.06,(E:0.03,F:0.03):0.03):0.03);",
        ns,
    )
    alt_mp = _tree(
        "(((A:0.015,C:0.015):0.015,B:0.03):0.01,(D:0.02,(E:0.01,F:0.01):0.01):0.01);",
        ns,
    )
    orig_ref_len = float(ref_ha.length())
    alt_len = float(alt_mp.length())
    assert orig_ref_len == pytest.approx(3.0 * alt_len, rel=1e-6)

    seq_file = tmp_path / "mp.fasta"
    seq_file.write_text("".join(f">{t}\nACGTACGTAC\n" for t in ("A", "B", "C", "D", "E", "F")))

    class _ScaleSensitiveRAxML:
        """Models RAxML-NG --opt-branches off: strong penalty when branch lengths deviate from alt_len."""

        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            out = []
            for tr in trees:
                # True topology prefers ref slightly (+0.5 logL), unless penalized by branch scale!
                is_ref_clade = any(
                    {lf.taxon.label for lf in nd.leaf_iter()} == {"A", "B"}
                    for nd in tr.internal_nodes()
                )
                topo_bonus = 0.5 if is_ref_clade else 0.0
                scale_penalty = -400.0 * abs(float(tr.length()) - alt_len)
                total = -100.0 + topo_bonus + scale_penalty
                arr = np.zeros(10, dtype=float)
                arr[0] = total
                out.append(arr)
            return out

    maf = MAF.get_maf_4cut(ref_ha, alt_mp)

    # Without independent_segments (legacy substitution mode): unscaled ref loses badly on branch scale.
    rec_legacy = Reconciler(
        _ScaleSensitiveRAxML(),
        lower_bound_ratio=0.1,
        prior_gamma=0.0,
        min_alt_logl_gain=2.0,
        independent_segments=False,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    sampled_legacy = rec_legacy(ref_ha, alt_mp, TreeOps.clone_tree_list(maf), str(seq_file))
    assert any(nd.alt_steps > 0 for nd in sampled_legacy)

    # With independent_segments=True: working copy of ref is rescaled to alt.length(),
    # eliminating branch-scale bias so min_alt_logl_gain=2.0 cleanly retains ref (0 alt_steps)!
    rec_indep = Reconciler(
        _ScaleSensitiveRAxML(),
        lower_bound_ratio=0.1,
        prior_gamma=0.0,
        min_alt_logl_gain=2.0,
        independent_segments=True,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    sampled_indep = rec_indep(ref_ha, alt_mp, TreeOps.clone_tree_list(maf), str(seq_file))
    assert len(sampled_indep) == 1
    assert sampled_indep[0].alt_steps == 0
    assert MAF.get_spr_dist(ref_ha, sampled_indep[0].tree) == 0
    # Caller's original ref must NEVER be mutated!
    assert float(ref_ha.length()) == pytest.approx(orig_ref_len, abs=1e-12)


def test_attach_subtree_deep_rooted_substitutions_does_not_inject_synthetic_stem():
    """Deep-rooting a tiny substitution-scale tree must not leak add_deep_root's ~1.0 stem length."""
    ns = dendropy.TaxonNamespace(["A", "B", "C"])
    rec = _tree("(A:0.005,B:0.005);", ns)
    sub = _tree("C:0.004;", ns)
    # In guide, A, B, C meet at root where sis_mrca == mrca (so d_sis is None).
    guide = _tree("((A:0.005,C:0.004):0.002,B:0.005);", ns)
    edge = rec.seed_node.edge
    merged = attach_subtree(rec, sub, guide, edge, tree_units="substitutions")
    # Total tree length must stay near ~0.014, NOT jump to ~1.01 from add_deep_root!
    assert float(merged.length()) < 0.05


@pytest.mark.requires_raxml
def test_reconciler_independent_segments_eliminates_real_raxml_scale_bias(tmp_path):
    """Verify with real RAxML-NG that 3x ref length mismatch no longer forces spurious alt regrafts."""
    if not has_raxml():
        pytest.skip("raxml-ng is required")

    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    # Identical true signal supporting ((A,B),C) vs (D,(E,F)), but ref is 4x longer than alt!
    ref_fast = _tree(
        "(((A:0.08,B:0.08):0.08,C:0.16):0.08,(D:0.16,(E:0.08,F:0.08):0.08):0.08);",
        ns,
    )
    alt_slow = _tree(
        "(((A:0.02,C:0.02):0.02,B:0.04):0.02,(D:0.04,(E:0.02,F:0.02):0.02):0.02);",
        ns,
    )
    # Slow segment alignment: ~98% invariant + 2 synapomorphies supporting (A,B) (ref topology!).
    base = "ACGT" * 70
    seq_file = tmp_path / "mp_like.fasta"
    seq_file.write_text(
        f">A\nAA{base}\n"
        f">B\nAA{base}\n"
        f">C\nCC{base}\n"
        f">D\nTT{base}\n"
        f">E\nGG{base}\n"
        f">F\nGG{base}\n"
    )
    raxml = RAxMLRunner(temp_dir=str(tmp_path))
    maf = MAF.get_maf_4cut(ref_fast, alt_slow)
    rec = Reconciler(
        raxml,
        lower_bound_ratio=0.1,
        prior_gamma=0.0,
        min_alt_logl_gain=2.0,
        independent_segments=True,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    sampled = rec(ref_fast, alt_slow, TreeOps.clone_tree_list(maf), str(seq_file))
    assert sampled
    assert all(nd.alt_steps == 0 for nd in sampled)
    assert MAF.get_spr_dist(ref_fast, sampled[0].tree) == 0


def test_reconciler_and_argbuilder_resolve_polytomies_on_working_clones(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    # Multifurcating ref and local trees (e.g., TreeTime outputs with 3-way polytomies).
    ref_poly = _tree("((A:1.0,B:1.0,C:1.0):2.0,(D:1.0,E:1.0,F:1.0):2.0);", ns)
    alt_poly = _tree("((A:1.0,B:1.0,D:1.0):2.0,(C:1.0,E:1.0,F:1.0):2.0);", ns)
    assert any(len(nd.child_nodes()) > 2 for nd in ref_poly.postorder_internal_node_iter())

    t0 = tmp_path / "seg0.tre"
    t1 = tmp_path / "seg1.tre"
    ref_poly.write(path=str(t0), schema="newick", suppress_rooting=True)
    alt_poly.write(path=str(t1), schema="newick", suppress_rooting=True)
    s0 = tmp_path / "seg0.fa"
    s1 = tmp_path / "seg1.fa"
    fasta = "".join(f">{t}\nACGTACGTAC\n" for t in ("A", "B", "C", "D", "E", "F"))
    s0.write_text(fasta)
    s1.write_text(fasta)

    class _BinaryCheckingRAxML:
        model = "GTR"
        precision = 6

        @staticmethod
        def _assert_binary(trees):
            for tr in trees:
                for nd in tr.postorder_internal_node_iter():
                    assert len(nd.child_nodes()) <= 2, "Polytomy leaked into RAxML scorer!"

        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            self._assert_binary(trees)
            return [np.full(10, -1.0) for _ in trees]

        def get_tree_likelihoods_batch(self, trees, _seq, **_kw):
            self._assert_binary(trees)
            return [-10.0 for _ in trees]

    raxml = _BinaryCheckingRAxML()
    rec = Reconciler(
        raxml,
        independent_segments=True,
        tree_units="dated",
        temp_dir=str(tmp_path),
    )
    builder = ARGBuilder(
        rec,
        raxml,
        max_sample_size=4,
        independent_segments=True,
        tree_units="dated",
        temp_dir=str(tmp_path),
    )
    trellis, _sources, _likes, _rspr = builder._get_or_build_trellis_bundle(
        [str(t0), str(t1)], [str(s0), str(s1)], ref_poly, boundary_mode=True
    )
    for seg_trees in trellis:
        for tr in seg_trees:
            assert all(len(nd.child_nodes()) <= 2 for nd in tr.postorder_internal_node_iter())
    # Caller's ref_poly must remain unmutated.
    assert any(len(nd.child_nodes()) > 2 for nd in ref_poly.postorder_internal_node_iter())


def test_trellis_cache_key_includes_independent_segments_and_boundary_mode(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)

    class _DummyRAxML:
        model = "GTR"
        precision = 6

    raxml = _DummyRAxML()
    rec = Reconciler(raxml, independent_segments=False, temp_dir=str(tmp_path))
    builder = ARGBuilder(rec, raxml, independent_segments=False, temp_dir=str(tmp_path))
    trees = [str(tmp_path / "t0.tre"), str(tmp_path / "t1.tre")]
    seqs = [str(tmp_path / "s0.fa"), str(tmp_path / "s1.fa")]

    k_base = builder._trellis_cache_key(trees, seqs, ref)
    assert k_base == builder._trellis_cache_key(trees, seqs, ref, boundary_mode=False)
    assert builder._trellis_cache_key(trees, seqs, ref, boundary_mode=True) != k_base

    builder.independent_segments = True
    assert builder._trellis_cache_key(trees, seqs, ref) != k_base
    builder.independent_segments = False

    rec.independent_segments = True
    assert builder._trellis_cache_key(trees, seqs, ref) != k_base


# ---------------------------------------------------------------------------
# 3. boundary_mode=True transitions, symmetric trellis pooling, raw-ML exclusion
# ---------------------------------------------------------------------------


def _make_dated_star_ladder(n_taxa, total_length, ns=None):
    if ns is None:
        ns = dendropy.TaxonNamespace([f"t{i}" for i in range(n_taxa)])
    tree = dendropy.Tree(taxon_namespace=ns, is_rooted=True)
    # 2*n_taxa - 2 non-root edges; set uniform edge length so total length == total_length.
    n_branches = 2 * n_taxa - 2
    per_edge = float(total_length) / float(n_branches)
    curr = tree.seed_node
    for i in range(n_taxa - 1):
        curr.new_child(taxon=ns[i], edge_length=per_edge)
        nxt = curr.new_child(edge_length=per_edge)
        curr = nxt
    curr.taxon = ns[n_taxa - 1]
    return tree


def test_boundary_mode_trans_probs_symmetric_and_edge_normalized_without_saturation():
    Segment = namedtuple("Segment", "start end length")
    ns = dendropy.TaxonNamespace([f"t{i}" for i in range(33)])
    # Unequal dated tree lengths: 80 yr vs 120 yr (mean 100 yr, n=33 -> 2n-3 = 63 edges).
    t_short = _make_dated_star_ladder(33, 80.0, ns=ns)
    t_long = _make_dated_star_ladder(33, 120.0, ns=ns)
    assert t_short.length() == pytest.approx(80.0, rel=1e-9)
    assert t_long.length() == pytest.approx(120.0, rel=1e-9)

    builder = ARGBuilder(reconciler=None, raxml=None, max_sample_size=4)
    builder.segments = [Segment(0, 1700, 1700), Segment(1700, 2450, 750)]

    rspr_fwd = [None, np.array([[0.0, 1.0], [1.0, 2.0]])]
    log_fwd = builder._get_recomb_trans_probs(
        [[t_short, t_long], [t_short, t_long]],
        rec_rate=0.05,
        rSPR_array=rspr_fwd,
        boundary_mode=True,
        return_log=True,
    )[1]

    # Symmetry: (t_short -> t_long, rSPR=1) MUST equal (t_long -> t_short, rSPR=1)
    assert log_fwd[0, 1] == pytest.approx(log_fwd[1, 0], abs=1e-12)

    # Verify exact analytical per-edge scaling on average length 100 yr, n_edges=63:
    # lambda_edge = 0.05 * 100 / 63 = 0.079365 -> p_spr = 0.06849 -> log(p_spr) = -2.681 nats/SPR
    # (NOT saturated at -0.693 nats/SPR!).
    expected_lam = 0.05 * 100.0 / 63.0
    expected_p = expected_lam / (1.0 + 2.0 * expected_lam)
    expected_step_penalty = math.log(expected_p)
    assert expected_step_penalty < -2.0
    assert log_fwd[0, 1] == pytest.approx(math.log1p(-expected_p) + expected_step_penalty, abs=1e-12)

    # Check sample-size stability: 100-taxon tree at same mean branch length (~1.59 yr/edge)
    # has the exact same per-SPR penalty (does not collapse as n grows).
    ns100 = dendropy.TaxonNamespace([f"u{i}" for i in range(100)])
    l100 = 100.0 * (197.0 / 63.0)
    t100 = _make_dated_star_ladder(100, l100, ns=ns100)
    log_100 = builder._get_recomb_trans_probs(
        [[t100], [t100]],
        rec_rate=0.05,
        rSPR_array=[None, np.array([[1.0]])],
        boundary_mode=True,
        return_log=True,
    )[1][0, 0]
    assert log_100 == pytest.approx(log_fwd[0, 1], abs=1e-9)


def test_boundary_mode_symmetric_trellis_pooling_is_segment_order_invariant(tmp_path):
    """4-segment reassortment with non-adjacent co-reassortment (seg1 & seg3) must be order-invariant."""
    ns = dendropy.TaxonNamespace(list("ABCDEF"))
    t_ref = _tree("(((A:0.05,B:0.05):0.05,C:0.10):0.05,(D:0.10,(E:0.05,F:0.05):0.05):0.05);", ns)
    t_reassort = _tree(
        "(((A:0.05,D:0.05):0.05,C:0.10):0.05,(B:0.10,(E:0.05,F:0.05):0.05):0.05);", ns
    )
    t_other = _tree(
        "(((A:0.05,B:0.05):0.05,E:0.10):0.05,(D:0.10,(C:0.05,F:0.05):0.05):0.05);", ns
    )
    k_ref = _rooted_topology_key(t_ref)
    k_reassort = _rooted_topology_key(t_reassort)
    k_other = _rooted_topology_key(t_other)
    assert len({k_ref, k_reassort, k_other}) == 3

    # Segment 0: ref; Segment 1: reassort; Segment 2: other; Segment 3: reassort (non-adjacent to seg 1!)
    seg_trees_map = {"seg0": t_ref, "seg1": t_reassort, "seg2": t_other, "seg3": t_reassort}
    seg_tree_files = {}
    seg_seq_files = {}
    seg_seq_content = {
        "seg0": "AAAA" * 10,
        "seg1": "CCCC" * 12,
        "seg2": "GGGG" * 8,
        "seg3": "TTTT" * 15,
    }
    for name, tr in seg_trees_map.items():
        tf = tmp_path / f"{name}.tre"
        tr.write(path=str(tf), schema="newick", suppress_rooting=True)
        seg_tree_files[name] = str(tf)
        sf = tmp_path / f"{name}.fa"
        sf.write_text("".join(f">{tx}\n{seg_seq_content[name]}\n" for tx in "ABCDEF"))
        seg_seq_files[name] = str(sf)

    # Deterministic per-segment topology scorer that also asserts zero concatenation files.
    seg_topo_scores = {
        "seg0": {k_ref: -10.0, k_reassort: -12.0, k_other: -15.0},
        "seg1": {k_ref: -20.0, k_reassort: -11.0, k_other: -25.0},
        "seg2": {k_ref: -18.0, k_reassort: -19.0, k_other: -12.0},
        "seg3": {k_ref: -21.0, k_reassort: -10.5, k_other: -24.0},
    }

    def _seg_name_from_seq(seq_file):
        assert "temp_concat_seqs.fasta" not in str(seq_file)
        first = str(next(SeqIO.parse(seq_file, "fasta")).seq)
        for name, seq in seg_seq_content.items():
            if first == seq:
                return name
        raise AssertionError(f"Unexpected sequence in {seq_file}: {first[:10]}")

    class _OrderInvariantRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, trees, seq_file, **_kw):
            name = _seg_name_from_seq(seq_file)
            n_sites = len(seg_seq_content[name])
            out = []
            for tr in trees:
                sc = seg_topo_scores[name].get(_rooted_topology_key(tr), -30.0)
                out.append(np.full(n_sites, sc / n_sites))
            return out

        def get_tree_likelihoods_batch(self, trees, seq_file, **_kw):
            name = _seg_name_from_seq(seq_file)
            return [
                seg_topo_scores[name].get(_rooted_topology_key(tr), -30.0)
                for tr in trees
            ]

    class _OrderInvariantReconciler:
        beam_mode = "pareto"
        prior_gamma = 0.1
        lower_bound_ratio = 0.1
        beam_width = 16
        min_alt_logl_gain = 0.0
        max_search_nodes = 1000
        canonicalize = True
        deduplicate = True
        tree_units = "substitutions"
        clock_rate = None
        independent_segments = True

        def __call__(self, ref_t, local_t, maf, seq_file, start, end):
            name = _seg_name_from_seq(seq_file)
            assert start == 0 and end == len(seg_seq_content[name])
            k_loc = _rooted_topology_key(local_t)
            return [
                ReconciledTree(
                    tree=TreeOps.clone_tree(local_t),
                    like=seg_topo_scores[name][k_loc],
                    source="Reconciled",
                    alt_steps=0 if k_loc == k_ref else max(1, len(maf) - 1),
                )
            ]

    def _run_for_order(order):
        rec = _OrderInvariantReconciler()
        raxml = _OrderInvariantRAxML()
        builder = ARGBuilder(
            rec,
            raxml,
            max_sample_size=6,
            independent_segments=True,
            temp_dir=str(tmp_path),
        )
        t_files = [seg_tree_files[n] for n in order]
        s_files = [seg_seq_files[n] for n in order]
        trellis, sources, likes, _rspr = builder._get_or_build_trellis_bundle(
            t_files, s_files, t_ref, reuse_trellis=False, boundary_mode=True
        )
        by_name = {}
        for name, trees_loc, srcs_loc, likes_loc in zip(order, trellis, sources, likes):
            by_name[name] = (
                [_rooted_topology_key(tr) for tr in trees_loc],
                list(srcs_loc),
                [round(float(v), 9) for v in likes_loc],
            )
        return by_name

    fwd = _run_for_order(["seg0", "seg1", "seg2", "seg3"])
    rev = _run_for_order(["seg3", "seg2", "seg1", "seg0"])
    perm = _run_for_order(["seg2", "seg0", "seg3", "seg1"])

    # Exact bit-for-bit order invariance across all permutations!
    assert fwd == rev == perm

    # Symmetric pooling: seg0 (first segment!) MUST receive pooled Previous candidates from seg1/seg2/seg3!
    seg0_topos, seg0_sources, _ = fwd["seg0"]
    assert "Previous" in seg0_sources
    assert k_reassort in seg0_topos
    assert k_other in seg0_topos


def test_boundary_mode_excludes_raw_ml_when_min_alt_logl_gain_positive_and_preserves_scaling(
    tmp_path,
):
    """When boundary_mode=True and min_alt_logl_gain > 0, raw ML is excluded yet _get_like_array scales via ml_ref_trees."""
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    # ref (HA-like) length = 0.60; seg0 ML (MP-like) length = 0.20 (3x slower!) with noisy discordant topology.
    ref = _tree("((A:0.10,B:0.10):0.10,(C:0.10,D:0.10):0.10);", ns)  # length 0.60
    ml_mp = _tree("((A:0.03,C:0.03):0.04,(B:0.03,D:0.03):0.04);", ns)  # length 0.20
    ml_na = _tree("((A:0.15,B:0.15):0.15,(C:0.15,D:0.15):0.15);", ns)  # length 0.90
    mp_len = float(ml_mp.length())
    na_len = float(ml_na.length())

    t0 = tmp_path / "mp.tre"
    t1 = tmp_path / "na.tre"
    ml_mp.write(path=str(t0), schema="newick", suppress_rooting=True)
    ml_na.write(path=str(t1), schema="newick", suppress_rooting=True)
    s0 = tmp_path / "mp.fa"
    s1 = tmp_path / "na.fa"
    s0.write_text("".join(f">{tx}\nAAAAACCCCC\n" for tx in "ABCD"))
    s1.write_text("".join(f">{tx}\nGGGGTTTTTT\n" for tx in "ABCD"))

    observed_scored_lengths = {str(s0): [], str(s1): []}

    class _InspectingRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.full(10, -1.0) for _ in trees]

        def get_tree_likelihoods_batch(self, trees, seq_file, **_kw):
            for tr in trees:
                observed_scored_lengths[str(seq_file)].append(float(tr.length()))
            return [-10.0 for _ in trees]

    # Case A: min_alt_logl_gain = 2.0 -> raw ML MUST be excluded from trellis candidates!
    rec_strict = Reconciler(
        _InspectingRAxML(),
        min_alt_logl_gain=2.0,
        independent_segments=True,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    raxml_strict = _InspectingRAxML()
    builder_strict = ARGBuilder(
        rec_strict,
        raxml_strict,
        max_sample_size=4,
        independent_segments=True,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    trellis, sources, _likes, _rspr = builder_strict._get_or_build_trellis_bundle(
        [str(t0), str(t1)], [str(s0), str(s1)], ref, reuse_trellis=False, boundary_mode=True
    )
    for loc in range(2):
        assert "ML" not in sources[loc], f"Raw ML leaked into trellis at segment {loc}: {sources[loc]}"
        assert "Consensus" in sources[loc]
    # Explicit ml_ref_trees must be tracked and used to scale all scoring clones to each segment's ML length!
    assert builder_strict.ml_ref_trees is not None and len(builder_strict.ml_ref_trees) == 2
    assert observed_scored_lengths[str(s0)]
    assert all(val == pytest.approx(mp_len, rel=1e-6) for val in observed_scored_lengths[str(s0)])
    assert all(val == pytest.approx(na_len, rel=1e-6) for val in observed_scored_lengths[str(s1)])

    # Also verify dated mode scales via explicit ml_ref_trees when ML is excluded!
    observed_scales = []

    class _DatedScaleSpyRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.full(10, -1.0) for _ in trees]

        def get_tree_likelihoods_batch(self, trees, _seq, branch_scale=1.0, **_kw):
            observed_scales.append(float(branch_scale))
            return [-10.0 for _ in trees]

    # Distinct nucleotide divergence per segment so clock scale depends on the segment ML tree.
    s0_dated = tmp_path / "mp_dated.fa"
    s0_dated.write_text(">A\nAAAAACCCCC\n>B\nAAAAACCCCT\n>C\nAAAAATTTTT\n>D\nAAAAATTTTG\n")
    s1_dated = tmp_path / "na_dated.fa"
    s1_dated.write_text(">A\nAAAAAAAAAA\n>B\nTTTTTTTTTT\n>C\nCCCCCCCCCC\n>D\nGGGGGGGGGG\n")
    dated_raxml = _DatedScaleSpyRAxML()
    rec_dated = Reconciler(
        dated_raxml,
        min_alt_logl_gain=2.0,
        independent_segments=True,
        tree_units="dated",
        temp_dir=str(tmp_path),
    )
    builder_dated = ARGBuilder(
        rec_dated,
        dated_raxml,
        max_sample_size=4,
        independent_segments=True,
        tree_units="dated",
        temp_dir=str(tmp_path),
    )
    _tr_d, src_d, _lk_d, _rs_d = builder_dated._get_or_build_trellis_bundle(
        [str(t0), str(t1)], [str(s0_dated), str(s1_dated)], ref, reuse_trellis=False, boundary_mode=True
    )
    assert all("ML" not in s for s in src_d)
    assert observed_scales[0] == pytest.approx(estimate_tree_clock_scale(ml_mp, str(s0_dated)), rel=1e-6)
    assert observed_scales[1] == pytest.approx(estimate_tree_clock_scale(ml_na, str(s1_dated)), rel=1e-6)

    # Case B: min_alt_logl_gain == 0.0 -> ML is retained.
    rec_zero = Reconciler(
        _InspectingRAxML(),
        min_alt_logl_gain=0.0,
        independent_segments=True,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    builder_zero = ARGBuilder(
        rec_zero,
        _InspectingRAxML(),
        max_sample_size=4,
        independent_segments=True,
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    _tr0, src0, _lk0, _rs0 = builder_zero._get_or_build_trellis_bundle(
        [str(t0), str(t1)], [str(s0), str(s1)], ref, reuse_trellis=False, boundary_mode=True
    )
    assert all("ML" in s for s in src0)


# ---------------------------------------------------------------------------
# 4. Explicit regression: recombination mode & monkeypatch sentinels unchanged
# ---------------------------------------------------------------------------


def test_recombination_mode_behavior_and_monkeypatch_sentinels_unchanged(tmp_path):
    """Recombination mode (independent_segments=False, boundary_mode=False) must stay identical."""
    # Verify all _ORIG_* sentinels remain intact.
    assert _ORIG_BUILD_TRELLIS is ARGBuilder._build_trellis
    assert _ORIG_GET_LIKE_ARRAY is ARGBuilder._get_like_array
    assert _ORIG_GET_RECOMB_TRANS_PROBS is ARGBuilder._get_recomb_trans_probs
    assert _ORIG_GET_OR_BUILD_TRELLIS_BUNDLE is ARGBuilder._get_or_build_trellis_bundle
    assert _ORIG_GET_RSPR_ARRAY is ARGBuilderMod._get_rSPR_array
    assert _ORIG_GET_SPR_DIST is MAF.get_spr_dist
    assert _ORIG_VITERBI is ARGBuilderMod.viterbi
    assert _ORIG_SCORE_CANDIDATES is Reconciler._score_candidates

    # Default flags are False (recombination mode), and independent_segments is an explicit signature parameter.
    import inspect
    assert "independent_segments" in inspect.signature(Reconciler.__init__).parameters
    assert "independent_segments" in inspect.signature(ARGBuilder.__init__).parameters
    rec_default = Reconciler(raxml=None, temp_dir=str(tmp_path))
    assert rec_default.independent_segments is False
    argb_default = ARGBuilder(rec_default, raxml=None, temp_dir=str(tmp_path))
    assert argb_default.independent_segments is False

    # Recombination transition probabilities (boundary_mode=False) MUST keep the exact
    # legacy formula: lambda_rec = rec_rate * seg_length * tree_i.length() (asymmetric, no / n_edges).
    Segment = namedtuple("Segment", "start end length")
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    t_a = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)  # length 0.8
    t_b = _tree("((A:0.3,B:0.3):0.6,(C:0.3,D:0.3):0.6);", ns)  # length 2.4
    argb_default.segments = [Segment(0, 500, 500), Segment(500, 1000, 500)]
    rspr = [None, np.array([[1.0]])]
    log_ab = argb_default._get_recomb_trans_probs(
        [[t_a], [t_b]], rec_rate=1e-4, rSPR_array=rspr, boundary_mode=False, return_log=True
    )[1][0, 0]
    lam_legacy = 1e-4 * 500.0 * float(t_a.length())
    p_legacy = lam_legacy / (1.0 + 2.0 * lam_legacy)
    assert log_ab == pytest.approx(math.log1p(-p_legacy) + math.log(p_legacy), abs=1e-12)

    # Recombination _build_trellis (boundary_mode=False, independent_segments=False):
    # concatenates alignments, applies flanking prior_gamma, uses linear loc-1 carry-over
    # (so seg 0 has 0 'Previous' trees), and retains 'ML' even when min_alt_logl_gain > 0.
    t_alt = _tree("((A:0.1,C:0.1):0.2,(B:0.1,D:0.1):0.2);", ns)
    f0 = tmp_path / "r0.tre"
    f1 = tmp_path / "r1.tre"
    t_a.write(path=str(f0), schema="newick", suppress_rooting=True)
    t_alt.write(path=str(f1), schema="newick", suppress_rooting=True)
    s0 = tmp_path / "r0.fa"
    s1 = tmp_path / "r1.fa"
    s0.write_text("".join(f">{tx}\nAAAA\n" for tx in "ABCD"))
    s1.write_text("".join(f">{tx}\nTTTT\n" for tx in "ABCD"))

    seen_concat_files = []

    class _LegacyInspectRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, trees, seq_file, **_kw):
            seen_concat_files.append(str(seq_file))
            n_sites = len(next(SeqIO.parse(seq_file, "fasta")).seq)
            return [np.full(n_sites, -1.0) for _ in trees]

        def get_tree_likelihoods_batch(self, trees, _seq, **_kw):
            return [-4.0 for _ in trees]

    raxml_leg = _LegacyInspectRAxML()
    rec_leg = Reconciler(
        raxml_leg,
        prior_gamma=0.1,
        min_alt_logl_gain=2.0,
        independent_segments=False,
        temp_dir=str(tmp_path),
    )
    builder_leg = ARGBuilder(
        rec_leg,
        raxml_leg,
        max_sample_size=4,
        independent_segments=False,
        temp_dir=str(tmp_path),
    )
    _tr_leg, src_leg, _lk_leg, _rs_leg = builder_leg._get_or_build_trellis_bundle(
        [str(f0), str(f1)], [str(s0), str(s1)], t_a, reuse_trellis=False, boundary_mode=False
    )
    assert "Previous" not in src_leg[0]
    assert "Previous" in src_leg[1]
    assert "ML" in src_leg[0] and "ML" in src_leg[1]
    assert any("temp_concat_seqs.fasta" in p for p in seen_concat_files)


# ---------------------------------------------------------------------------
# 5. Symmetric _get_rSPR_array & end-to-end order-invariant boundary_mode selection/EM
# ---------------------------------------------------------------------------


def test_symmetric_spr_dist_and_recombination_rspr_array_separation(tmp_path):
    ns = dendropy.TaxonNamespace(list("ABCDEFGH"))
    t1 = _tree(
        "((((A:0.1,B:0.1):0.1,C:0.2):0.1,(D:0.1,E:0.1):0.2):0.1,((F:0.1,G:0.1):0.1,H:0.2):0.2);",
        ns,
    )
    t2 = _tree(
        "((((A:0.1,F:0.1):0.1,D:0.2):0.1,(B:0.1,G:0.1):0.2):0.1,((C:0.1,E:0.1):0.1,H:0.2):0.2);",
        ns,
    )
    t3 = _tree(
        "((((A:0.1,H:0.1):0.1,E:0.2):0.1,(C:0.1,F:0.1):0.2):0.1,((B:0.1,D:0.1):0.1,G:0.2):0.2);",
        ns,
    )

    # 1. _symmetric_spr_dist returns exact min(d(i, j), d(j, i)) and caches by unordered key.
    cache = {}
    trees = [t1, t2, t3]
    for i in range(3):
        for j in range(3):
            d_ij = ARGBuilderMod._symmetric_spr_dist(trees[i], trees[j], topo_cache=cache)
            d_ji = ARGBuilderMod._symmetric_spr_dist(trees[j], trees[i], topo_cache=cache)
            assert d_ij == d_ji
            if i == j:
                assert d_ij == 0.0
            else:
                expected = float(
                    min(MAF.get_spr_dist(trees[i], trees[j]), MAF.get_spr_dist(trees[j], trees[i]))
                )
                assert d_ij == expected
    assert len(cache) == 3  # exactly C(3, 2) unordered topology pairs

    # 2. _get_rSPR_array preserves exact legacy 1-directional MAF.get_spr_dist(tree_i, tree_j)
    #    for recombination mode (boundary_mode=False) and keeps _ORIG_GET_RSPR_ARRAY intact.
    arr = ARGBuilderMod._get_rSPR_array([[t1, t2, t3], [t1, t2, t3]])
    mat = arr[1]
    for i in range(3):
        for j in range(3):
            expected_1dir = 0.0 if i == j else float(MAF.get_spr_dist(trees[i], trees[j]))
            assert mat[i, j] == expected_1dir
    assert _ORIG_GET_RSPR_ARRAY is ARGBuilderMod._get_rSPR_array

    # 3. _get_or_build_trellis_bundle skips eager _get_rSPR_array when boundary_mode=True (unpatched),
    #    while still populating rSPR_array when boundary_mode=False.
    ns4 = dendropy.TaxonNamespace(list("ABCD"))
    tr_a = _tree("((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);", ns4)
    tr_b = _tree("((A:0.1,C:0.1):0.1,(B:0.1,D:0.1):0.1);", ns4)
    f0, f1 = tmp_path / "s0.tre", tmp_path / "s1.tre"
    s0, s1 = tmp_path / "s0.fa", tmp_path / "s1.fa"
    tr_a.write(path=str(f0), schema="newick", suppress_rooting=True)
    tr_b.write(path=str(f1), schema="newick", suppress_rooting=True)
    s0.write_text("".join(f">{tx}\nAAAA\n" for tx in "ABCD"))
    s1.write_text("".join(f">{tx}\nTTTT\n" for tx in "ABCD"))

    class _MinRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, ts, _sf, **_kw):
            return [np.full(4, -1.0) for _ in ts]

        def get_tree_likelihoods_batch(self, ts, _sf, **_kw):
            return [-4.0 for _ in ts]

    raxml = _MinRAxML()
    rec = Reconciler(raxml, temp_dir=str(tmp_path))
    argb = ARGBuilder(rec, raxml, max_sample_size=4, temp_dir=str(tmp_path))
    _, _, _, rspr_bnd = argb._get_or_build_trellis_bundle(
        [str(f0), str(f1)], [str(s0), str(s1)], tr_a, reuse_trellis=False, boundary_mode=True
    )
    assert rspr_bnd is None
    _, _, _, rspr_rec = argb._get_or_build_trellis_bundle(
        [str(f0), str(f1)], [str(s0), str(s1)], tr_a, reuse_trellis=False, boundary_mode=False
    )
    assert rspr_rec is not None and rspr_rec[1].shape[0] > 0


def test_select_boundary_tree_path_k1_k2_viterbi_parity_and_nan_safety():
    """Verify _select_boundary_tree_path handles K=1, K=2 exact 1D-Viterbi match, and NaN/Inf logL."""
    from Espalier.Viterbi import viterbi

    Segment = namedtuple("Segment", "start end length")
    ns = dendropy.TaxonNamespace(list("ABCD"))
    t_a = _tree("((A:1.0,B:1.0):1.0,(C:1.0,D:1.0):1.0);", ns)
    t_b = _tree("((A:1.0,C:1.0):1.0,(B:1.0,D:1.0):1.0);", ns)
    t_c = _tree("((A:1.0,D:1.0):1.0,(B:1.0,C:1.0):1.0);", ns)

    builder = ARGBuilder(reconciler=None, raxml=None, max_sample_size=4)

    # 1. K = 1 picks highest finite likelihood (ignoring NaN).
    path_k1, opt_k1 = builder._select_boundary_tree_path(
        [[t_a, t_b]], [[float("nan"), -12.0]], rec_rate=0.1
    )
    assert opt_k1 == [1]
    assert _rooted_topology_key(path_k1[0]) == _rooted_topology_key(t_b)

    # 2. K = 2 matches 1D Viterbi exactly on finite likelihoods.
    trellis_k2 = [[t_a, t_b, t_c], [t_a, t_b, t_c]]
    likes_k2 = [[-10.0, -11.2, -15.0], [-11.5, -10.0, -14.0]]
    builder.segments = [Segment(0, 100, 100), Segment(100, 200, 100)]
    rspr_k2 = ARGBuilderMod._get_rSPR_array(trellis_k2)
    trans_log = builder._get_recomb_trans_probs(
        trellis_k2, rec_rate=0.05, rSPR_array=rspr_k2, boundary_mode=True, return_log=True
    )
    _vit_path, vit_opt = viterbi(trellis_k2, trans_log, likes_k2, log_trans=True)
    _sym_path, sym_opt = builder._select_boundary_tree_path(trellis_k2, likes_k2, rec_rate=0.05)
    assert sym_opt == list(vit_opt)

    # 3. NaN / +inf / -inf candidates NEVER beat valid finite candidates (K=2 and K=3).
    _, opt_nan_k2 = builder._select_boundary_tree_path(
        [[t_a, t_b], [t_a, t_b]],
        [[float("nan"), -10.0], [float("inf"), -10.0]],
        rec_rate=0.1,
    )
    assert opt_nan_k2 == [1, 1]

    _, opt_nan_k3 = builder._select_boundary_tree_path(
        [[t_a, t_b], [t_a, t_b], [t_a, t_b]],
        [[float("nan"), -10.0], [-10.0, float("nan")], [float("-inf"), -10.0]],
        rec_rate=0.1,
    )
    assert opt_nan_k3 == [1, 0, 1]


def test_instance_level_trans_probs_monkeypatch_works_for_reconstruct_and_em(tmp_path):
    """Instance-level 2-arg _get_recomb_trans_probs stubs must not crash with TypeError."""
    from types import SimpleNamespace

    ns = dendropy.TaxonNamespace(list("ABCD"))
    t_a = _tree("((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);", ns)
    t_b = _tree("((A:0.1,C:0.1):0.1,(B:0.1,D:0.1):0.1);", ns)
    f0, f1 = tmp_path / "m0.tre", tmp_path / "m1.tre"
    s0, s1 = tmp_path / "m0.fa", tmp_path / "m1.fa"
    t_a.write(path=str(f0), schema="newick", suppress_rooting=True)
    t_b.write(path=str(f1), schema="newick", suppress_rooting=True)
    s0.write_text("".join(f">{tx}\nAAAA\n" for tx in "ABCD"))
    s1.write_text("".join(f">{tx}\nTTTT\n" for tx in "ABCD"))

    class _StubRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, ts, _sf, **_kw):
            return [np.full(4, -1.0) for _ in ts]

        def get_tree_likelihoods_batch(self, ts, _sf, **_kw):
            return [-4.0 for _ in ts]

    raxml = _StubRAxML()
    rec = Reconciler(raxml, temp_dir=str(tmp_path))
    builder = ARGBuilder(rec, raxml, max_sample_size=4, temp_dir=str(tmp_path))

    stub_calls = []

    def _two_arg_trans_stub(tree_trellis, rec_rate):
        stub_calls.append(rec_rate)
        out = [None]
        for loc in range(1, len(tree_trellis)):
            out.append(np.full((len(tree_trellis[loc - 1]), len(tree_trellis[loc])), 0.5))
        return out

    # Patch directly on the INSTANCE (not the class).
    builder._get_recomb_trans_probs = _two_arg_trans_stub

    path = builder.reconstruct_ARG([str(f0), str(f1)], [str(s0), str(s1)], t_a, 0.1, boundary_mode=True)
    assert len(path) == 2
    assert len(stub_calls) == 1

    class _FakeModel:
        rec_rate = 0.1
        genome_length = 8
        rate_model_name = "boundary_hotspot"
        rate_units = "per_boundary_per_substitution_site"
        rate_display_units = "per boundary per sub/site"
        bounds = (0.0, 1.0)
        last_opt_result = None

        def opt_MLE(self, _ts):
            self.last_rate_estimate_status = "interior"
            return 0.2

    fake_ts = SimpleNamespace(
        tables=SimpleNamespace(nodes=SimpleNamespace(flags=np.array([], dtype=np.int64)))
    )
    ts, est_rate, _n_ev = builder.run_EM(
        [str(f0), str(f1)],
        [str(s0), str(s1)],
        t_a,
        _FakeModel(),
        iters=1,
        ts_converter=lambda _tp, _iv: fake_ts,
    )
    assert ts is fake_ts
    assert est_rate == pytest.approx(0.2)
    assert len(stub_calls) == 2


def test_boundary_mode_selection_and_em_are_bit_for_bit_segment_order_invariant(tmp_path):
    """End-to-end reconstruct_ARG + multi-iter run_EM in boundary_mode=True must be 100% order-invariant."""
    from Espalier.ReassortmentEvents import cluster_reassortment_events
    from Espalier.SCARLikelihood import BoundarySCAR

    ns = dendropy.TaxonNamespace(list("ABCDEF"))
    # Four distinct dated trees with shared non-adjacent clade topologies (seg1 & seg3 share t_reassort).
    t_ref = _tree(
        "(((A:1.0,B:1.0):1.5,C:2.5):1.5,(D:2.0,(E:1.0,F:1.0):1.0):2.0);", ns
    )
    t_reassort = _tree(
        "(((A:1.0,D:1.0):1.2,C:2.2):1.8,(B:2.2,(E:1.0,F:1.0):1.2):1.8);", ns
    )
    t_other = _tree(
        "(((A:1.0,B:1.0):1.4,E:2.4):1.6,(D:2.0,(C:1.0,F:1.0):1.0):2.0);", ns
    )
    k_ref = _rooted_topology_key(t_ref)
    k_reassort = _rooted_topology_key(t_reassort)
    k_other = _rooted_topology_key(t_other)
    assert len({k_ref, k_reassort, k_other}) == 3

    seg_trees_map = {
        "seg0": t_ref,
        "seg1": t_reassort,
        "seg2": t_other,
        "seg3": t_reassort,
    }
    seg_seq_content = {
        "seg0": "AAAA" * 10,
        "seg1": "CCCC" * 12,
        "seg2": "GGGG" * 8,
        "seg3": "TTTT" * 15,
    }
    seg_tree_files = {}
    seg_seq_files = {}
    for name, tr in seg_trees_map.items():
        tf = tmp_path / f"{name}.tre"
        tr.write(path=str(tf), schema="newick", suppress_rooting=True)
        seg_tree_files[name] = str(tf)
        sf = tmp_path / f"{name}.fa"
        sf.write_text("".join(f">{tx}\n{seg_seq_content[name]}\n" for tx in "ABCDEF"))
        seg_seq_files[name] = str(sf)

    # Strong per-segment phylogenetic likelihoods so multiple distinct topologies
    # persist across all 3 EM iterations, exercising non-trivial multi-event EM updates.
    seg_topo_scores = {
        "seg0": {k_ref: -10.0, k_reassort: -40.0, k_other: -45.0},
        "seg1": {k_ref: -42.0, k_reassort: -10.5, k_other: -48.0},
        "seg2": {k_ref: -41.0, k_reassort: -43.0, k_other: -11.0},
        "seg3": {k_ref: -42.0, k_reassort: -10.2, k_other: -48.0},
    }

    def _seg_name_from_seq(seq_file):
        first = str(next(SeqIO.parse(seq_file, "fasta")).seq)
        for name, seq in seg_seq_content.items():
            if first == seq:
                return name
        raise AssertionError(f"Unknown seq file: {seq_file}")

    class _DetRAxML:
        model = "GTR"
        precision = 6

        def get_site_likelihoods_batch(self, trees, seq_file, **_kw):
            name = _seg_name_from_seq(seq_file)
            n_sites = len(seg_seq_content[name])
            return [
                np.full(n_sites, seg_topo_scores[name].get(_rooted_topology_key(tr), -30.0) / n_sites)
                for tr in trees
            ]

        def get_tree_likelihoods_batch(self, trees, seq_file, **_kw):
            name = _seg_name_from_seq(seq_file)
            return [
                seg_topo_scores[name].get(_rooted_topology_key(tr), -30.0)
                for tr in trees
            ]

    class _DetReconciler:
        beam_mode = "pareto"
        prior_gamma = 0.05
        lower_bound_ratio = 0.1
        beam_width = 16
        min_alt_logl_gain = 0.0
        max_search_nodes = 1000
        canonicalize = True
        deduplicate = True
        tree_units = "dated"
        clock_rate = None
        independent_segments = True

        def __call__(self, ref_t, local_t, maf, seq_file, start, end):
            name = _seg_name_from_seq(seq_file)
            k_loc = _rooted_topology_key(local_t)
            return [
                ReconciledTree(
                    tree=TreeOps.clone_tree(local_t),
                    like=seg_topo_scores[name][k_loc],
                    source="Reconciled",
                    alt_steps=0 if k_loc == k_ref else max(1, len(maf) - 1),
                )
            ]

    def _run_pipeline(order):
        rec = _DetReconciler()
        raxml = _DetRAxML()
        builder = ARGBuilder(
            rec,
            raxml,
            max_sample_size=6,
            independent_segments=True,
            tree_units="dated",
            seed=12345,
            temp_dir=str(tmp_path),
        )
        t_files = [seg_tree_files[n] for n in order]
        s_files = [seg_seq_files[n] for n in order]

        basic_path = builder.reconstruct_ARG(
            t_files, s_files, TreeOps.clone_tree(t_ref), rec_rate=0.1, boundary_mode=True
        )
        basic_by_name = {n: _rooted_topology_key(tr) for n, tr in zip(order, basic_path)}

        seg_lens = [len(seg_seq_content[n]) for n in order]
        boundaries = list(np.cumsum(seg_lens)[:-1])
        bscar = BoundarySCAR(
            rec_rate=0.1,
            M=[[0]],
            Ne=1.0,
            genome_length=int(sum(seg_lens)),
            boundary_positions=boundaries,
            bounds=(0.0, 5.0),
        )
        ts, rate_est, _n_recomb, _rec_path, diag = builder.run_EM(
            t_files,
            s_files,
            TreeOps.clone_tree(t_ref),
            bscar,
            iters=3,
            return_tree_path=True,
            return_diagnostics=True,
        )
        assert ts is not None
        assert diag["estimate_source"] == "segment_set_moment"
        clean_by_name = {
            n: (_rooted_topology_key(tr), round(float(tr.length()), 12))
            for n, tr in zip(order, builder.last_clean_tree_path)
        }
        clust = cluster_reassortment_events(builder.last_clean_tree_path, segment_names=order)
        genome_exp = BoundarySCAR.compute_genome_exposure_from_trees(builder.last_clean_tree_path)
        return {
            "basic": basic_by_name,
            "clean": clean_by_name,
            "rate_est": rate_est,
            "ss_count": clust["segment_set_event_count"],
            "genome_exp": genome_exp,
        }

    res_fwd = _run_pipeline(["seg0", "seg1", "seg2", "seg3"])
    res_rev = _run_pipeline(["seg3", "seg2", "seg1", "seg0"])
    res_perm = _run_pipeline(["seg2", "seg0", "seg3", "seg1"])

    assert res_fwd == res_rev == res_perm
    assert res_fwd["ss_count"] >= 1
    assert res_fwd["rate_est"] > 0.0
