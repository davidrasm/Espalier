"""Unit tests for core algorithm fixes across ARGBuilder, Viterbi, TreeOps, MAF, and Utils."""

from concurrent.futures import ThreadPoolExecutor
import math
import random
import warnings

import dendropy
from dendropy.simulate import treesim
import numpy as np
import pytest

from Espalier import Dendro2TSConverter, MAF, ModernDendro2TSConverter, TreeOps, Utils
from Espalier.ARGBuilder import (
    ARGBuilder,
    _jitter_coal_times,
    add_path_rec_nodes,
    find_recombinant_edge,
)
from Espalier.Reconciler import ReconciledTree, Reconciler, reconcile_linked_heights
from Espalier.TreeTime import calc_consistent_node_ages
from Espalier.Viterbi import _norm_log_probs, forward_back


def _tree(newick, namespace=None, rooting="force-rooted"):
    ns = namespace if namespace is not None else dendropy.TaxonNamespace()
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting=rooting,
        taxon_namespace=ns,
        preserve_underscores=True,
    )


def _naive_find_recombinant_edge(tree, subtree_taxa, recomb_time=None, tree_units="substitutions"):
    """Reference O(N^2) implementation using leaf_iter() for parity checks."""
    calc_consistent_node_ages(tree, tree_units=tree_units)
    candidates = []
    for order_idx, edge in enumerate(tree.postorder_edge_iter()):
        if edge.head_node is None:
            continue
        edge_taxa = {lf.taxon.label for lf in edge.head_node.leaf_iter()}
        if not subtree_taxa.issubset(edge_taxa):
            continue
        parent_node = edge.tail_node
        child_node = edge.head_node
        child_time = float(child_node.age)
        if parent_node is None:
            parent_time = child_time + float(edge.length or 0.0)
        else:
            parent_time = float(parent_node.age)
        extra_taxa = len(edge_taxa) - len(subtree_taxa)
        if recomb_time is None:
            candidates.append((order_idx, extra_taxa, edge, parent_time, child_time))
        else:
            time_violation = 0.0
            if recomb_time > parent_time:
                time_violation = recomb_time - parent_time
            elif recomb_time < child_time:
                time_violation = child_time - recomb_time
            edge_span = max(parent_time - child_time, 0.0)
            candidates.append(
                (time_violation, extra_taxa, edge_span, order_idx, edge, parent_time, child_time)
            )
    if not candidates:
        raise ValueError("Could not find attachment edge for recombinant subtree")
    if recomb_time is None:
        _, _, attachment_edge, parent_time, child_time = candidates[0]
    else:
        _, _, _, _, attachment_edge, parent_time, child_time = min(candidates)
    return attachment_edge, parent_time, child_time


# ---------------------------------------------------------------------------
# 1. Trellis cache key sensitivity
# ---------------------------------------------------------------------------


def test_trellis_cache_key_sensitive_to_beam_mode_gain_clock_rate_and_raxml(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)

    class _DummyRAxML:
        model = "GTR"
        precision = 6

    raxml = _DummyRAxML()
    rec = Reconciler(
        raxml,
        beam_mode="likelihood",
        min_alt_logl_gain=0.0,
        clock_rate=None,
        temp_dir=str(tmp_path),
    )
    builder = ARGBuilder(rec, raxml, max_sample_size=4, temp_dir=str(tmp_path))

    trees = [str(tmp_path / "t0.tre"), str(tmp_path / "t1.tre")]
    seqs = [str(tmp_path / "s0.fa"), str(tmp_path / "s1.fa")]

    base_key = builder._trellis_cache_key(trees, seqs, ref)
    assert builder._trellis_cache_key(trees, seqs, ref) == base_key

    rec.beam_mode = "pareto"
    assert builder._trellis_cache_key(trees, seqs, ref) != base_key
    rec.beam_mode = "likelihood"

    rec.min_alt_logl_gain = 2.0
    assert builder._trellis_cache_key(trees, seqs, ref) != base_key
    rec.min_alt_logl_gain = 0.0

    builder.clock_rate = 1e-3
    assert builder._trellis_cache_key(trees, seqs, ref) != base_key
    builder.clock_rate = 2e-3
    k_clock2 = builder._trellis_cache_key(trees, seqs, ref)
    builder.clock_rate = 1e-3
    assert k_clock2 != builder._trellis_cache_key(trees, seqs, ref)
    builder.clock_rate = None

    rec.clock_rate = 5e-4
    assert builder._trellis_cache_key(trees, seqs, ref) != base_key
    rec.clock_rate = None

    raxml.model = "JC"
    assert builder._trellis_cache_key(trees, seqs, ref) != base_key
    raxml.model = "GTR"

    assert builder._trellis_cache_key(trees, seqs, ref) == base_key


def test_trellis_cache_rebuilds_when_reconciler_or_clock_rate_changes(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)
    alt = _tree("((A:0.1,C:0.1):0.2,(B:0.1,D:0.1):0.2);", ns)

    t0_path = tmp_path / "seg0.tre"
    t1_path = tmp_path / "seg1.tre"
    ref.write(path=str(t0_path), schema="newick", suppress_rooting=True)
    alt.write(path=str(t1_path), schema="newick", suppress_rooting=True)

    s0_path = tmp_path / "seg0.fa"
    s1_path = tmp_path / "seg1.fa"
    fasta = ">A\nAAAA\n>B\nAAAA\n>C\nTTTT\n>D\nTTTT\n"
    s0_path.write_text(fasta)
    s1_path.write_text(fasta)

    class _CountingRAxML:
        model = "GTR"
        precision = 6

        def __init__(self):
            self.tree_like_calls = 0

        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.full(8, -1.0) for _ in trees]

        def get_tree_likelihoods_batch(self, trees, _seq, **_kw):
            self.tree_like_calls += 1
            return [-10.0 for _ in trees]

    raxml = _CountingRAxML()
    rec = Reconciler(raxml, beam_mode="likelihood", min_alt_logl_gain=0.0, temp_dir=str(tmp_path))
    builder = ARGBuilder(rec, raxml, max_sample_size=4, temp_dir=str(tmp_path))

    # First call builds trellis (2 segments -> 2 calls to get_tree_likelihoods_batch)
    builder._get_or_build_trellis_bundle([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)
    assert raxml.tree_like_calls == 2

    # Second identical call hits cache
    builder._get_or_build_trellis_bundle([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)
    assert raxml.tree_like_calls == 2

    # Changing beam_mode invalidates cache
    rec.beam_mode = "pareto"
    builder._get_or_build_trellis_bundle([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)
    assert raxml.tree_like_calls == 4

    # Changing min_alt_logl_gain invalidates cache
    rec.min_alt_logl_gain = 1.5
    builder._get_or_build_trellis_bundle([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)
    assert raxml.tree_like_calls == 6

    # Changing clock_rate invalidates cache
    builder.clock_rate = 1e-4
    builder._get_or_build_trellis_bundle([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)
    assert raxml.tree_like_calls == 8


# ---------------------------------------------------------------------------
# 2. Pareto beam Previous trees alt_steps handling
# ---------------------------------------------------------------------------


def test_pareto_beam_previous_trees_preserve_true_alt_steps_and_do_not_dominate_zero_spr(tmp_path):
    ns = dendropy.TaxonNamespace(list("ABCDEF"))
    ref = _tree("(((A:0.1,B:0.1):0.1,C:0.2):0.1,(D:0.1,(E:0.1,F:0.1):0.1):0.1);", ns)
    # 2-SPR discordant tree for segment 0 ML tree
    alt_seg0 = _tree("(((A:0.1,D:0.1):0.1,F:0.2):0.1,(C:0.1,(E:0.1,B:0.1):0.1):0.1);", ns)
    # 1-SPR tree for segment 1
    alt_seg1_k1 = _tree("(((A:0.1,B:0.1):0.1,D:0.2):0.1,(C:0.1,(E:0.1,F:0.1):0.1):0.1);", ns)
    alt_seg1_k2 = _tree("(((A:0.1,E:0.1):0.1,D:0.2):0.1,(C:0.1,(B:0.1,F:0.1):0.1):0.1);", ns)
    assert MAF.get_spr_dist(ref, alt_seg0) >= 2

    t0_path = tmp_path / "seg0.tre"
    t1_path = tmp_path / "seg1.tre"
    alt_seg0.write(path=str(t0_path), schema="newick", suppress_rooting=True)
    alt_seg1_k2.write(path=str(t1_path), schema="newick", suppress_rooting=True)

    s0_path = tmp_path / "seg0.fa"
    s1_path = tmp_path / "seg1.fa"
    fasta = "".join(f">{t}\nACGT\n" for t in "ABCDEF")
    s0_path.write_text(fasta)
    s1_path.write_text(fasta)

    class _StubReconciler:
        beam_mode = "pareto"
        prior_gamma = 0.0
        lower_bound_ratio = 0.1
        beam_width = 16
        min_alt_logl_gain = 0.0
        max_search_nodes = 1000
        canonicalize = True
        deduplicate = True
        tree_units = "substitutions"
        clock_rate = None

        def __init__(self):
            self.call_idx = 0

        def __call__(self, ref_t, local_t, maf, seq_file, start, end):
            self.call_idx += 1
            if self.call_idx == 1:
                # Segment 0: only discordant high-alt_steps tree returned
                return [
                    ReconciledTree(
                        tree=alt_seg0.clone(depth=2),
                        like=-50.0,
                        source="Reconciled",
                        alt_steps=3,
                    )
                ]
            # Segment 1: true k=0 (ref), k=1, k=2 reconciled trees
            return [
                ReconciledTree(tree=ref.clone(depth=2), like=-100.0, source="Reconciled", alt_steps=0),
                ReconciledTree(tree=alt_seg1_k1.clone(depth=2), like=-90.0, source="Reconciled", alt_steps=1),
                ReconciledTree(tree=alt_seg1_k2.clone(depth=2), like=-89.0, source="Reconciled", alt_steps=2),
            ]

    class _HighPrevRAxML:
        # Give carried-over Previous trees from segment 0 a high likelihood (-70.0) on segment 1.
        # Previously, defaulting Previous trees to alt_steps=0 let them dominate and evict the true
        # k=0 (-100) and k=1 (-90) reconciled trees under select_pareto_beam!
        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.full(8, -70.0 / 8.0) for _ in trees]

    builder = ARGBuilder(_StubReconciler(), _HighPrevRAxML(), max_sample_size=3, temp_dir=str(tmp_path))
    builder._get_genome_segments([str(s0_path), str(s1_path)])
    trellis, sources = builder._build_trellis([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)

    # Segment 1 trellis (excluding appended ML tree at index -1) must retain the true 0-SPR ref tree!
    seg1_kept = list(trellis[1])[:-1]
    seg1_sources = sources[1][:-1]
    assert len(seg1_kept) == 3
    zero_spr_kept = [
        tr for tr, src in zip(seg1_kept, seg1_sources)
        if src == "Reconciled" and MAF.get_spr_dist(ref, tr) == 0
    ]
    assert len(zero_spr_kept) == 1, (
        f"True 0-SPR reconciled tree was evicted by Previous trees; sources={seg1_sources}"
    )
    assert "Previous" in seg1_sources


def test_pareto_beam_previous_tree_missing_alt_steps_falls_back_to_spr_dist(tmp_path):
    ns = dendropy.TaxonNamespace(list("ABCDEF"))
    ref = _tree("(((A:0.1,B:0.1):0.1,C:0.2):0.1,(D:0.1,(E:0.1,F:0.1):0.1):0.1);", ns)
    alt_seg0 = _tree("(((A:0.1,D:0.1):0.1,F:0.2):0.1,(C:0.1,(E:0.1,B:0.1):0.1):0.1);", ns)
    alt_seg1_k1 = _tree("(((A:0.1,B:0.1):0.1,D:0.2):0.1,(C:0.1,(E:0.1,F:0.1):0.1):0.1);", ns)
    assert MAF.get_spr_dist(ref, alt_seg0) >= 2

    t0_path = tmp_path / "seg0.tre"
    t1_path = tmp_path / "seg1.tre"
    alt_seg0.write(path=str(t0_path), schema="newick", suppress_rooting=True)
    alt_seg1_k1.write(path=str(t1_path), schema="newick", suppress_rooting=True)

    s0_path = tmp_path / "seg0.fa"
    s1_path = tmp_path / "seg1.fa"
    fasta = "".join(f">{t}\nACGT\n" for t in "ABCDEF")
    s0_path.write_text(fasta)
    s1_path.write_text(fasta)

    class _MissingAltStepsReconciler:
        beam_mode = "pareto"
        prior_gamma = 0.0

        def __init__(self):
            self.call_idx = 0

        def __call__(self, ref_t, local_t, maf, seq_file, start, end):
            self.call_idx += 1
            if self.call_idx == 1:
                # Deliberately omit alt_steps (defaults to 0) on a discordant tree
                return [ReconciledTree(tree=alt_seg0.clone(depth=2), like=-50.0, source="Reconciled")]
            return [
                ReconciledTree(tree=ref.clone(depth=2), like=-100.0, source="Reconciled", alt_steps=0),
                ReconciledTree(tree=alt_seg1_k1.clone(depth=2), like=-90.0, source="Reconciled", alt_steps=1),
            ]

    class _HighPrevRAxML:
        def get_site_likelihoods_batch(self, trees, _seq, **_kw):
            return [np.full(8, -60.0 / 8.0) for _ in trees]

    builder = ARGBuilder(
        _MissingAltStepsReconciler(), _HighPrevRAxML(), max_sample_size=2, temp_dir=str(tmp_path)
    )
    builder._get_genome_segments([str(s0_path), str(s1_path)])
    trellis, sources = builder._build_trellis([str(t0_path), str(t1_path)], [str(s0_path), str(s1_path)], ref)

    seg1_kept = list(trellis[1])[:-1]
    assert any(MAF.get_spr_dist(ref, tr) == 0 for tr in seg1_kept)


# ---------------------------------------------------------------------------
# 3. Viterbi._norm_log_probs and forward_back numerical stability
# ---------------------------------------------------------------------------


def test_norm_log_probs_large_spread_and_all_neginf():
    # Previously subtracting np.min caused exp(2000) -> inf/inf = NaN.
    probs = _norm_log_probs([-5000.0, -3000.0, -2999.0])
    assert np.all(np.isfinite(probs))
    assert probs.sum() == pytest.approx(1.0, abs=1e-12)
    expected_hi = math.e / (1.0 + math.e)
    assert probs[0] == 0.0
    assert probs[1] == pytest.approx(1.0 - expected_hi, rel=1e-12)
    assert probs[2] == pytest.approx(expected_hi, rel=1e-12)

    uniform = _norm_log_probs([-np.inf, -np.inf, -np.inf])
    assert np.all(np.isfinite(uniform))
    assert np.allclose(uniform, [1.0 / 3.0] * 3)


def test_forward_back_no_nan_with_large_logl_spread_and_zero_transitions():
    trellis = [["s0_a", "s0_b", "s0_c"], ["s1_a", "s1_b", "s1_c"], ["s2_a", "s2_b", "s2_c"]]
    # Spread > 1500 logL units at every segment
    like_array = [
        [-4000.0, -2200.0, -2199.5],
        [-3800.0, -2000.0, -3900.0],
        [-5000.0, -5100.0, -3200.0],
    ]
    trans_probs = [
        None,
        np.array(
            [
                [0.9, 0.05, 0.05],
                [1e-300, 0.9, 0.1],
                [1e-300, 1e-200, 0.99],
            ]
        ),
        np.array(
            [
                [0.8, 0.1, 0.1],
                [1e-300, 1e-300, 0.99],
                [0.1, 0.1, 0.8],
            ]
        ),
    ]
    path = forward_back(trellis, trans_probs, like_array, rng=np.random.default_rng(7))
    assert len(path) == 3
    assert path == ["s0_b", "s1_b", "s2_c"] or path == ["s0_c", "s1_b", "s2_c"]

    # Zero-sum forward and backward transitions must fall back cleanly without NaN
    zero_trans = [
        None,
        np.zeros((3, 3), dtype=float),
        np.zeros((3, 3), dtype=float),
    ]
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        path_zero = forward_back(trellis, zero_trans, like_array, rng=np.random.default_rng(11))
    assert len(path_zero) == 3
    assert path_zero[0] in trellis[0]
    assert path_zero[1] in trellis[1]
    assert path_zero[2] in trellis[2]


# ---------------------------------------------------------------------------
# 4. Temp-file races in TreeOps.deep_root_pair and ARGBuilder
# ---------------------------------------------------------------------------


def test_deep_root_pair_is_purely_in_memory_and_preserves_topology_and_underscores(
    tmp_path, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    ns1 = dendropy.TaxonNamespace(["tax_a", "tax_b", "tax_c", "tax_d"])
    ns2 = dendropy.TaxonNamespace(["tax_d", "tax_c", "tax_b", "tax_a"])
    ref = _tree("((tax_a:0.2,tax_b:0.3):0.4,(tax_c:0.1,tax_d:0.5):0.6);", ns1)
    alt = _tree("((tax_a:0.2,tax_c:0.1):0.5,(tax_b:0.3,tax_d:0.5):0.4);", ns2)

    ref_dr, alt_dr = TreeOps.deep_root_pair(ref, alt)

    # Zero files created on disk
    assert list(tmp_path.iterdir()) == []
    # Shared taxon namespace with dummy outgroup and preserved underscores
    assert ref_dr.taxon_namespace is alt_dr.taxon_namespace
    labels = set(ref_dr.taxon_namespace.labels())
    assert labels == {"tax_a", "tax_b", "tax_c", "tax_d", "dummy"}
    assert ref_dr.is_rooted and alt_dr.is_rooted
    # Compatible with get_maf_3approx(deep_root=True)
    maf3 = MAF.get_maf_3approx(
        _tree("((tax_a:0.2,tax_b:0.3):0.4,(tax_c:0.1,tax_d:0.5):0.6);"),
        _tree("((tax_a:0.2,tax_c:0.1):0.5,(tax_b:0.3,tax_d:0.5):0.4);"),
        deep_root=True,
    )
    assert len(maf3) >= 2
    assert list(tmp_path.iterdir()) == []


def test_argbuilder_temp_files_isolated_and_cleaned_up_under_concurrency(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);", ns)
    alt = _tree("((A:0.1,C:0.1):0.2,(B:0.1,D:0.1):0.2);", ns)

    t0 = tmp_path / "t0.tre"
    t1 = tmp_path / "t1.tre"
    ref.write(path=str(t0), schema="newick", suppress_rooting=True)
    alt.write(path=str(t1), schema="newick", suppress_rooting=True)
    s0 = tmp_path / "s0.fa"
    s1 = tmp_path / "s1.fa"
    fasta = ">A\nAAAA\n>B\nAAAA\n>C\nTTTT\n>D\nTTTT\n"
    s0.write_text(fasta)
    s1.write_text(fasta)

    shared_temp = tmp_path / "shared_temp"
    shared_temp.mkdir()

    class _NonBatchRAxML:
        # Deliberately lacks *_batch methods to exercise per-tree temp-file code paths
        def get_site_likelihoods(self, tree_file, seq_file):
            assert not tree_file.endswith(str(shared_temp / "temp_ref.tre"))
            assert not seq_file.endswith(str(shared_temp / "temp_concat_seqs.fasta"))
            return np.full(8, -1.0)

        def get_tree_likelihood(self, tree_file, seq_file):
            assert not tree_file.endswith(str(shared_temp / "temp_ref.tre"))
            return -8.0

    class _StubRec:
        beam_mode = "likelihood"
        prior_gamma = 0.0

        def __call__(self, ref_t, local_t, maf, seq_file, start, end):
            assert not seq_file.endswith(str(shared_temp / "temp_concat_seqs.fasta"))
            return [ReconciledTree(tree=ref_t.clone(depth=2), like=-8.0, source="Reconciled", alt_steps=0)]

    def _run_once():
        b = ARGBuilder(_StubRec(), _NonBatchRAxML(), max_sample_size=3, temp_dir=str(shared_temp))
        trellis, sources, likes, _rspr = b._get_or_build_trellis_bundle(
            [str(t0), str(t1)], [str(s0), str(s1)], ref.clone(depth=2), reuse_trellis=False
        )
        return len(trellis), len(likes)

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda _: _run_once(), range(8)))

    assert all(r == (2, 2) for r in results)
    # All temporary per-call directories must be cleaned up cleanly
    assert list(shared_temp.iterdir()) == []


# ---------------------------------------------------------------------------
# 5 & 6. MAF fast 4-cut parity, concordance, sibling invariance, non-mutating get_spr_dist
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("n_taxa,n_trials", [(12, 8), (30, 4), (60, 2), (100, 1)])
def test_maf_4cut_exact_bit_for_bit_parity_and_concordance(n_taxa, n_trials):
    rng = random.Random(1000 + n_taxa)
    for _ in range(n_trials):
        ns = dendropy.TaxonNamespace([f"tx_{i}" for i in range(n_taxa)])
        t1 = treesim.birth_death_tree(
            birth_rate=1.0, death_rate=0.2, num_extant_tips=n_taxa, taxon_namespace=ns, rng=rng
        )
        t2 = treesim.birth_death_tree(
            birth_rate=1.0, death_rate=0.2, num_extant_tips=n_taxa, taxon_namespace=ns, rng=rng
        )
        t1.is_rooted = True
        t2.is_rooted = True

        fast_maf = MAF.get_maf_4cut(t1, t2)

        ref_fb, alt_fb = MAF._harmonize_working_trees(t1, t2)
        ref_fb.encode_bipartitions()
        alt_fb.encode_bipartitions()
        slow_maf = MAF._get_maf_4cut_fallback(ref_fb, alt_fb)

        fast_newicks = [tr.as_string(schema="newick", suppress_annotations=True) for tr in fast_maf]
        slow_newicks = [tr.as_string(schema="newick", suppress_annotations=True) for tr in slow_maf]
        assert fast_newicks == slow_newicks

        # Invariant (a): every component must strictly agree in rooted topology (invalid_components == 0)
        invalid_components = 0
        for comp in fast_maf:
            taxa = [lf.taxon.label for lf in comp.leaf_node_iter()]
            if len(taxa) <= 2:
                continue
            sub1 = t1.extract_tree_with_taxa_labels(taxa)
            sub2 = t2.extract_tree_with_taxa_labels(taxa)
            sub1.encode_bipartitions()
            sub2.encode_bipartitions()
            if set(sub1.split_bitmask_edge_map) != set(sub2.split_bitmask_edge_map):
                invalid_components += 1
        assert invalid_components == 0


def test_maf_4cut_polytomy_parity_and_sibling_invariance():
    ns = dendropy.TaxonNamespace(list("abcdefghij"))
    t1 = _tree("((a:1,b:1,c:1):1,(d:1,(e:1,f:1,g:1):1):1,(h:1,i:1,j:1):1);", ns)
    t2 = _tree("((a:1,d:1,h:1):1,(b:1,c:1,e:1):1,(f:1,g:1,i:1,j:1):1);", ns)

    fast_maf = MAF.get_maf_4cut(t1, t2)
    ref_fb, alt_fb = MAF._harmonize_working_trees(t1, t2)
    ref_fb.encode_bipartitions()
    alt_fb.encode_bipartitions()
    slow_maf = MAF._get_maf_4cut_fallback(ref_fb, alt_fb)
    assert [tr.as_string(schema="newick", suppress_annotations=True) for tr in fast_maf] == [
        tr.as_string(schema="newick", suppress_annotations=True) for tr in slow_maf
    ]

    # Sibling-order invariance under random child permutations
    rng = random.Random(55)
    t1_perm = t1.clone(depth=2)
    t2_perm = t2.clone(depth=2)
    for tr in (t1_perm, t2_perm):
        for nd in tr.preorder_node_iter():
            ch = list(nd.child_nodes())
            rng.shuffle(ch)
            nd.set_child_nodes(ch)

    perm_maf = MAF.get_maf_4cut(t1_perm, t2_perm)
    assert [tr.as_string(schema="newick", suppress_annotations=True) for tr in perm_maf] == [
        tr.as_string(schema="newick", suppress_annotations=True) for tr in fast_maf
    ]


def test_get_spr_dist_and_get_maf_4cut_do_not_mutate_taxon_namespaces():
    ns_ref = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    ns_alt = dendropy.TaxonNamespace(["F", "E", "D", "C", "B", "A"])
    ref = _tree("(((A:0.1,B:0.1):0.1,C:0.2):0.1,(D:0.1,(E:0.1,F:0.1):0.1):0.1);", ns_ref)
    alt = _tree("(((A:0.1,D:0.1):0.1,C:0.2):0.1,(B:0.1,(E:0.1,F:0.1):0.1):0.1);", ns_alt)

    orig_alt_taxa = [lf.taxon for lf in alt.leaf_node_iter()]
    orig_ref_labels = list(ns_ref.labels())
    orig_alt_labels = list(ns_alt.labels())

    dist_separate = MAF.get_spr_dist(ref, alt)

    assert ref.taxon_namespace is ns_ref
    assert alt.taxon_namespace is ns_alt
    assert [lf.taxon for lf in alt.leaf_node_iter()] == orig_alt_taxa
    assert all(lf.taxon in ns_alt for lf in alt.leaf_node_iter())
    assert list(ns_ref.labels()) == orig_ref_labels
    assert list(ns_alt.labels()) == orig_alt_labels

    # Must match distance computed when sharing a single namespace
    ref_shared = _tree("(((A:0.1,B:0.1):0.1,C:0.2):0.1,(D:0.1,(E:0.1,F:0.1):0.1):0.1);", ns_ref)
    alt_shared = _tree("(((A:0.1,D:0.1):0.1,C:0.2):0.1,(B:0.1,(E:0.1,F:0.1):0.1):0.1);", ns_ref)
    assert dist_separate == MAF.get_spr_dist(ref_shared, alt_shared)


def test_maf_4cut_tie_breaking_prefers_smaller_cut_clade_then_lexicographic():
    # Single SPR between two symmetric 3-taxon trees where cutting a, b, or c all yield d_val == 0
    # and clade size 1; lexicographically smallest label 'a' must win.
    ns = dendropy.TaxonNamespace(["a", "b", "c"])
    t1 = _tree("((a:0.1,b:0.1):0.2,c:0.3);", ns)
    t2 = _tree("((a:0.1,c:0.1):0.2,b:0.3);", ns)
    maf = MAF.get_maf_4cut(t1, t2)
    assert len(maf) == 2
    cut_labels = sorted(lf.taxon.label for lf in maf[0].leaf_node_iter())
    assert cut_labels == ["a"]

    # Asymmetric case where cutting a 1-leaf clade vs a 2-leaf clade both yield d_val == 0:
    # Must cut the smaller 1-leaf clade 'z', preserving the 2-leaf backbone clades.
    ns5 = dendropy.TaxonNamespace(["z", "a", "b", "c", "d"])
    r1 = _tree("(((a:0.1,b:0.1):0.1,z:0.2):0.1,(c:0.1,d:0.1):0.2);", ns5)
    r2 = _tree("((a:0.1,b:0.1):0.2,((c:0.1,d:0.1):0.1,z:0.2):0.1);", ns5)
    maf5 = MAF.get_maf_4cut(r1, r2)
    assert len(maf5) == 2
    assert sorted(lf.taxon.label for lf in maf5[0].leaf_node_iter()) == ["z"]


def test_maf_4cut_handles_unrooted_trees_via_fallback():
    ns = dendropy.TaxonNamespace(list("abcdef"))
    t1 = _tree("((a:0.1,b:0.1):0.2,(c:0.1,d:0.1):0.2,(e:0.1,f:0.1):0.2);", ns, rooting="force-unrooted")
    t2 = _tree("((a:0.1,c:0.1):0.2,(b:0.1,d:0.1):0.2,(e:0.1,f:0.1):0.2);", ns, rooting="force-unrooted")
    maf = MAF.get_maf_4cut(t1, t2)
    ref_fb, alt_fb = MAF._harmonize_working_trees(t1, t2)
    ref_fb.encode_bipartitions()
    alt_fb.encode_bipartitions()
    expected = MAF._get_maf_4cut_fallback(ref_fb, alt_fb)
    assert [tr.as_string(schema="newick", suppress_annotations=True) for tr in maf] == [
        tr.as_string(schema="newick", suppress_annotations=True) for tr in expected
    ]


# ---------------------------------------------------------------------------
# 5a & 5b. find_recombinant_edge O(N) parity and add_path_rec_nodes
# ---------------------------------------------------------------------------


def test_find_recombinant_edge_linear_pass_matches_naive_reference():
    rng = random.Random(314)
    for n_taxa in (8, 25, 60):
        ns = dendropy.TaxonNamespace([f"t{i}" for i in range(n_taxa)])
        tree = treesim.birth_death_tree(
            birth_rate=1.0, death_rate=0.2, num_extant_tips=n_taxa, taxon_namespace=ns, rng=rng
        )
        tree.is_rooted = True
        calc_consistent_node_ages(tree, tree_units="substitutions")
        root_age = float(tree.seed_node.age)

        # Insert a unifurcation node to verify postorder handling matches on rec-augmented trees
        target_child = next(ch for ch in tree.seed_node.child_node_iter())
        u_node = tree.seed_node.new_child()
        u_node.edge.length = (target_child.edge.length or 0.0) / 2.0
        target_child.edge.length = (target_child.edge.length or 0.0) / 2.0
        tree.seed_node.remove_child(target_child)
        u_node.add_child(target_child)

        all_labels = [f"t{i}" for i in range(n_taxa)]
        for _ in range(10):
            k = rng.randint(1, min(6, n_taxa))
            sub_taxa = set(rng.sample(all_labels, k))
            for rtime in (None, root_age * 0.25, root_age * 0.75, root_age * 1.5, -0.1):
                e_fast, p_fast, c_fast = find_recombinant_edge(tree, sub_taxa, recomb_time=rtime)
                e_ref, p_ref, c_ref = _naive_find_recombinant_edge(tree, sub_taxa, recomb_time=rtime)
                assert e_fast is e_ref
                assert p_fast == pytest.approx(p_ref, abs=1e-15)
                assert c_fast == pytest.approx(c_ref, abs=1e-15)

    with pytest.raises(ValueError, match="Could not find attachment edge"):
        find_recombinant_edge(tree, {"nonexistent_taxon"})


def test_add_path_rec_nodes_skips_redundant_bipartition_encoding_and_converts():
    ns = dendropy.TaxonNamespace(list("ABCDEF"))
    t1 = _tree("(((A:0.1,B:0.1):0.1,C:0.2):0.2,(D:0.1,(E:0.1,F:0.1):0.1):0.2);", ns)
    t2 = _tree("(((A:0.1,D:0.1):0.1,C:0.2):0.2,(B:0.1,(E:0.1,F:0.1):0.1):0.2);", ns)
    path = reconcile_linked_heights([t1, t2], tree_units="substitutions")
    path = _jitter_coal_times(path, tree_units="substitutions")

    encode_calls = {"count": 0}
    orig_encode = dendropy.Tree.encode_bipartitions

    def _counting_encode(self, *args, **kwargs):
        if not kwargs.get("suppress_unifurcations", True):
            encode_calls["count"] += 1
        return orig_encode(self, *args, **kwargs)

    dendropy.Tree.encode_bipartitions = _counting_encode
    try:
        path_rec, n_added = add_path_rec_nodes(path, time_placement="midpoint", tree_units="substitutions")
    finally:
        dendropy.Tree.encode_bipartitions = orig_encode

    assert n_added >= 2
    assert encode_calls["count"] == 0

    # Downstream converters must both succeed cleanly without relying on pre-encoded bipartitions
    ts_modern, _ = ModernDendro2TSConverter.convert_with_metrics(
        [t.clone(depth=2) for t in path_rec], [(0, 100), (100, 200)], tree_units="substitutions"
    )
    ts_legacy = Dendro2TSConverter.convert(
        [t.clone(depth=2) for t in path_rec], [(0, 100), (100, 200)], tree_units="substitutions"
    )
    assert ts_modern.num_trees == 2
    assert ts_legacy.num_trees == 2


# ---------------------------------------------------------------------------
# 7. Utils dead code removal and file-handle hygiene
# ---------------------------------------------------------------------------


def test_utils_dead_code_removed_and_file_handles_closed(tmp_path):
    assert not hasattr(Utils, "remove_seqs")
    assert not hasattr(Utils, "tree_in_set")

    tree_path = tmp_path / "sample.tre"
    date_path = tmp_path / "dates.txt"
    rate_path = tmp_path / "rate.txt"
    tree_path.write_text("((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);\n")

    with warnings.catch_warnings():
        warnings.simplefilter("error", ResourceWarning)
        Utils.write_tip_dates(str(tree_path), str(date_path))
        Utils.write_rate_file(1e-3, str(rate_path))

    lines = date_path.read_text().strip().splitlines()
    assert lines[0] == "4"
    assert len(lines) == 5
    assert rate_path.read_text().strip() == "0.001"


# ---------------------------------------------------------------------------
# 8. Round 2 fixes (from BCoV deep-tree / large-rSPR / memory & scaling findings)
# ---------------------------------------------------------------------------


def _make_ladder_tree(n_leaves, ns=None, move_tip=False):
    """Build a depth-(n_leaves - 1) caterpillar tree iteratively."""
    if ns is None:
        ns = dendropy.TaxonNamespace([f"t{i}" for i in range(n_leaves)])
    tree = dendropy.Tree(taxon_namespace=ns, is_rooted=True)
    order = list(range(n_leaves))
    if move_tip and n_leaves >= 4:
        # Single SPR: detach tip 0 and reinsert below tip 2
        tip = order.pop(0)
        order.insert(2, tip)
    curr = tree.seed_node
    for idx in range(n_leaves - 1):
        leaf = curr.new_child(taxon=ns[order[idx]], edge_length=0.01)
        leaf._tip_age = float(idx)
        nxt = curr.new_child(edge_length=0.01)
        curr = nxt
    curr.taxon = ns[order[-1]]
    curr._tip_age = float(n_leaves - 1)
    return tree


def test_iterative_clone_tree_handles_depth_350_without_recursion_error():
    n = 350
    ns = dendropy.TaxonNamespace([f"t{i}" for i in range(n)])
    deep_ref = _make_ladder_tree(n, ns=ns, move_tip=False)
    deep_alt = _make_ladder_tree(n, ns=ns, move_tip=True)
    deep_ref.seed_node.age = 3.5

    # Confirm raw DendroPy recursive clone(depth=2) hits RecursionError at depth=350
    with pytest.raises(RecursionError):
        deep_ref.clone(depth=2)

    cloned = TreeOps.clone_tree(deep_ref)
    assert cloned is not deep_ref
    assert cloned.taxon_namespace is ns
    assert cloned.is_rooted is True
    assert cloned.seed_node.age == 3.5
    assert cloned.as_string(schema="newick", suppress_annotations=True) == deep_ref.as_string(
        schema="newick", suppress_annotations=True
    )
    # Preserves _tip_age on leaves and does not alias original nodes
    orig_tip_ages = {lf.taxon.label: lf._tip_age for lf in deep_ref.leaf_node_iter()}
    clone_tip_ages = {lf.taxon.label: lf._tip_age for lf in cloned.leaf_node_iter()}
    assert clone_tip_ages == orig_tip_ages
    cloned.seed_node.child_nodes()[0].edge.length = 9.99
    assert deep_ref.seed_node.child_nodes()[0].edge.length == pytest.approx(0.01)

    # TreeList iterative cloning and MAF.get_maf_4cut both succeed on depth-350 trees
    cloned_list = TreeOps.clone_tree_list(dendropy.TreeList([deep_ref, deep_alt], taxon_namespace=ns))
    assert len(cloned_list) == 2
    maf = MAF.get_maf_4cut(deep_ref, deep_alt)
    assert len(maf) == 2  # single SPR swap at top of depth-350 ladder


def test_log_space_recomb_trans_probs_avoid_underflow_cap_at_large_rspr(caplog):
    import logging
    from collections import namedtuple
    from Espalier.Viterbi import viterbi

    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    t0 = _tree("((A:0.2,B:0.2):0.3,(C:0.2,D:0.2):0.3);", ns)
    builder = ARGBuilder(reconciler=None, raxml=None, max_sample_size=4)
    Segment = namedtuple("Segment", "start end length")
    builder.segments = [Segment(0, 1000, 1000), Segment(1000, 2000, 1000)]

    # 3 candidate states in segment 1 with rSPR distances 0, 170, and 600 from segment 0 state 0
    trellis = [[t0], [t0, t0, t0]]
    rspr_array = [None, np.array([[0.0, 170.0, 600.0]])]

    log_trans = builder._get_recomb_trans_probs(
        trellis, rec_rate=1e-5, rSPR_array=rspr_array, return_log=True
    )
    # Must NOT be capped at log(1e-300) = -690.78!
    lp_0, lp_170, lp_600 = log_trans[1][0]
    assert lp_0 > lp_170 > lp_600
    assert lp_600 < -2000.0
    assert lp_170 - lp_600 > 1500.0

    # Under log_trans=True, a noisy rSPR=600 tree with +500 logL over rSPR=170 must NOT beat rSPR=170
    # (under old 1e-300 clamp, both had transition penalty -690.78 so rSPR=600 wrongly won!).
    like_array = [[0.0], [-5000.0, -1000.0, -500.0]]
    with caplog.at_level(logging.INFO):
        _path, opt = viterbi(trellis, log_trans, like_array, log_trans=True)
    assert opt == [0, 1]
    # Verify Viterbi logging prints clean space-separated indices (not spaced characters "[ 0 ,  1 ]")
    assert any("The path of trees is 0 1 with a path likelihood" in rec.message for rec in caplog.records)


def test_reconciler_compact_cache_bounded_fasta_precomputed_leaf_sets_and_site_trimming(
    tmp_path, monkeypatch
):
    from Bio import SeqIO
    import Espalier.Reconciler as RecMod
    from Espalier.Reconciler import _tree_state_digest, tree_state_key

    ns = dendropy.TaxonNamespace(list("ABCDEFGH"))
    ref = _tree(
        "(((A:0.05,B:0.05):0.05,(C:0.05,D:0.05):0.05):0.10,((E:0.05,F:0.05):0.05,(G:0.05,H:0.05):0.05):0.10);",
        ns,
    )
    alt = _tree(
        "(((A:0.05,E:0.05):0.05,(C:0.05,G:0.05):0.05):0.10,((B:0.05,F:0.05):0.05,(D:0.05,H:0.05):0.05):0.10);",
        ns,
    )
    maf = MAF.get_maf_4cut(ref, alt)
    assert len(maf) >= 4  # multi-level MAF

    # Verify digest equivalence and sibling-order invariance
    ref_swapped = TreeOps.clone_tree(ref)
    for nd in ref_swapped.preorder_node_iter():
        nd.set_child_nodes(list(reversed(nd.child_nodes())))
    assert tree_state_key(ref) == tree_state_key(ref_swapped)
    assert _tree_state_digest(ref) == _tree_state_digest(ref_swapped)
    assert len(_tree_state_digest(ref)) == 16
    assert _tree_state_digest(ref) != _tree_state_digest(alt)

    # 3000-bp alignment; reconciling segment [2000, 3000) with prior_gamma=0.1 gives weight < 1e-12
    # for sites [0, ~1723), so subset FASTAs must be trimmed well below 3000 bp.
    seq_file = tmp_path / "concat.fasta"
    bases = "ACGT" * 750
    seq_file.write_text("".join(f">{t}\n{bases}\n" for t in "ABCDEFGH"))

    observed = {"fasta_lengths": [], "max_files_in_active_dir": 0}

    class _InspectingRAxML:
        def get_site_likelihoods_batch(self, trees, subset_seq_file, **_kw):
            records = list(SeqIO.parse(subset_seq_file, "fasta"))
            seq_len = len(records[0].seq)
            observed["fasta_lengths"].append(seq_len)
            active_dir = tmp_path / "rec_tmp"
            # Count all .fasta files anywhere under rec_tmp (should be <= 1 active file!)
            fasta_count = sum(1 for _ in active_dir.rglob("*.fasta"))
            observed["max_files_in_active_dir"] = max(observed["max_files_in_active_dir"], fasta_count)
            # Site-specific deterministic logL depending on base at each position
            per_site = np.array([-1.0 if ch in "AT" else -2.0 for ch in str(records[0].seq)], dtype=float)
            return [per_site.copy() for _ in trees]

    # Count _postorder_leaf_sets calls on ref and alt specifically
    orig_leaf_sets = RecMod._postorder_leaf_sets
    guide_calls = {"ref": 0, "alt": 0}

    def _counting_leaf_sets(tree):
        if tree is ref:
            guide_calls["ref"] += 1
        elif tree is alt:
            guide_calls["alt"] += 1
        return orig_leaf_sets(tree)

    monkeypatch.setattr(RecMod, "_postorder_leaf_sets", _counting_leaf_sets)

    rec_tmp = tmp_path / "rec_tmp"
    rec = Reconciler(
        _InspectingRAxML(),
        lower_bound_ratio=0.1,
        prior_gamma=0.1,
        beam_width=16,
        temp_dir=str(rec_tmp),
    )
    sampled = rec(ref, alt, TreeOps.clone_tree_list(maf), str(seq_file), start_pos=2000, end_pos=3000)
    assert sampled

    # 1. Cache keys are compact 16-byte blake2b digests
    assert len(rec._score_cache) > 0
    assert all(isinstance(k, bytes) and len(k) == 16 for k in rec._score_cache.keys())

    # 2. Bounded disk: at most 1 subset FASTA active during run, and 0 files left after return
    assert observed["max_files_in_active_dir"] == 1
    assert list(rec_tmp.iterdir()) == []

    # 3. Guide tree leaf sets precomputed exactly once each
    assert guide_calls["ref"] == 1
    assert guide_calls["alt"] == 1

    # 4. Zero-weight flanking sites were trimmed (< 1400 bp vs 3000 bp) and weighted logL matches untrimmed
    assert observed["fasta_lengths"]
    assert all(length < 1400 for length in observed["fasta_lengths"])
    full_per_site = np.array([-1.0 if ch in "AT" else -2.0 for ch in bases], dtype=float)
    full_weights = np.ones(3000, dtype=float)
    full_weights[:2000] = np.exp(-0.1 * np.abs(np.arange(0, 2000) - 2000))
    expected_full_score = float(np.dot(full_per_site, full_weights))
    assert sampled[0].like == pytest.approx(expected_full_score, abs=1e-9)


def test_argbuilder_get_like_array_scales_substitution_scoring_clones_without_mutation(tmp_path):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    # Identical topology at 5x different evolutionary rates: ML length ~2.5, Consensus length ~0.5
    ml_tree = _tree("((A:0.5,B:0.5):0.25,(C:0.5,D:0.5):0.25);", ns)
    cons_tree = _tree("((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05);", ns)
    reconciled_tree = _tree("((A:0.2,B:0.2):0.10,(C:0.2,D:0.2):0.10);", ns)
    orig_cons_len = cons_tree.length()
    orig_rec_len = reconciled_tree.length()
    ml_len = ml_tree.length()

    seq_file = tmp_path / "seg0.fa"
    seq_file.write_text(">A\nAAAA\n>B\nAAAA\n>C\nTTTT\n>D\nTTTT\n")

    scored_lengths = []

    class _LengthSensitiveRAxML:
        def get_tree_likelihoods_batch(self, trees, _seq, **_kw):
            # Penalize any deviation from ml_len (simulating --opt-branches off rate mismatch)
            out = []
            for tr in trees:
                length = float(tr.length())
                scored_lengths.append(length)
                out.append(-100.0 - 50.0 * abs(length - ml_len))
            return out

    builder = ARGBuilder(
        reconciler=None,
        raxml=_LengthSensitiveRAxML(),
        tree_units="substitutions",
        temp_dir=str(tmp_path),
    )
    likes = builder._get_like_array([str(seq_file)], [[reconciled_tree, ml_tree, cons_tree]])

    # All three trees were scored at ml_len (~2.5), receiving identical likelihoods (-100.0)
    assert all(length == pytest.approx(ml_len, rel=1e-6) for length in scored_lengths)
    assert likes[0] == pytest.approx([-100.0, -100.0, -100.0], abs=1e-9)

    # Stored trees in tree_array must NOT have been mutated!
    assert cons_tree.length() == pytest.approx(orig_cons_len, abs=1e-12)
    assert reconciled_tree.length() == pytest.approx(orig_rec_len, abs=1e-12)
    assert ml_tree.length() == pytest.approx(ml_len, abs=1e-12)


def test_maf_fallback_unrooted_does_not_spin_loop():
    import time

    ns = dendropy.TaxonNamespace(list("abcdef"))
    t1 = _tree("((a:0.1,b:0.1):0.2,(c:0.1,d:0.1):0.2,(e:0.1,f:0.1):0.2);", ns, rooting="force-unrooted")
    t2 = _tree("((a:0.1,c:0.1):0.2,(b:0.1,d:0.1):0.2,(e:0.1,f:0.1):0.2);", ns, rooting="force-unrooted")

    t0 = time.perf_counter()
    maf = MAF.get_maf_4cut(t1, t2)
    elapsed = time.perf_counter() - t0
    assert len(maf) >= 1
    assert elapsed < 0.2, f"Unrooted fallback spun unexpectedly long ({elapsed:.3f}s)"


@pytest.mark.requires_raxml
def test_reconciler_site_trimming_and_divergence_scaling_parity_with_raxml(tmp_path):
    from Espalier.RAxML import RAxMLRunner
    from Espalier.tests.conftest import has_raxml

    if not has_raxml():
        pytest.skip("raxml-ng is required")

    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    ref = _tree("((A:0.05,B:0.05):0.05,(C:0.05,D:0.05):0.05);", ns)
    alt = _tree("((A:0.05,C:0.05):0.05,(B:0.05,D:0.05):0.05);", ns)
    rng = np.random.default_rng(1234)
    alphabet = np.array(list("ACGT"))
    seqs = {t: "".join(alphabet[rng.integers(0, 4, 2000)]) for t in ("A", "B", "C", "D")}
    fa = tmp_path / "concat.fa"
    fa.write_text("".join(f">{t}\n{seqs[t]}\n" for t in ("A", "B", "C", "D")))

    raxml = RAxMLRunner(temp_dir=str(tmp_path))
    rec = Reconciler(raxml, lower_bound_ratio=0.0, prior_gamma=0.1, temp_dir=str(tmp_path))
    maf = MAF.get_maf_4cut(ref, alt)
    sampled = rec(ref, alt, TreeOps.clone_tree_list(maf), str(fa), start_pos=1500, end_pos=2000)
    assert sampled

    # Compare every sampled tree's trimmed score against full untrimmed raxml-ng site logLs
    full_weights = np.ones(2000, dtype=float)
    full_weights[:1500] = np.exp(-0.1 * np.abs(np.arange(0, 1500) - 1500))
    full_site_likes = raxml.get_site_likelihoods_batch([nd.tree for nd in sampled], str(fa))
    for nd, full_ll in zip(sampled, full_site_likes):
        expected = float(np.dot(full_ll, full_weights))
        assert nd.like == pytest.approx(expected, abs=1e-8)

    # Verify ARGBuilder._get_like_array removes 5x branch-length rate-heterogeneity bias on identical topology
    ml_fast = _tree("((A:0.25,B:0.25):0.25,(C:0.25,D:0.25):0.25);", ns)
    cons_slow = _tree("((A:0.05,B:0.05):0.05,(C:0.05,D:0.05):0.05);", ns)
    orig_slow_len = cons_slow.length()
    seg_fa = tmp_path / "seg.fa"
    seg_fa.write_text("".join(f">{t}\n{seqs[t][1500:]}\n" for t in ("A", "B", "C", "D")))
    builder = ARGBuilder(rec, raxml, tree_units="substitutions", temp_dir=str(tmp_path))
    likes = builder._get_like_array([str(seg_fa)], [[ml_fast, cons_slow]])
    assert likes[0][0] == pytest.approx(likes[0][1], abs=1e-6)
    assert cons_slow.length() == pytest.approx(orig_slow_len, abs=1e-12)


def test_add_rec_node_preserves_stacked_rec_to_rec_edge_lengths_and_twin_pairing():
    """Regression for #24 P1: stacked recombinant insertions must not collapse rec->rec edges to 0.0."""
    from Espalier import ModernDendro2TSConverter
    from Espalier.ARGNodeTypes import summarize_recombination_events
    from Espalier.Reconciler import reconcile_linked_heights

    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    t0 = _tree("(((A:1,B:1):1,C:2):2,((D:1,E:1):1,F:2):2);", ns)
    t1 = _tree("((B:2,(A:1,C:1):1):2,((D:1,E:1):1,F:2):2);", ns)
    t2 = _tree("((B:2,C:2):2,((D:1,E:1):1,(A:1,F:1):1):2);", ns)

    path = reconcile_linked_heights([t0, t1, t2], tree_units="dated")
    path = _jitter_coal_times(path, tree_units="dated")
    path_rec, n_added = add_path_rec_nodes(
        path, rng=np.random.default_rng(7), tree_units="dated"
    )
    assert n_added == 4

    # Verify stacked rec -> rec edge in middle segment (seg 1) is strictly positive.
    stacked_lengths = []
    for tree in path_rec:
        for node in tree.postorder_internal_node_iter():
            if len(node.child_nodes()) == 1 and node.parent_node is not None:
                parent = node.parent_node
                if len(parent.child_nodes()) == 1 and parent.parent_node is not None:
                    stacked_lengths.append(float(node.edge.length))
    assert stacked_lengths, "Expected at least one stacked rec -> rec edge on seg 1"
    assert all(length > 0.0 for length in stacked_lengths)

    ts = ModernDendro2TSConverter.convert(
        path_rec, [(0, 100), (100, 200), (200, 300)], tree_units="dated"
    )
    summary = summarize_recombination_events(ts)
    assert summary["n_events"] == 2
    assert summary["unpaired_recomb_node_ids"] == []


def test_add_rec_node_above_root_preserves_existing_and_root_recomb_nodes():
    """Regression for #29 Must-fix 1: root-edge recombination must not erase unifurcations."""
    from Espalier import ModernDendro2TSConverter
    from Espalier.ARGBuilder import add_rec_node
    from Espalier.SCARLikelihood import SCAR

    ns = dendropy.TaxonNamespace(["A", "B", "C"])
    t = _tree("((A:1.0,B:1.0):1.0,C:2.0);", ns)

    # First place a recombination node on leaf A at t=0.5.
    leaf_a = t.find_node_with_taxon_label("A")
    t = add_rec_node(t, leaf_a.edge, 0.5, tree_units="dated")
    # Then place a second recombination node above the root at t=2.5.
    t = add_rec_node(t, t.seed_node.edge, 2.5, tree_units="dated")

    unifurcations = [nd for nd in t.postorder_internal_node_iter() if len(nd.child_nodes()) == 1]
    assert len(unifurcations) == 2
    calc_consistent_node_ages(t, tree_units="dated")
    assert sorted(round(float(nd.age), 6) for nd in unifurcations) == [0.5, 2.5]

    # Must convert cleanly through ModernDendro2TSConverter and evaluate finite SCAR likelihood.
    t_other = _tree("((A:1.0,B:1.0):1.0,C:2.0);", ns)
    leaf_a2 = t_other.find_node_with_taxon_label("A")
    t_other = add_rec_node(t_other, leaf_a2.edge, 0.5, tree_units="dated")
    t_other = add_rec_node(t_other, t_other.seed_node.edge, 2.5, tree_units="dated")
    ts = ModernDendro2TSConverter.convert([t, t_other], [(0, 100), (100, 200)], tree_units="dated")
    scar = SCAR(1e-3, [[0]], 1.0, 200, bounds=(0.0, 1.0))
    nll = scar.compute_neg_log_like(1e-3, ts)
    assert np.isfinite(nll)

    # Also check midpoint=True root-edge placement.
    t_mid = _tree("((A:1.0,B:1.0):1.0,C:2.0);", ns)
    t_mid.seed_node.edge.length = 0.8
    t_mid = add_rec_node(t_mid, t_mid.seed_node.edge, 0.0, midpoint=True, tree_units="dated")
    assert len(t_mid.seed_node.child_nodes()) == 1
    assert t_mid.seed_node.edge.length == pytest.approx(0.4)
    assert t_mid.seed_node.child_nodes()[0].edge.length == pytest.approx(0.4)


def test_maf_4cut_mismatched_leafset_fallback_does_not_crash():
    """Regression for #29 Must-fix 3: mismatched-leafset trees must not crash with AttributeError."""
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    t1 = _tree("((A:1,B:1):1,C:2);", ns)
    t2 = _tree("((A:1,B:1):1,(C:1,D:1):1);", ns)
    forest = MAF.get_maf_4cut(t1, t2)
    assert len(forest) >= 1


def test_run_em_resets_ts_each_iteration_and_restores_last_successful_ts(tmp_path, monkeypatch):
    """Regression for #29 Should-fix 5: failed later EM iteration must flag used_last_successful_ts."""
    from Espalier import ModernDendro2TSConverter
    from Espalier.ARGBuilder import _get_rSPR_array
    from Espalier.SCARLikelihood import SCAR

    ns = dendropy.TaxonNamespace(["A", "B", "C", "D"])
    t1 = _tree("((A:1.0,B:1.0):1.0,(C:1.0,D:1.0):1.0);", ns)
    t2 = _tree("((A:1.0,C:1.0):1.0,(B:1.0,D:1.0):1.0);", ns)

    fasta = ">A\nACGTACGTAC\n>B\nACGTACGTAC\n>C\nACGTACGTAC\n>D\nACGTACGTAC\n"
    s1 = tmp_path / "s1.fa"
    s2 = tmp_path / "s2.fa"
    s1.write_text(fasta)
    s2.write_text(fasta)
    f1 = tmp_path / "t1.tre"
    f2 = tmp_path / "t2.tre"
    t1.write(path=str(f1), schema="newick", suppress_rooting=True)
    t2.write(path=str(f2), schema="newick", suppress_rooting=True)

    from Espalier.RAxML import RAxMLRunner

    raxml = RAxMLRunner(temp_dir=str(tmp_path))
    rec = Reconciler(raxml, temp_dir=str(tmp_path), tree_units="dated")
    argb = ARGBuilder(rec, raxml, temp_dir=str(tmp_path), seed=7, tree_units="dated")
    trellis = [
        dendropy.TreeList([t1], taxon_namespace=ns),
        dendropy.TreeList([t2], taxon_namespace=ns),
    ]
    sources = [["ML"], ["ML"]]
    likes = [[-10.0], [-10.0]]
    rspr = _get_rSPR_array(trellis)

    def _stub_bundle(self, local_tree_files, seq_files, ref, reuse_trellis=True):
        self._get_genome_segments(seq_files)
        return self._clone_trellis(trellis, sources) + (likes, rspr)

    monkeypatch.setattr(ARGBuilder, "_get_or_build_trellis_bundle", _stub_bundle)

    calls = {"n": 0}

    def _flaky_converter(tree_path, tree_intervals, tree_units="substitutions"):
        calls["n"] += 1
        if calls["n"] == 1:
            return ModernDendro2TSConverter.convert(tree_path, tree_intervals, tree_units=tree_units)
        raise RuntimeError("forced conversion failure on iteration 2")

    scar = SCAR(1e-3, [[0]], 1.0, 20, bounds=(0.0, 1.0))
    ts, _rate, n_events, diagnostics = argb.run_EM(
        [str(f1), str(f2)],
        [str(s1), str(s2)],
        t1,
        scar,
        iters=2,
        max_attempts=2,
        return_diagnostics=True,
        ts_converter=_flaky_converter,
        ts_converter_name="flaky",
    )
    assert ts is not None
    assert diagnostics["used_last_successful_ts"] is True
    assert diagnostics["ts_conversion_failures"] == 2
    assert n_events == diagnostics["structural_recombination_events"]



