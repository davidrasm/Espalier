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
