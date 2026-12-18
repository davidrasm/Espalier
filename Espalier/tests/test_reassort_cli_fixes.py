"""Tests for reassortment-mode RAxML, Reassortment I/O, and run_arg_analysis CLI fixes."""

import json
import logging
import sys
from pathlib import Path
from types import SimpleNamespace

import dendropy
import numpy as np
import pytest

from Espalier import RAxML as RAxMLModule
from Espalier.RAxML import RAxMLRunner, serialize_tree_for_raxml
from Espalier.Reassortment import (
    ANALYSIS_MODE_REASSORTMENT,
    ANALYSIS_MODE_RECOMBINATION,
    find_matching_tree,
    load_segment_data,
    prepare_analysis_inputs,
    sanitize_analysis_label,
)
from Espalier.SCARLikelihood import BoundarySCAR
from Espalier.tests.conftest import has_raxml
import scripts.run_arg_analysis as RunArgAnalysis


def _write_fasta(path: Path, records):
    with open(path, "w") as handle:
        for header, seq in records:
            handle.write(f">{header}\n{seq}\n")


def _make_short_mp_like_fasta(path: Path, labels):
    """Create a short ~45-pattern alignment (triggers RAxML-NG v2 perf_threads at threads>=4)."""
    n = len(labels)
    bases = "ACGT"
    seqs = [list("ACGT" * 20) for _ in range(n)]
    # Clear two-clade phylogenetic signal so ML tree has positive internal branches,
    # while keeping total unique patterns (~45) well below RAxML-NG v2's 4-thread threshold.
    for col in range(12):
        for i in range(n // 2, n):
            seqs[i][col] = bases[(bases.index(seqs[i][col]) + 1) % 4]
    for col in range(12, 22):
        for i in range(n // 4):
            seqs[i][col] = bases[(bases.index(seqs[i][col]) + 2) % 4]
        for i in range(3 * n // 4, n):
            seqs[i][col] = bases[(bases.index(seqs[i][col]) + 3) % 4]
    for col in range(22, 54):
        seqs[col % n][col] = bases[(bases.index(seqs[col % n][col]) + 1 + (col // n)) % 4]
    _write_fasta(path, [(lbl, "".join(s)) for lbl, s in zip(labels, seqs)])


def _tree(newick, namespace=None):
    ns = namespace if namespace is not None else dendropy.TaxonNamespace()
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting="default-rooted",
        taxon_namespace=ns,
        preserve_underscores=True,
    )


# ---------------------------------------------------------------------------
# 1. RAxML.py fixes: perf_threads (--threads 4 on short alignments) & polytomies
# ---------------------------------------------------------------------------


def test_raxml_preserves_sentinels_and_default_precision():
    assert RAxMLModule._ORIG_GET_SITE_LIKELIHOODS is RAxMLRunner.get_site_likelihoods
    assert RAxMLModule._ORIG_GET_TREE_LIKELIHOOD is RAxMLRunner.get_tree_likelihood
    assert RAxMLRunner().precision == 6


def test_serialize_tree_for_raxml_resolves_polytomies_deterministically_without_mutating():
    # Two sibling-permuted versions of the same TreeTime-like multifurcating tree.
    poly_a = _tree("((T4:0.05,T2:0.05,T1:0.05,T3:0.05):0.05,(T6:0.05,T5:0.05):0.05);")
    poly_b = _tree("((T5:0.05,T6:0.05):0.05,(T1:0.05,T3:0.05,T4:0.05,T2:0.05):0.05);")

    nwk_a = serialize_tree_for_raxml(poly_a, min_branch_length=1e-9)
    nwk_b = serialize_tree_for_raxml(poly_b, min_branch_length=1e-9)

    # Original polytomy trees must not be mutated.
    assert any(len(nd.child_nodes()) == 4 for nd in poly_a.postorder_internal_node_iter())
    assert any(len(nd.child_nodes()) == 4 for nd in poly_b.postorder_internal_node_iter())

    # Parsed serialized trees must be strictly binary with positive edges and identical resolved topology.
    parsed_a = _tree(nwk_a)
    parsed_b = _tree(nwk_b)
    for parsed in (parsed_a, parsed_b):
        assert all(len(nd.child_nodes()) == 2 for nd in parsed.postorder_internal_node_iter())
        for edge in parsed.postorder_edge_iter():
            if edge.tail_node is not None:
                assert edge.length >= 1e-9

    # Canonical child sorting before resolve_polytomies makes the resolved polytomy clade identical.
    clades_a = {
        frozenset(lf.taxon.label for lf in nd.leaf_iter())
        for nd in parsed_a.postorder_internal_node_iter()
    }
    clades_b = {
        frozenset(lf.taxon.label for lf in nd.leaf_iter())
        for nd in parsed_b.postorder_internal_node_iter()
    }
    assert clades_a == clades_b

    # Already-binary tree is completely untouched (no clone/restructuring, exact lengths preserved).
    binary = _tree("((T4:0.12,T1:0.07):0.05,(T3:0.09,T2:0.11):0.04);")
    before_nwk = binary.as_string(schema="newick", suppress_annotations=True, suppress_rooting=True).strip()
    ser_bin = serialize_tree_for_raxml(binary, min_branch_length=1e-9).strip()
    after_nwk = binary.as_string(schema="newick", suppress_annotations=True, suppress_rooting=True).strip()
    assert ser_bin == before_nwk
    assert after_nwk == before_nwk


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_raxml_v2_short_alignment_threads_4_and_polytomy_tree(tmp_path):
    labels = [f"T{i}" for i in range(8)]
    aln = tmp_path / "MP_short.fasta"
    _make_short_mp_like_fasta(aln, labels)

    # Multifurcating TreeTime-style tree (internal 4-way polytomy + basal 3-way polytomy).
    poly_nwk = "((T0:0.05,T1:0.05,T2:0.05,T3:0.05):0.05,(T4:0.05,T5:0.05):0.05,T6:0.05,T7:0.05);\n"
    poly_file = tmp_path / "MP_polytomy.nwk"
    poly_file.write_text(poly_nwk)
    poly_tree = _tree(poly_nwk)

    runner = RAxMLRunner(temp_dir=str(tmp_path / "work"), threads=4, model="JC")

    # 1. ML search on short alignment with --threads 4 must not crash with perf_threads.
    out_ml = tmp_path / "MP_ML.tre"
    runner.get_raxml_tree(str(aln), str(out_ml), parse_model=False, root=True)
    assert out_ml.exists()

    # 2. Model optimization on multifurcating tree file with --threads 4.
    best_model = runner.get_best_model(str(poly_file), str(aln), opt_branches=False, model="GTR+G")
    assert best_model.startswith("GTR{")

    # 3. Tree likelihood evaluation on multifurcating tree file with --threads 4.
    ll_file = runner.get_tree_likelihood(str(poly_file), str(aln))
    assert np.isfinite(ll_file) and ll_file < 0.0

    # 4. Site likelihoods on multifurcating DendroPy Tree with --threads 4 (non-mutating).
    site_lls = runner.get_site_likelihoods(poly_tree, str(aln))
    assert site_lls.shape == (80,)
    assert np.isfinite(site_lls).all()
    assert float(np.sum(site_lls)) == pytest.approx(ll_file, abs=0.01)
    assert any(len(nd.child_nodes()) > 2 for nd in poly_tree.postorder_internal_node_iter())


# ---------------------------------------------------------------------------
# 2. Reassortment.py fixes: headers, aliases, extensions, normalized trees
# ---------------------------------------------------------------------------


def test_sanitize_analysis_label_and_collision_handling(tmp_path):
    assert sanitize_analysis_label("A/swine/IA/1(H3N2)/2018") == "A/swine/IA/1-H3N2-/2018"
    assert sanitize_analysis_label("A/swine/OH/4 (H3N2)") == "A/swine/OH/4-H3N2"
    assert sanitize_analysis_label("Iso A") == "Iso-A"
    assert sanitize_analysis_label("A_swine_Arkansas_A01678570_2018") == "A_swine_Arkansas_A01678570_2018"

    sanitized = sanitize_analysis_label("A/swine/NC/3:sub,a;b'c\"d[x](y)/2020")
    for illegal in " \t:;,()'\"[]":
        assert illegal not in sanitized
    assert "/" in sanitized

    with pytest.raises(ValueError, match="cannot be empty"):
        sanitize_analysis_label("() [] :;,")

    # Existing collision detection still catches distinct headers collapsing to the same analysis label.
    seq_file = tmp_path / "collide.fasta"
    _write_fasta(
        seq_file,
        [
            ("A/swine/IA/1(H3N2)/2018|HA|2018-01-01", "ACGT"),
            ("A/swine/IA/1[H3N2]/2018|HA|2018-01-01", "ACGA"),
        ],
    )
    with pytest.raises(ValueError, match="Duplicate isolate key"):
        load_segment_data(str(seq_file))


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_flu_parenthesized_headers_prepare_and_score_in_raxml(tmp_path):
    aln_dir = tmp_path / "alns"
    tree_dir = tmp_path / "trees"
    aln_dir.mkdir()
    tree_dir.mkdir()

    raw_isolates = [
        "A/swine/IA/1(H3N2)/2018",
        "A/swine/MN/2(H3N2)/2019",
        "A/swine/NC/3(H1N2)/2020",
        "A/swine/OH/4(H3N2)/2021",
    ]
    seqs = [
        "ACGT" * 20 + "AAAA" * 5,
        "ACGT" * 20 + "AAAC" * 5,
        "ACGT" * 20 + "TTTT" * 5,
        "ACGT" * 20 + "TTTG" * 5,
    ]
    seg1 = aln_dir / "HA.fasta"
    seg2 = aln_dir / "NA.fasta"
    _write_fasta(seg1, [(f"{iso}|HA|2020-01-01", s) for iso, s in zip(raw_isolates, seqs)])
    _write_fasta(seg2, [(f"{iso}|NA|2020-01-01", s) for iso, s in zip(raw_isolates, seqs)])

    # TreeTime/IQ-TREE trees labeled by quoted isolate_key (not full pipe header) with .nwk & polytomy.
    quoted = [f"'{iso}'" for iso in raw_isolates]
    t1 = tree_dir / "HA.nwk"
    t2 = tree_dir / "NA.treefile"
    t1.write_text(f"({quoted[0]}:0.05,{quoted[1]}:0.05,{quoted[2]}:0.05,{quoted[3]}:0.05);\n")
    t2.write_text(f"(({quoted[0]}:0.05,{quoted[1]}:0.05):0.05,({quoted[2]}:0.05,{quoted[3]}:0.05):0.05);\n")

    assert Path(find_matching_tree(str(seg1), str(tree_dir))).name == "HA.nwk"
    assert Path(find_matching_tree(str(seg2), str(tree_dir))).name == "NA.treefile"

    prepared = prepare_analysis_inputs(
        [str(seg1), str(seg2)],
        [str(t1), str(t2)],
        str(tmp_path / "out"),
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
    )
    assert len(prepared.common_isolates) == 4
    assert all("(" not in lbl and ")" not in lbl for lbl in prepared.common_isolates)

    # Normalized tree 1 had its polytomy resolved cleanly to binary and scores in RAxML-NG v2!
    norm_t1 = _tree(Path(prepared.tree_files[0]).read_text())
    assert all(len(nd.child_nodes()) == 2 for nd in norm_t1.postorder_internal_node_iter())

    runner = RAxMLRunner(temp_dir=str(tmp_path / "raxml_work"), threads=4, model="JC")
    ll = runner.get_tree_likelihood(prepared.tree_files[0], prepared.seq_files[0])
    assert np.isfinite(ll) and ll < 0.0


def test_identities_by_tree_label_secondary_aliases_and_priority(tmp_path):
    # Case 1: Whitespace-truncated record.id, isolate_key, and analysis_label all resolve cleanly.
    seq1 = tmp_path / "seg1.fasta"
    _write_fasta(
        seq1,
        [
            ("Iso_1 extra description text", "AAAA"),
            ("Iso_2 extra description text", "CCCC"),
        ],
    )
    data1 = load_segment_data(str(seq1))
    assert data1.identities_by_tree_label["Iso_1"].full_label == "Iso_1 extra description text"
    assert data1.identities_by_tree_label["Iso_2"].full_label == "Iso_2 extra description text"
    assert (
        data1.identities_by_tree_label["Iso_1-extra-description-text"].full_label
        == "Iso_1 extra description text"
    )

    # Case 2: Pipe-delimited headers where record.id is ambiguous ("Iso") across records must NOT fail,
    # while unambiguous isolate_key and analysis_label resolve properly.
    seq2 = tmp_path / "seg2.fasta"
    _write_fasta(
        seq2,
        [
            ("Iso A|HA|2020-01-01", "AAAA"),
            ("Iso B|HA|2020-01-08", "CCCC"),
        ],
    )
    data2 = load_segment_data(str(seq2))
    assert "Iso" not in data2.identities_by_tree_label
    assert data2.identities_by_tree_label["Iso A"].analysis_label == "Iso-A"
    assert data2.identities_by_tree_label["Iso-A"].analysis_label == "Iso-A"
    assert data2.identities_by_tree_label["Iso B"].analysis_label == "Iso-B"

    # Case 3: Exact full-label match is never overridden by another record's secondary alias.
    # Record 1 has full_label == "SharedID"; record 2 has record.id == "SharedID" and distinct isolate_key.
    seq3 = tmp_path / "seg3.fasta"
    _write_fasta(
        seq3,
        [
            ("SharedID", "AAAA"),
            ("SharedID suffix|Iso2", "CCCC"),
        ],
    )
    data3 = load_segment_data(str(seq3), isolate_field=0)
    assert data3.identities_by_tree_label["SharedID"].full_label == "SharedID"


def test_find_matching_tree_extensions_priority_and_delimiter_bounds(tmp_path):
    tree_dir = tmp_path / "trees"
    tree_dir.mkdir()

    # Supports .nwk, .newick, .tree, .treefile, and .tre.
    (tree_dir / "PB2.nwk").write_text("(A:1,B:1);\n")
    (tree_dir / "PB1.newick").write_text("(A:1,B:1);\n")
    (tree_dir / "PA.tree").write_text("(A:1,B:1);\n")
    (tree_dir / "HA.fasta.treefile").write_text("(A:1,B:1);\n")
    (tree_dir / "NA_ML.nwk").write_text("(A:1,B:1);\n")
    (tree_dir / "NA-prefix.tre").write_text("(A:1,B:1);\n")
    (tree_dir / "seg10.nwk").write_text("(A:1,B:1);\n")
    (tree_dir / "seg1a.treefile").write_text("(A:1,B:1);\n")

    assert Path(find_matching_tree("PB2.fasta", str(tree_dir))).name == "PB2.nwk"
    assert Path(find_matching_tree("PB1.fasta", str(tree_dir))).name == "PB1.newick"
    assert Path(find_matching_tree("PA.fasta", str(tree_dir))).name == "PA.tree"
    assert Path(find_matching_tree("HA.fasta", str(tree_dir))).name == "HA.fasta.treefile"
    # *_ML.nwk beats prefix fallback NA-prefix.tre.
    assert Path(find_matching_tree("NA.fasta", str(tree_dir))).name == "NA_ML.nwk"
    # Delimiter bounds prevent seg1 from matching seg10.nwk or seg1a.treefile.
    assert find_matching_tree("seg1.fasta", str(tree_dir)) is None
    (tree_dir / "seg1-timetree.nwk").write_text("(A:1,B:1);\n")
    assert Path(find_matching_tree("seg1.fasta", str(tree_dir))).name == "seg1-timetree.nwk"


def test_write_normalized_tree_unquotes_underscores_and_resolves_polytomies(tmp_path):
    aln = tmp_path / "MP.fasta"
    tre = tmp_path / "MP.nwk"
    labels = ["A_swine_IA_1", "A_swine_MN_2", "A_swine_NC_3", "A_swine_OH_4"]
    _write_fasta(aln, [(f"{lbl}|MP|2020-01-01", "ACGT") for lbl in labels])
    tre.write_text(f"({labels[2]}:0.1,{labels[0]}:0.2,{labels[3]}:0.3,{labels[1]}:0.4);\n")

    prepared = prepare_analysis_inputs(
        [str(aln)],
        [str(tre)],
        str(tmp_path / "out"),
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
    )
    out_nwk = Path(prepared.tree_files[0]).read_text()
    for lbl in labels:
        assert lbl in out_nwk
        assert f"'{lbl}'" not in out_nwk

    parsed = _tree(out_nwk)
    assert all(len(nd.child_nodes()) == 2 for nd in parsed.postorder_internal_node_iter())


# ---------------------------------------------------------------------------
# 3. scripts/run_arg_analysis.py fixes
# ---------------------------------------------------------------------------


def test_reassortment_rate_bounds_and_clock_derived_initial_rate():
    assert RunArgAnalysis.DEFAULT_REASSORTMENT_RATE_UPPER_PER_DIVERGENCE == 500.0

    # Divergence reassortment without clock_rate uses upper=500.0 and default initial 0.1.
    args_no_clock = SimpleNamespace(
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
        tree_time_unit="divergence",
        rec_rate=None,
        rec_rate_lower=None,
        rec_rate_upper=None,
        generation_time_days=3.0,
        clock_rate=None,
    )
    init_rate, bounds = RunArgAnalysis.resolve_rate_configuration(args_no_clock)
    assert init_rate == pytest.approx(0.1)
    assert bounds == (0.0, 500.0)

    # With flu clock_rate=0.003 and no explicit --rec-rate, initial rate is derived from 0.1 / 0.003.
    args_flu_clock = SimpleNamespace(
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
        tree_time_unit="divergence",
        rec_rate=None,
        rec_rate_lower=None,
        rec_rate_upper=None,
        generation_time_days=3.0,
        clock_rate=0.003,
    )
    init_flu, bounds_flu = RunArgAnalysis.resolve_rate_configuration(args_flu_clock)
    assert init_flu == pytest.approx(0.1 / 0.003)
    assert bounds_flu == (0.0, 500.0)

    # Very small clock rate clamps cleanly inside upper bound.
    args_tiny_clock = SimpleNamespace(
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
        tree_time_unit="divergence",
        rec_rate=None,
        rec_rate_lower=None,
        rec_rate_upper=None,
        generation_time_days=3.0,
        clock_rate=1e-6,
    )
    init_clamped, _ = RunArgAnalysis.resolve_rate_configuration(args_tiny_clock)
    assert init_clamped == pytest.approx(500.0)

    # Explicit --rec-rate is never overridden by clock_rate.
    args_explicit = SimpleNamespace(
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
        tree_time_unit="divergence",
        rec_rate=2.5,
        rec_rate_lower=None,
        rec_rate_upper=None,
        generation_time_days=3.0,
        clock_rate=0.003,
    )
    init_explicit, _ = RunArgAnalysis.resolve_rate_configuration(args_explicit)
    assert init_explicit == pytest.approx(2.5)

    # Recombination mode defaults are completely unchanged.
    args_recomb = SimpleNamespace(
        analysis_mode=ANALYSIS_MODE_RECOMBINATION,
        tree_time_unit="divergence",
        rec_rate=None,
        rec_rate_lower=None,
        rec_rate_upper=None,
        generation_time_days=3.0,
        clock_rate=0.003,
    )
    rec_init, rec_bounds = RunArgAnalysis.resolve_rate_configuration(args_recomb)
    assert rec_init == pytest.approx(1e-4)
    assert rec_bounds == (0.0, 0.01)


def test_apply_order_invariant_rate_estimate_whole_genome_per_boundary_and_zero_events(tmp_path, caplog):
    # 8 flu-like segments with varying tree lengths (6 equal edges of L/6 -> tree.length() == L).
    lengths = [48.0, 50.0, 51.0, 52.0, 53.0, 54.0, 56.0, 58.0]
    trees_fwd = [_tree(f"((A:{L/6},B:{L/6}):{L/6},(C:{L/6},D:{L/6}):{L/6});") for L in lengths]
    trees_rev = list(reversed(trees_fwd))
    expected_mean_len = float(np.mean(lengths))
    expected_obs = 1.0 - 2.0 ** (1 - 8)
    expected_genome_exp = expected_obs * expected_mean_len
    expected_bnd_exp = 7.0 * expected_mean_len

    scar_fwd = BoundarySCAR(0.1, [[0]], 1.0, 800, [100 * i for i in range(1, 8)], bounds=(0.0, 3.0))
    scar_rev = BoundarySCAR(0.1, [[0]], 1.0, 800, [100 * i for i in range(1, 8)], bounds=(0.0, 3.0))
    diag_fwd = {"estimate_status": "interior"}
    diag_rev = {"estimate_status": "interior"}

    rate_fwd = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_fwd,
        ts=object(),
        cluster_summary={"segment_set_event_count": 10},
        diagnostics=diag_fwd,
        mle_rate=0.5,
        argb=SimpleNamespace(last_clean_tree_path=trees_fwd),
    )
    rate_rev = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_rev,
        ts=object(),
        cluster_summary={"segment_set_event_count": 10},
        diagnostics=diag_rev,
        mle_rate=0.5,
        argb=SimpleNamespace(last_clean_tree_path=trees_rev),
    )

    assert rate_fwd == rate_rev
    assert diag_fwd["genome_exposure"] == diag_rev["genome_exposure"] == pytest.approx(expected_genome_exp)
    assert diag_fwd["recomb_exposure"] == diag_rev["recomb_exposure"] == pytest.approx(expected_bnd_exp)
    assert diag_fwd["estimated_genome_rate"] == pytest.approx(10.0 / expected_genome_exp)
    assert rate_fwd == pytest.approx(10.0 / expected_bnd_exp)
    assert diag_fwd["estimated_per_boundary_rate"] == pytest.approx(rate_fwd)
    assert diag_fwd["exposure_source"] == "clean_tree_path_genome"
    assert diag_fwd["rate_event_count"] == 10

    # Delegates to scar_model.compute_genome_exposure_from_trees when available.
    called_with = []

    class _ScarWithGenomeExposure(BoundarySCAR):
        def compute_genome_exposure_from_trees(self, trees, n_segments=None, use_coalre_observability=True):
            called_with.append((len(trees), n_segments))
            return expected_genome_exp

    scar_custom = _ScarWithGenomeExposure(0.1, [[0]], 1.0, 800, [100 * i for i in range(1, 8)], bounds=(0.0, 3.0))
    diag_custom = {}
    RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_custom,
        ts=object(),
        cluster_summary={"segment_set_event_count": 5},
        diagnostics=diag_custom,
        mle_rate=0.1,
        argb=SimpleNamespace(last_clean_tree_path=trees_fwd),
    )
    assert called_with == [(8, 8)]
    assert diag_custom["estimated_genome_rate"] == pytest.approx(5.0 / expected_genome_exp)

    # 0-event run STILL records canonical genome exposure and 0.0 rate (does NOT return None!).
    scar_zero = BoundarySCAR(0.1, [[0]], 1.0, 800, [100 * i for i in range(1, 8)], bounds=(0.0, 3.0))
    diag_zero = {"estimate_status": "hit_lower_bound"}
    rate_zero = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_zero,
        ts=object(),
        cluster_summary={"segment_set_event_count": 0},
        diagnostics=diag_zero,
        mle_rate=0.0,
        argb=SimpleNamespace(last_clean_tree_path=trees_fwd),
    )
    assert rate_zero == 0.0
    assert diag_zero["genome_exposure"] == pytest.approx(expected_genome_exp)
    assert diag_zero["recomb_exposure"] == pytest.approx(expected_bnd_exp)
    assert diag_zero["estimated_genome_rate"] == 0.0
    assert diag_zero["estimated_per_boundary_rate"] == 0.0
    assert diag_zero["rate_event_count"] == 0
    assert diag_zero["estimate_source"] == "segment_set_moment"

    # _finalize_and_write_diagnostics writes both whole-genome & per-boundary rates, logs
    # segment_set_event_count, and uses order-invariant event count/exposure in upper-bound hint.
    caplog.set_level(logging.INFO)
    args_stub = SimpleNamespace(
        tree_time_unit="time",
        generation_time_days=3.0,
        clock_rate=None,
        seed=12345,
        model="auto",
    )
    diag_clip = dict(diag_fwd)
    diag_clip["segment_set_event_count"] = 10
    diag_clip["estimate_status"] = "hit_upper_bound"
    diag_clip["likelihood_diagnostics"] = {
        "observed_recombination_events": 999,
        "recomb_exposure": 1.0,
    }
    diag_path = RunArgAnalysis._finalize_and_write_diagnostics(
        output_dir=str(tmp_path),
        args=args_stub,
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
        initial_rate=0.1,
        rate_bounds=(0.0, 0.02),
        rec_rate_est=0.02,
        n_recomb=99,
        ts=object(),
        seq_files=[f"seg{i}.fasta" for i in range(8)],
        segment_lengths=[100] * 8,
        boundary_positions=[100 * i for i in range(1, 8)],
        em_diagnostics=diag_clip,
        em_failed=False,
    )
    saved = json.loads(Path(diag_path).read_text())
    assert saved["estimated_rate"] == pytest.approx(0.02)
    assert saved["estimated_rate_units"] == "per_boundary_per_year"
    assert saved["estimated_genome_rate"] == pytest.approx(diag_fwd["estimated_genome_rate"])
    assert saved["estimated_genome_rate_units"] == "per_lineage_per_year"
    assert saved["estimated_genome_rate_per_year"] == pytest.approx(diag_fwd["estimated_genome_rate"])
    assert saved["estimated_per_boundary_rate"] == pytest.approx(0.02)
    assert "Reassortment events detected (segment-set): 10" in caplog.text
    assert "whole-genome" in caplog.text
    # Upper-bound hint uses 10 / expected_bnd_exp (~0.027), NOT 999 / 1.0!
    assert "999" not in caplog.text
    assert "--rec-rate-upper" in caplog.text


def test_apply_order_invariant_rate_estimate_k2_bounds_single_segment_arg_fallback_and_mle_log(caplog):
    # 1. K = 2 near upper bound: bounds=(0.0, 3.0), L=1.0, k=2 -> per_boundary_rate=2.0 (interior),
    #    genome_exposure = 0.5 * 1.0 = 0.5 -> genome_rate = 4.0 MUST NOT clip at 3.0!
    t_unit = _tree("((A:0.2,B:0.2):0.1,(C:0.2,D:0.2):0.1);")  # length == 1.0
    assert t_unit.length() == pytest.approx(1.0)
    scar_k2 = BoundarySCAR(0.1, [[0]], 1.0, 200, [100], bounds=(0.0, 3.0))
    diag_k2 = {"estimate_status": "interior", "scar_mle_rate": 0.95}
    caplog.clear()
    caplog.set_level(logging.INFO)
    rate_k2 = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_k2,
        ts=object(),
        cluster_summary={"segment_set_event_count": 2},
        diagnostics=diag_k2,
        mle_rate=0.238,  # simulated overwritten moment rate from run_EM
        argb=SimpleNamespace(last_clean_tree_path=[t_unit, t_unit]),
    )
    assert rate_k2 == pytest.approx(2.0)
    assert diag_k2["estimate_status"] == "interior"
    assert diag_k2["estimated_genome_rate"] == pytest.approx(4.0)
    assert diag_k2["scar_mle_rate"] == pytest.approx(0.95)
    # Log must report actual scar_mle_rate (0.95), NOT the overwritten mle_rate arg (0.238).
    assert "ARG-based MLE was 0.95" in caplog.text
    assert "0.238" not in caplog.text

    # Above upper bound for K = 2 (k=4, L=1.0): both per-boundary (3.0) and genome (6.0) clip together.
    diag_k2_hi = {}
    rate_k2_hi = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_k2,
        ts=object(),
        cluster_summary={"segment_set_event_count": 4},
        diagnostics=diag_k2_hi,
        mle_rate=0.95,
        argb=SimpleNamespace(last_clean_tree_path=[t_unit, t_unit]),
    )
    assert rate_k2_hi == pytest.approx(3.0)
    assert diag_k2_hi["estimated_genome_rate"] == pytest.approx(6.0)
    assert diag_k2_hi["estimate_status"] == "hit_upper_bound"

    # 2. Single-segment clean_tree_path (n_segments=1): obs_factor == 0 -> returns None safely.
    diag_single = {}
    rate_single = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_k2,
        ts=object(),
        cluster_summary={"segment_set_event_count": 0},
        diagnostics=diag_single,
        mle_rate=0.1,
        argb=SimpleNamespace(last_clean_tree_path=[t_unit]),
    )
    assert rate_single is None

    # 3. Fallback when clean_tree_path is None (uses ts via scar_model.compute_recomb_exposure).
    class _ScarWithArgExposure(BoundarySCAR):
        def compute_recomb_exposure(self, _ts):
            return 1.0  # K = 2 -> mean_len = 1.0, genome_exp = 0.5

    scar_fb = _ScarWithArgExposure(0.1, [[0]], 1.0, 200, [100], bounds=(0.0, 3.0))
    diag_fb = {}
    rate_fb = RunArgAnalysis.apply_order_invariant_rate_estimate(
        scar_fb,
        ts=object(),
        cluster_summary={"segment_set_event_count": 2},
        diagnostics=diag_fb,
        mle_rate=0.5,
        argb=SimpleNamespace(last_clean_tree_path=None),
    )
    assert rate_fb == pytest.approx(2.0)
    assert diag_fb["exposure_source"] == "reported_arg"
    assert diag_fb["estimated_genome_rate"] == pytest.approx(4.0)
    assert diag_fb["estimate_status"] == "interior"


@pytest.mark.parametrize("unit", ["dated", "generations"])
def test_dated_and_generations_without_trees_fail_fast_unless_preflight_only(tmp_path, monkeypatch, unit):
    aln_dir = tmp_path / "alns"
    aln_dir.mkdir()
    _write_fasta(aln_dir / "HA.fasta", [("A", "ACGTACGT"), ("B", "ACGTTCGT"), ("C", "TGGTACGT"), ("D", "TGGTTCGT")])
    _write_fasta(aln_dir / "NA.fasta", [("A", "TTTTAAAA"), ("B", "TTTTAAAC"), ("C", "GGGGAAAA"), ("D", "GGGGAAAC")])

    infer_called = []
    monkeypatch.setattr(RunArgAnalysis, "infer_ml_trees", lambda *a, **kw: infer_called.append(True))

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--output", str(tmp_path / f"out_fail_{unit}"),
            "--analysis-mode", "reassortment",
            "--tree-time-unit", unit,
            "--skip-em",
        ],
    )
    with pytest.raises(ValueError, match="requires pre-computed time-calibrated trees"):
        RunArgAnalysis.main()
    assert infer_called == []

    # With --preflight-only, omitting --trees is allowed cleanly.
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--output", str(tmp_path / f"out_preflight_{unit}"),
            "--analysis-mode", "reassortment",
            "--tree-time-unit", unit,
            "--preflight-only",
        ],
    )
    out_dir = Path(RunArgAnalysis.main())
    assert (out_dir / "preflight_report.json").exists()
    assert infer_called == []


def test_dated_reassortment_clock_rate_guard_independent_segments_and_max_sample_size(tmp_path, monkeypatch):
    aln_dir = tmp_path / "alns"
    tree_dir = tmp_path / "trees"
    aln_dir.mkdir()
    tree_dir.mkdir()
    _write_fasta(aln_dir / "HA.fasta", [("A", "ACGTACGT"), ("B", "ACGTTCGT"), ("C", "TGGTACGT"), ("D", "TGGTTCGT")])
    _write_fasta(aln_dir / "NA.fasta", [("A", "TTTTAAAA"), ("B", "TTTTAAAC"), ("C", "GGGGAAAA"), ("D", "GGGGAAAC")])
    (tree_dir / "HA.nwk").write_text("((A:1.0,B:1.0):2.0,(C:1.5,D:1.5):1.5);\n")
    (tree_dir / "NA.nwk").write_text("((A:1.0,B:1.0):2.0,(C:1.5,D:1.5):1.5);\n")

    captured = {}

    class _SpyReconciler:
        def __init__(self, raxml, **kwargs):
            captured["reconciler_kwargs"] = dict(kwargs)

    class _SpyARGBuilder:
        def __init__(self, reconciler, raxml, **kwargs):
            captured["argb_kwargs"] = dict(kwargs)

    def _spy_fit(raxml, ref, seq_files, temp_dir, tree_time_unit="divergence", clock_rate=None):
        captured["fit_clock_rate"] = clock_rate
        return raxml.model

    monkeypatch.setattr(RunArgAnalysis, "Reconciler", _SpyReconciler)
    monkeypatch.setattr(RunArgAnalysis, "ARGBuilder", _SpyARGBuilder)
    monkeypatch.setattr(RunArgAnalysis, "fit_substitution_model", _spy_fit)
    monkeypatch.setattr(RunArgAnalysis, "reconstruct_arg_basic", lambda *a, **kw: ([], []))

    # 1. Dated reassortment with --clock-rate 0.003 and --beam-width 16:
    #    - raxml_clock_rate must stay None (use per-segment estimate_tree_clock_scale)
    #    - independent_segments=True passed to both Reconciler and ARGBuilder
    #    - max_sample_size=16 passed to ARGBuilder
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(tmp_path / "out_reassort"),
            "--analysis-mode", "reassortment",
            "--tree-time-unit", "dated",
            "--clock-rate", "0.003",
            "--beam-width", "16",
            "--skip-em",
        ],
    )
    RunArgAnalysis.main()
    assert captured["fit_clock_rate"] is None
    assert captured["reconciler_kwargs"]["clock_rate"] is None
    assert captured["reconciler_kwargs"]["independent_segments"] is True
    assert captured["argb_kwargs"]["clock_rate"] is None
    assert captured["argb_kwargs"]["independent_segments"] is True
    assert captured["argb_kwargs"]["max_sample_size"] == 16

    # 2. Default --beam-width (256) caps ARGBuilder max_sample_size at 16 while preserving
    #    Reconciler's beam_width=256 (avoiding 256x256 trellis explosion).
    captured.clear()
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(tmp_path / "out_reassort_default_bw"),
            "--analysis-mode", "reassortment",
            "--tree-time-unit", "dated",
            "--skip-em",
        ],
    )
    RunArgAnalysis.main()
    assert captured["reconciler_kwargs"]["beam_width"] == 256
    assert captured["argb_kwargs"]["max_sample_size"] == RunArgAnalysis.MAX_REASSORTMENT_TRELLIS_SAMPLE_SIZE
    assert captured["argb_kwargs"]["max_sample_size"] <= 16

    # 3. Explicit small --beam-width (e.g. 12) propagates without exceeding the cap.
    captured.clear()
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(tmp_path / "out_reassort_bw12"),
            "--analysis-mode", "reassortment",
            "--tree-time-unit", "dated",
            "--beam-width", "12",
            "--skip-em",
        ],
    )
    RunArgAnalysis.main()
    assert captured["argb_kwargs"]["max_sample_size"] == 12

    # 4. Dated recombination with --clock-rate 0.003 remains 100% unchanged.
    captured.clear()
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(tmp_path / "out_recomb"),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "dated",
            "--clock-rate", "0.003",
            "--beam-width", "16",
            "--skip-em",
        ],
    )
    RunArgAnalysis.main()
    assert captured["fit_clock_rate"] == pytest.approx(0.003)
    assert captured["reconciler_kwargs"]["clock_rate"] == pytest.approx(0.003)
    assert "independent_segments" not in captured["reconciler_kwargs"]
    assert captured["argb_kwargs"]["clock_rate"] == pytest.approx(0.003)
    assert "independent_segments" not in captured["argb_kwargs"]
    assert "max_sample_size" not in captured["argb_kwargs"]


def test_custom_alignments_without_trees_no_spurious_warnings_and_reassort_overlap_check(
    tmp_path, monkeypatch, caplog
):
    aln_dir = tmp_path / "custom_flu_alns"
    aln_dir.mkdir()
    # Mixed-case filenames (would trigger recombination ASCII-order warning) AND duplicated
    # sequence across two segments with segment-specific FASTA headers (only detectable AFTER
    # prepare_analysis_inputs normalizes headers to shared isolate IDs!).
    dup_seq_a = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    dup_seq_b = "ACGTACGTACGTACGTACGTACGTACGTACGA"
    _write_fasta(
        aln_dir / "HA.fasta",
        [("Iso1|HA|2020-01-01", dup_seq_a), ("Iso2|HA|2020-01-02", dup_seq_b)],
    )
    _write_fasta(
        aln_dir / "ha_dup.fasta",
        [("Iso1|HA_DUP|2020-01-01", dup_seq_a), ("Iso2|HA_DUP|2020-01-02", dup_seq_b)],
    )

    caplog.set_level(logging.WARNING)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--output", str(tmp_path / "out_custom_no_trees"),
            "--analysis-mode", "reassortment",
            "--preflight-only",
        ],
    )
    out_dir = Path(RunArgAnalysis.main())
    warnings_text = "\n".join(rec.getMessage() for rec in caplog.records if rec.levelno == logging.WARNING)

    # Must NOT look up repo TestFiles/trees and emit bogus "No matching tree found" warnings.
    assert "No matching tree found" not in warnings_text
    # Must NOT emit recombination-only 5'->3' ASCII-order warning in reassortment mode.
    assert "5'->3'" not in warnings_text
    assert "ASCII vs case-insensitive" not in warnings_text
    # Duplicate segment check DID run on normalized seq_files and caught identical segments!
    assert "identical ungapped sequences" in warnings_text
    report = json.loads((out_dir / "preflight_report.json").read_text())
    assert any("Drop one of the duplicate segment files" in n for n in report["data_prep_recommendations"])


def test_reassortment_preflight_flags_mp_ns_like_segments_leaving_recombination_unchanged(tmp_path):
    aln_dir = tmp_path / "flu_preflight_alns"
    tree_dir = tmp_path / "flu_preflight_trees"
    aln_dir.mkdir()
    tree_dir.mkdir()

    # 20 taxa (18 internal branches):
    # - HA: 40 PI sites -> PI/br = 2.22, 0% <=1e-6 branches (well-resolved)
    # - MP: 14 PI sites -> PI/br = 0.78 (in [0.5, 1.0)), 45% <=1e-6 branches (in [40%, 65%))
    taxa = [f"T{i:02d}" for i in range(1, 21)]
    ha_records = []
    mp_records = []
    for idx, tx in enumerate(taxa):
        ha = ["A"] * 120
        mp = ["A"] * 80
        for bit in range(4):
            if (idx >> bit) & 1:
                for p in range(bit * 10, (bit + 1) * 10):
                    ha[p] = "G"
        # Give MP exactly 14 parsimony-informative sites (sites 0..13 split taxa into two halves).
        if idx >= 10:
            for p in range(14):
                mp[p] = "C"
        # Unique singleton site per taxon so all 20 sequences are distinct (no duplicate warning).
        ha[60 + idx] = "T"
        mp[40 + idx] = "T"
        ha_records.append((tx, "".join(ha)))
        mp_records.append((tx, "".join(mp)))

    ha_seq = aln_dir / "HA.fasta"
    mp_seq = aln_dir / "MP.fasta"
    _write_fasta(ha_seq, ha_records)
    _write_fasta(mp_seq, mp_records)

    # Equal total tree lengths (ratio ~ 1.0) so only low-signal thresholds distinguish modes.
    def _ladder_with_zero_fraction(n_zero_edges):
        # 20 taxa -> 38 edges in a rooted binary tree. Set first n_zero_edges tip/internal edges to 1e-7.
        edge_idx = 0

        def _bl():
            nonlocal edge_idx
            edge_idx += 1
            return 1e-7 if edge_idx <= n_zero_edges else 0.1

        cur = f"({taxa[0]}:{_bl()},{taxa[1]}:{_bl()})"
        for tx in taxa[2:]:
            cur = f"({cur}:{_bl()},{tx}:{_bl()})"
        return cur + ";\n"

    ha_tree = tree_dir / "HA.tre"
    mp_tree = tree_dir / "MP.tre"
    ha_tree.write_text(_ladder_with_zero_fraction(0))
    mp_tree.write_text(_ladder_with_zero_fraction(18))  # 18/38 = 47.4% <= 1e-6 (between 40% and 65%)

    default_args = SimpleNamespace(
        beam_mode="likelihood",
        beam_width=256,
        min_alt_logl_gain=0.0,
        trellis_opt_branches=False,
        deduplicate_exact=False,
    )

    # Reassortment mode flags MP (PI/br=0.78 < 1.0 and 47.4% >= 40%) and recommends all 4 flags.
    reassort_report = RunArgAnalysis.run_preflight_checks(
        [str(ha_seq), str(mp_seq)],
        [str(ha_tree), str(mp_tree)],
        default_args,
        analysis_mode=ANALYSIS_MODE_REASSORTMENT,
        tree_time_unit="divergence",
        raxml_threads=1,
    )
    assert "--beam-mode pareto" in reassort_report["recommended_flags"]
    assert "--beam-width 16" in reassort_report["recommended_flags"]
    assert "--min-alt-logl-gain 2.0" in reassort_report["recommended_flags"]
    assert "--trellis-opt-branches" in reassort_report["recommended_flags"]
    assert reassort_report["recommended_flags"].count("--trellis-opt-branches") == 1
    assert any("MP" in w for w in reassort_report["warnings"])

    # Recombination mode keeps original thresholds (< 0.5 PI/br and >= 65% <=1e-6), so MP is NOT flagged
    # (use dated unit to isolate low_signal_segs from tree_length_ratio).
    recomb_report = RunArgAnalysis.run_preflight_checks(
        [str(ha_seq), str(mp_seq)],
        [str(ha_tree), str(mp_tree)],
        default_args,
        analysis_mode=ANALYSIS_MODE_RECOMBINATION,
        tree_time_unit="dated",
        raxml_threads=1,
    )
    assert recomb_report["recommended_flags"] == []
    assert recomb_report["warnings"] == []
