"""Tests for RAxMLRunner, SPRTester, espalier CLI, run_arg_analysis CLI, and packaging fixes."""

import concurrent.futures
import json
import logging
import os
import stat
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import click
from click.testing import CliRunner
import dendropy
import numpy as np
import pytest
import tskit

from Espalier import MAF
from Espalier import RAxML as RAxMLModule
from Espalier import SPRTester as SPRTesterModule
from Espalier import espalier as espalier_cli
from Espalier.ARGNodeTypes import RECOMBINANT_FLAG
from Espalier.RAxML import RAxMLRunner
from Espalier.Reassortment import find_matching_tree
from Espalier.Reconciler import ReconciledTree
from Espalier.SPRTester import SPRTester
from Espalier.tests.conftest import REPO_ROOT, has_raxml
import scripts.run_arg_analysis as RunArgAnalysis


def _tree(newick, namespace=None):
    ns = namespace if namespace is not None else dendropy.TaxonNamespace()
    return dendropy.Tree.get(
        data=newick,
        schema="newick",
        rooting="force-rooted",
        taxon_namespace=ns,
        preserve_underscores=True,
    )


def _write_synthetic_two_segment_dataset(base_dir: Path, dated: bool = False):
    """Create a small, fast 6-taxon 2-segment dataset with one clear SPR discordance."""
    aln_dir = base_dir / "alignments"
    tree_dir = base_dir / "trees"
    aln_dir.mkdir(parents=True, exist_ok=True)
    tree_dir.mkdir(parents=True, exist_ok=True)

    backbone = "ACGT" * 15  # 60 bp shared conserved backbone
    seg1_fasta = aln_dir / "seg1.fasta"
    seg2_fasta = aln_dir / "seg2.fasta"

    # Segment 1 groups (A, B, F) vs (C, D, E); segment 2 moves F to sister of (D, E).
    seg1_fasta.write_text(
        f">tax_A\n{'A' * 20 + 'C' * 10 + backbone}\n"
        f">tax_B\n{'A' * 20 + 'C' * 10 + backbone}\n"
        f">tax_F\n{'A' * 20 + 'G' * 10 + backbone}\n"
        f">tax_C\n{'T' * 20 + 'G' * 10 + backbone}\n"
        f">tax_D\n{'T' * 20 + 'T' * 10 + backbone}\n"
        f">tax_E\n{'T' * 20 + 'T' * 10 + backbone}\n"
    )
    seg2_fasta.write_text(
        f">tax_A\n{'A' * 20 + 'C' * 10 + backbone}\n"
        f">tax_B\n{'A' * 20 + 'C' * 10 + backbone}\n"
        f">tax_C\n{'T' * 20 + 'G' * 10 + backbone}\n"
        f">tax_D\n{'T' * 20 + 'T' * 10 + backbone}\n"
        f">tax_E\n{'T' * 20 + 'T' * 10 + backbone}\n"
        f">tax_F\n{'T' * 20 + 'T' * 10 + backbone}\n"
    )

    if dated:
        # Heterochronous dated trees in years (root at 10.0 years before most recent tip):
        # tax_A, tax_B at age 0.0; tax_F at age 2.0; tax_C at age 4.0; tax_D, tax_E at age 1.0.
        t1 = "(((tax_A:3.0,tax_B:3.0):3.0,tax_F:4.0):4.0,(tax_C:3.0,(tax_D:4.0,tax_E:4.0):2.0):3.0);\n"
        t2 = "((tax_A:3.0,tax_B:3.0):7.0,(tax_C:3.0,((tax_D:4.0,tax_E:4.0):1.0,tax_F:4.0):1.0):3.0);\n"
    else:
        t1 = "(((tax_A:0.05,tax_B:0.05):0.05,tax_F:0.10):0.05,(tax_C:0.10,(tax_D:0.05,tax_E:0.05):0.05):0.05);\n"
        t2 = "((tax_A:0.05,tax_B:0.05):0.10,(tax_C:0.10,((tax_D:0.05,tax_E:0.05):0.05,tax_F:0.10):0.05):0.05);\n"

    (tree_dir / "seg1.tre").write_text(t1)
    (tree_dir / "seg2.tre").write_text(t2)
    return aln_dir, tree_dir


# ---------------------------------------------------------------------------
# 1. Espalier CLI (Espalier/espalier.py) tests
# ---------------------------------------------------------------------------


def test_cli_maf_and_spr_preserve_underscores(tmp_path):
    t1 = tmp_path / "t1.tre"
    t2 = tmp_path / "t2.tre"
    t1.write_text("(((sample_A_1:0.1,sample_B_2:0.1):0.1,sample_F_6:0.2):0.1,(sample_C_3:0.2,(sample_D_4:0.1,sample_E_5:0.1):0.1):0.1);\n")
    t2.write_text("((sample_A_1:0.1,sample_B_2:0.1):0.2,(sample_C_3:0.2,((sample_D_4:0.1,sample_E_5:0.1):0.1,sample_F_6:0.2):0.1):0.1);\n")

    runner = CliRunner()

    maf_out = tmp_path / "maf_out.tre"
    maf_res = runner.invoke(espalier_cli.main, ["maf", str(t1), str(t2), str(maf_out)])
    assert maf_res.exit_code == 0, maf_res.output
    maf_text = maf_out.read_text()
    for label in ("sample_A_1", "sample_B_2", "sample_C_3", "sample_D_4", "sample_E_5", "sample_F_6"):
        assert label in maf_text
        assert label.replace("_", " ") not in maf_text

    spr_res = runner.invoke(espalier_cli.main, ["spr", str(t1), str(t2)])
    assert spr_res.exit_code == 0, spr_res.output
    assert "SPR distance = 1" in spr_res.output


def test_cli_reconcile_exposes_beam_options_and_cleans_default_temp_dir(tmp_path, monkeypatch):
    t1 = tmp_path / "t1.tre"
    t2 = tmp_path / "t2.tre"
    seq = tmp_path / "seqs.fasta"
    t1.write_text("((sample_A:0.1,sample_B:0.1):0.1,(sample_C:0.1,sample_D:0.1):0.1);\n")
    t2.write_text("((sample_A:0.1,sample_C:0.1):0.1,(sample_B:0.1,sample_D:0.1):0.1);\n")
    seq.write_text(">sample_A\nAAAA\n>sample_B\nAAAA\n>sample_C\nTTTT\n>sample_D\nTTTT\n")

    # Verify default temp_dir option is NOT evaluated at import time.
    temp_param = next(p for p in espalier_cli.reconcile.params if p.name == "temp_dir")
    assert temp_param.default is None

    runner = CliRunner()
    help_res = runner.invoke(espalier_cli.main, ["reconcile", "--help"])
    assert help_res.exit_code == 0
    assert "--beam-mode" in help_res.output
    assert "--min-alt-logl-gain" in help_res.output

    captured = {}

    class _FakeReconciler:
        def __init__(self, raxml, **kwargs):
            captured["raxml_temp_dir"] = raxml.temp_dir
            captured["kwargs"] = kwargs

        def __call__(self, tree1, tree2, forest, seq_file):
            captured["temp_exists_during_call"] = os.path.isdir(captured["kwargs"]["temp_dir"])
            return [
                ReconciledTree(tree=tree1, like=-50.0),
                ReconciledTree(tree=tree2, like=-40.0),
            ]

    monkeypatch.setattr(espalier_cli, "Reconciler", _FakeReconciler)

    out_file = tmp_path / "reconciled.tre"
    res = runner.invoke(
        espalier_cli.main,
        [
            "reconcile",
            str(t1),
            str(t2),
            str(seq),
            str(out_file),
            "--best",
            "--beam-mode",
            "pareto",
            "--min-alt-logl-gain",
            "2.5",
            "--beam_width",
            "64",
            "--max_search_nodes",
            "500",
            "--tree_units",
            "dated",
        ],
    )
    assert res.exit_code == 0, res.output
    assert captured["kwargs"]["beam_mode"] == "pareto"
    assert captured["kwargs"]["min_alt_logl_gain"] == pytest.approx(2.5)
    assert captured["kwargs"]["beam_width"] == 64
    assert captured["kwargs"]["max_search_nodes"] == 500
    assert captured["kwargs"]["tree_units"] == "dated"
    assert captured["temp_exists_during_call"] is True

    used_temp = captured["kwargs"]["temp_dir"]
    assert ":" not in os.path.basename(used_temp)
    assert not os.path.exists(used_temp), "Default temp_dir should be cleaned up after reconcile()"

    out_text = out_file.read_text()
    assert "sample_A" in out_text
    assert "sample A" not in out_text

    # Explicit --temp_dir must NOT be deleted.
    explicit_temp = tmp_path / "user_temp"
    res2 = runner.invoke(
        espalier_cli.main,
        ["reconcile", str(t1), str(t2), str(seq), "--temp_dir", str(explicit_temp)],
    )
    assert res2.exit_code == 0, res2.output
    assert explicit_temp.is_dir()


def test_cli_reconcile_empty_result_exits_cleanly_and_cleans_temp_dir(tmp_path, monkeypatch):
    t1 = tmp_path / "t1.tre"
    t2 = tmp_path / "t2.tre"
    seq = tmp_path / "seqs.fasta"
    t1.write_text("((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);\n")
    t2.write_text("((A:0.1,C:0.1):0.1,(B:0.1,D:0.1):0.1);\n")
    seq.write_text(">A\nAAAA\n>B\nAAAA\n>C\nTTTT\n>D\nTTTT\n")

    seen = {}

    class _EmptyReconciler:
        def __init__(self, raxml, **kwargs):
            seen["temp_dir"] = kwargs["temp_dir"]

        def __call__(self, tree1, tree2, forest, seq_file):
            return []

    monkeypatch.setattr(espalier_cli, "Reconciler", _EmptyReconciler)

    runner = CliRunner()
    res = runner.invoke(espalier_cli.main, ["reconcile", str(t1), str(t2), str(seq), "--best"])
    assert res.exit_code != 0
    assert "No reconciled trees were produced" in res.output
    assert "IndexError" not in res.output
    assert not os.path.exists(seen["temp_dir"])


# ---------------------------------------------------------------------------
# 2. RAxML.py tests
# ---------------------------------------------------------------------------


def test_raxml_preserves_monkeypatch_sentinels_and_default_precision():
    assert RAxMLModule._ORIG_GET_SITE_LIKELIHOODS is RAxMLRunner.get_site_likelihoods
    assert RAxMLModule._ORIG_GET_TREE_LIKELIHOOD is RAxMLRunner.get_tree_likelihood
    runner = RAxMLRunner()
    assert runner.precision == 6
    assert runner.model == "GTR{1.0/1.0/1.0/1.0/1.0/1.0}"


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_raxml_handles_spaces_and_parentheses_in_paths(tmp_path):
    weird_dir = tmp_path / "run (alpha 1) with spaces"
    weird_dir.mkdir()
    temp_dir = weird_dir / "temp (work) dir"

    aln = weird_dir / "my (test) alignment.fasta"
    aln.write_text(
        ">tax_A\n" + "ACGT" * 20 + "AAAA" * 5 + "\n"
        ">tax_B\n" + "ACGT" * 20 + "AAAA" * 5 + "\n"
        ">tax_C\n" + "ACGT" * 20 + "TTTT" * 5 + "\n"
        ">tax_D\n" + "ACGT" * 20 + "TTTT" * 5 + "\n"
    )
    tre = weird_dir / "my (input) tree.tre"
    tre.write_text("((tax_A:0.05,tax_B:0.05):0.05,(tax_C:0.05,tax_D:0.05):0.05);\n")

    runner = RAxMLRunner(temp_dir=str(temp_dir), model="JC")

    logl = runner.get_tree_likelihood(str(tre), str(aln))
    assert np.isfinite(logl) and logl < 0.0

    sites = runner.get_site_likelihoods(str(tre), str(aln))
    assert sites.shape == (100,)
    assert logl == pytest.approx(float(np.sum(sites)), abs=0.01)

    best_model = runner.get_best_model(str(tre), str(aln))
    assert best_model.startswith("GTR{")
    assert "+G4" in best_model

    # Verify the fitted GTR+G string works cleanly with --sitelh --opt-branches off --opt-model off.
    fitted_runner = RAxMLRunner(temp_dir=str(temp_dir), model=best_model)
    fitted_sites = fitted_runner.get_site_likelihoods(str(tre), str(aln))
    fitted_total = fitted_runner.get_tree_likelihood(str(tre), str(aln))
    assert fitted_sites.shape == (100,)
    assert np.isfinite(fitted_sites).all()
    assert fitted_total == pytest.approx(float(np.sum(fitted_sites)), abs=0.01)

    out_tre = weird_dir / "out (searched) tree.tre"
    runner.get_raxml_tree(str(aln), str(out_tre), root=True)
    assert out_tre.exists()
    parsed = dendropy.Tree.get(path=str(out_tre), schema="newick", preserve_underscores=True)
    assert {lf.taxon.label for lf in parsed.leaf_node_iter()} == {"tax_A", "tax_B", "tax_C", "tax_D"}

    # All per-call TemporaryDirectory workspaces should be cleaned up automatically.
    assert list(temp_dir.iterdir()) == []


def test_raxml_errors_raise_runtime_error_not_system_exit(tmp_path):
    fail_exe = tmp_path / "fail_tool.sh"
    fail_exe.write_text("#!/bin/sh\necho 'simulated tool failure' >&2\nexit 2\n")
    fail_exe.chmod(fail_exe.stat().st_mode | stat.S_IXUSR)

    aln = tmp_path / "aln.fasta"
    aln.write_text(">A\nACGT\n>B\nACGT\n>C\nTGCA\n>D\nTGCA\n")
    tre = tmp_path / "t.tre"
    tre.write_text("((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);\n")

    runner = RAxMLRunner(raxml_path=str(fail_exe), lsd_path=str(fail_exe), temp_dir=str(tmp_path / "work"))

    with pytest.raises(RuntimeError, match="simulated tool failure"):
        runner.get_tree_likelihood(str(tre), str(aln))

    with pytest.raises(RuntimeError, match="simulated tool failure"):
        runner.get_best_model(str(tre), str(aln))

    with pytest.raises(RuntimeError, match="simulated tool failure"):
        runner.get_raxml_tree(str(aln), str(tmp_path / "out.tre"))

    with pytest.raises(RuntimeError, match="simulated tool failure"):
        runner.get_site_likelihoods(str(tre), str(aln))

    missing_runner = RAxMLRunner(
        raxml_path=str(tmp_path / "definitely_missing_binary"),
        temp_dir=str(tmp_path / "work2"),
    )
    with pytest.raises(RuntimeError):
        missing_runner.get_tree_likelihood(str(tre), str(aln))


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_raxml_concurrent_calls_use_isolated_temp_dirs(tmp_path):
    aln = tmp_path / "aln.fasta"
    aln.write_text(
        ">tax_A\n" + "ACGT" * 20 + "AAAA" * 5 + "\n"
        ">tax_B\n" + "ACGT" * 20 + "AAAA" * 5 + "\n"
        ">tax_C\n" + "ACGT" * 20 + "TTTT" * 5 + "\n"
        ">tax_D\n" + "ACGT" * 20 + "TTTT" * 5 + "\n"
    )
    tre = tmp_path / "tree.tre"
    # Negative branch forces _sanitize_tree_file path in every thread.
    tre.write_text("((tax_A:-0.01,tax_B:0.05):0.05,(tax_C:0.05,tax_D:0.05):0.05);\n")

    shared_temp = tmp_path / "shared_temp"
    runner = RAxMLRunner(temp_dir=str(shared_temp), model="JC")

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(runner.get_tree_likelihood, str(tre), str(aln)) for _ in range(6)]
        values = [f.result() for f in futures]

    assert len(values) == 6
    assert all(np.isfinite(v) for v in values)
    assert all(v == pytest.approx(values[0], abs=1e-6) for v in values)
    assert list(shared_temp.iterdir()) == []


@pytest.mark.parametrize("lsd_format", ["newick", "nexus"])
def test_raxml_get_dated_raxml_tree_delegates_and_cleans_up(tmp_path, monkeypatch, lsd_format):
    # Create a tiny fake LSD script writing either .date.newick or .date.nexus.
    fake_lsd = tmp_path / "fake (lsd).sh"
    if lsd_format == "newick":
        fake_lsd.write_text(
            "#!/bin/sh\n"
            "prefix=''\n"
            "while [ $# -gt 0 ]; do\n"
            "  if [ \"$1\" = '-o' ]; then prefix=\"$2\"; shift 2; else shift; fi\n"
            "done\n"
            "printf '((A:1.0,B:1.0):2.0,(C:1.5,D:1.5):1.5);\\n' > \"${prefix}.date.newick\"\n"
            "printf 'lsd log\\n' > \"${prefix}\"\n"
        )
    else:
        fake_lsd.write_text(
            "#!/bin/sh\n"
            "prefix=''\n"
            "while [ $# -gt 0 ]; do\n"
            "  if [ \"$1\" = '-o' ]; then prefix=\"$2\"; shift 2; else shift; fi\n"
            "done\n"
            "printf '#NEXUS\\nbegin trees;\\n  tree 1 = ((A:1.0[&date=2020],B:1.0):2.0,(C:1.5,D:1.5):1.5);\\nend;\\n' > \"${prefix}.date.nexus\"\n"
        )
    fake_lsd.chmod(fake_lsd.stat().st_mode | stat.S_IXUSR)

    work_dir = tmp_path / "work (dated)"
    runner = RAxMLRunner(lsd_path=str(fake_lsd), temp_dir=str(work_dir))

    delegated = {}

    def _fake_get_raxml_tree(seq_file, tree_file, dirty=True, parse_model=True, root=True, outgroup_taxon=None):
        delegated["called"] = (seq_file, tree_file, dirty, parse_model, root, outgroup_taxon)
        Path(tree_file).write_text("((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);\n")

    monkeypatch.setattr(runner, "get_raxml_tree", _fake_get_raxml_tree)

    out_tree = tmp_path / "dated (out).tre"
    dates_file = tmp_path / "tip (dates).txt"
    rate_file = tmp_path / "clock (rate).txt"
    dates_file.write_text("4\nA 2020\nB 2020\nC 2020\nD 2020\n")
    rate_file.write_text("0.001\n")

    runner.get_dated_raxml_tree(
        str(tmp_path / "seqs.fasta"),
        str(out_tree),
        str(dates_file),
        str(rate_file),
        dirty=False,
        parse_model=False,
        root=True,
    )

    assert delegated["called"][2:5] == (False, False, True)
    dated_text = out_tree.read_text().strip()
    assert dated_text == "((A:1.0,B:1.0):2.0,(C:1.5,D:1.5):1.5);"
    assert "[&" not in dated_text
    assert list(work_dir.iterdir()) == []


# ---------------------------------------------------------------------------
# 3. SPRTester.py tests
# ---------------------------------------------------------------------------


def test_spr_tester_passes_correct_guide_tree_and_tree_units_on_swap(tmp_path, monkeypatch, capsys):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F"])
    # Single SPR moving F from sister of (A,B) to sister of (D,E), with distinct non-ultrametric lengths.
    ref_tree = _tree("(((A:0.01,B:0.01):0.02,F:0.03):0.04,(C:0.05,(D:0.01,E:0.01):0.02):0.04);", ns)
    alt_tree = _tree("((A:0.01,B:0.01):0.06,(C:0.05,((D:0.01,E:0.01):0.03,F:0.09):0.02):0.04);", ns)
    maf = MAF.get_maf_4cut(ref_tree, alt_tree)
    assert len(maf) == 2

    orig_attach = SPRTesterModule.attach_subtree
    attach_calls = []

    def _spy_attach(rec_tree, sub_tree, attachment_tree, attachment_edge, midpoint=False, tree_units="substitutions"):
        attach_calls.append((attachment_tree, tree_units))
        return orig_attach(
            rec_tree,
            sub_tree,
            attachment_tree,
            attachment_edge,
            midpoint=midpoint,
            tree_units=tree_units,
        )

    monkeypatch.setattr(SPRTesterModule, "attach_subtree", _spy_attach)

    seen_tree_paths = []
    seen_star_trees = {}

    class _FakeRAxML:
        def get_tree_likelihood(self, tree_file, seq_file, opt_model=False, opt_branches=False):
            seen_tree_paths.append(tree_file)
            if "T1_star" in os.path.basename(tree_file):
                seen_star_trees["T1_star"] = dendropy.Tree.get(
                    path=tree_file, schema="newick", rooting="force-rooted", preserve_underscores=True
                )
                return -120.0
            if "T2_star" in os.path.basename(tree_file):
                seen_star_trees["T2_star"] = dendropy.Tree.get(
                    path=tree_file, schema="newick", rooting="force-rooted", preserve_underscores=True
                )
                return -118.0
            return -100.0

    # Nonexistent directory WITHOUT trailing slash verifies os.path.join + os.makedirs.
    temp_dir = tmp_path / "spr_temp_no_slash"
    tester = SPRTester(_FakeRAxML(), temp_dir=str(temp_dir), tree_units="substitutions")
    df = tester(ref_tree, "ref.fasta", alt_tree, "alt.fasta", maf)

    # On U_idx == V_idx: first call builds R_ref (guided by alt_tree), second builds R_alt (guided by ref_tree).
    assert len(attach_calls) == 2
    assert attach_calls[0] == (alt_tree, "substitutions")
    assert attach_calls[1] == (ref_tree, "substitutions")

    # Verify branch length of F in T1* (R_ref) came from alt_tree (0.09), not ref_tree (0.03),
    # and in T2* (R_alt) came from ref_tree (0.03), not alt_tree (0.09).
    f_in_t1_star = seen_star_trees["T1_star"].find_node_with_taxon_label("F").edge.length
    f_in_t2_star = seen_star_trees["T2_star"].find_node_with_taxon_label("F").edge.length
    assert f_in_t1_star == pytest.approx(0.09, abs=1e-6)
    assert f_in_t2_star == pytest.approx(0.03, abs=1e-6)

    # All temp tree files were created strictly inside temp_dir and cleaned up afterward.
    assert temp_dir.is_dir()
    for p in seen_tree_paths:
        assert Path(p).is_relative_to(temp_dir)
    assert list(temp_dir.iterdir()) == []
    assert not (tmp_path / "spr_temp_no_slashtemp_T1.tre").exists()

    # No stray debug print(subtree_str) to stdout.
    assert capsys.readouterr().out == ""
    assert len(df) == 1
    assert df.loc[0, "lambda"] > 0


def test_spr_tester_multi_spr_preserves_native_and_swapped_guide_trees(tmp_path, monkeypatch):
    ns = dendropy.TaxonNamespace(["A", "B", "C", "D", "E", "F", "G"])
    # Two SPR moves between ref_tree and alt_tree -> MAF has 3 components.
    ref_tree = _tree("(((A:1,B:1):1,F:2):2,((C:1,G:1):2,(D:1,E:1):2):1);", ns)
    alt_tree = _tree("(((A:1,G:1):1,B:2):2,(C:3,((D:1,E:1):1,F:2):1):1);", ns)
    maf = MAF.get_maf_4cut(ref_tree, alt_tree)
    assert len(maf) >= 3

    orig_attach = SPRTesterModule.attach_subtree
    records = []

    def _spy_attach(rec_tree, sub_tree, attachment_tree, attachment_edge, midpoint=False, tree_units="substitutions"):
        records.append((attachment_tree is ref_tree, attachment_tree is alt_tree, tree_units))
        return orig_attach(
            rec_tree,
            sub_tree,
            attachment_tree,
            attachment_edge,
            midpoint=midpoint,
            tree_units=tree_units,
        )

    monkeypatch.setattr(SPRTesterModule, "attach_subtree", _spy_attach)

    class _FakeRAxML:
        def get_tree_likelihood(self, tree_file, seq_file, opt_model=False, opt_branches=False):
            return -50.0

    tester = SPRTester(_FakeRAxML(), temp_dir=str(tmp_path / "dated_spr"), tree_units="dated")
    df = tester(ref_tree, "r.fa", alt_tree, "a.fa", maf)
    n_spr = len(maf) - 1
    assert len(df) == n_spr

    # For each V_idx (0..n_spr-1) and each U_idx (0..n_spr-1), two attach_subtree calls occur:
    # swapped when U_idx == V_idx: (alt, ref); native when U_idx != V_idx: (ref, alt).
    idx = 0
    for v in range(n_spr):
        for u in range(n_spr):
            r_ref_call = records[idx]
            r_alt_call = records[idx + 1]
            idx += 2
            if u == v:
                assert r_ref_call == (False, True, "dated")
                assert r_alt_call == (True, False, "dated")
            else:
                assert r_ref_call == (True, False, "dated")
                assert r_alt_call == (False, True, "dated")


# ---------------------------------------------------------------------------
# 4. scripts/run_arg_analysis.py tests (recombination mode, EM failure, hygiene)
# ---------------------------------------------------------------------------


def test_run_arg_analysis_recombination_rate_annualization_helpers():
    # Recombination mode never applies flu's 3-day generation-time annualization.
    assert RunArgAnalysis.annualize_recombination_rate(1e-4, "generations") is None
    assert RunArgAnalysis.annualize_recombination_rate(1e-4, "substitutions") is None
    assert RunArgAnalysis.annualize_recombination_rate(1e-4, "substitutions", clock_rate=0.005) == pytest.approx(5e-7)
    assert RunArgAnalysis.annualize_recombination_rate(1e-4, "dated") == pytest.approx(1e-4)
    assert RunArgAnalysis.annualize_recombination_rate(None, "dated") is None

    # Consistent segment name extraction across .fasta, .aln, .fa, .fasta.aln, _aligned_common.
    assert RunArgAnalysis._segment_names_from_files(
        [
            "/a/HA-swine.fasta.aln",
            "/a/NA_aligned_common.fasta",
            "/a/PB1.aln",
            "/a/PB2.fa",
            "/a/my.fa_gene.fasta",
        ]
    ) == ["HA-swine", "NA", "PB1", "PB2", "my.fa_gene"]


def test_run_arg_analysis_resolves_cwd_relative_dirs_and_missing_tree_dir(tmp_path, monkeypatch):
    work_dir = tmp_path / "external_cwd"
    aln_dir = work_dir / "my_alns"
    aln_dir.mkdir(parents=True)
    (aln_dir / "seg1.fasta").write_text(">A\nACGT\n>B\nACGT\n")

    monkeypatch.chdir(work_dir)
    resolved_aln = RunArgAnalysis._resolve_input_dir("my_alns", str(REPO_ROOT), ("TestFiles", "alignments"))
    assert Path(resolved_aln).resolve() == aln_dir.resolve()

    # Missing tree dir must not crash _discover_inputs; it should return precomputed_trees=None.
    missing_trees = work_dir / "no_trees_here"
    raw_seqs, precomputed = RunArgAnalysis._discover_inputs(resolved_aln, str(missing_trees))
    assert len(raw_seqs) == 1
    assert precomputed is None


def test_find_matching_tree_guards_missing_dir_supports_ml_suffix_and_avoids_prefix_collisions(tmp_path):
    # Missing or empty tree_dir returns None without FileNotFoundError.
    assert find_matching_tree("seg1.fasta", str(tmp_path / "does_not_exist")) is None
    assert find_matching_tree("seg1.fasta", "") is None
    assert find_matching_tree("seg1.fasta", None) is None

    tree_dir = tmp_path / "trees"
    tree_dir.mkdir()
    (tree_dir / "seg10_ML.tre").write_text("(A:1,B:1);\n")
    (tree_dir / "seg1a.tre").write_text("(A:1,B:1);\n")
    (tree_dir / "BCoV_CDS2_QEG03790alignment_ML.tre").write_text("(A:1,B:1);\n")
    (tree_dir / "flu.2024.NA_ML.tre").write_text("(A:1,B:1);\n")

    # seg1.fasta must NOT collide with seg10_ML.tre or seg1a.tre.
    assert find_matching_tree("seg1.fasta", str(tree_dir)) is None
    # seg10.fasta matches seg10_ML.tre explicitly.
    assert Path(find_matching_tree("seg10.fasta", str(tree_dir))).name == "seg10_ML.tre"
    # Mia's BCoV *_ML.tre naming matches directly.
    assert (
        Path(find_matching_tree("BCoV_CDS2_QEG03790alignment.fasta", str(tree_dir))).name
        == "BCoV_CDS2_QEG03790alignment_ML.tre"
    )
    # Dotted stems must not collide on the first dot prefix.
    assert find_matching_tree("flu.2024.HA.fasta", str(tree_dir)) is None
    assert Path(find_matching_tree("flu.2024.NA.fasta", str(tree_dir))).name == "flu.2024.NA_ML.tre"

    # Delimiter-bounded prefix fallback still matches seg1-rooted.tre once present.
    (tree_dir / "seg1-rooted.tre").write_text("(A:1,B:1);\n")
    assert Path(find_matching_tree("seg1.fasta", str(tree_dir))).name == "seg1-rooted.tre"


def test_run_arg_analysis_skip_tree_inference_fails_fast_listing_missing_trees(tmp_path, monkeypatch):
    aln_dir = tmp_path / "alignments"
    tree_dir = tmp_path / "trees"
    aln_dir.mkdir()
    tree_dir.mkdir()
    (aln_dir / "seg1.fasta").write_text(">A\nACGT\n>B\nACGT\n")
    (aln_dir / "seg2.fasta").write_text(">A\nTGCA\n>B\nTGCA\n")
    (aln_dir / "seg3.fasta").write_text(">A\nGGCC\n>B\nGGCC\n")
    (tree_dir / "seg1_ML.tre").write_text("(A:0.1,B:0.1);\n")

    infer_called = []
    monkeypatch.setattr(RunArgAnalysis, "infer_ml_trees", lambda *a, **kw: infer_called.append(True))

    with pytest.raises(FileNotFoundError, match=r"seg2\.fasta.*seg3\.fasta"):
        RunArgAnalysis._discover_inputs(str(aln_dir), str(tree_dir), skip_tree_inference=True)
    assert infer_called == []

    # Also test via CLI subprocess that --skip-tree-inference exits non-zero without invoking RAxML.
    script_path = REPO_ROOT / "scripts" / "run_arg_analysis.py"
    out_base = tmp_path / "out_skip_infer"
    completed = subprocess.run(
        [
            sys.executable,
            str(script_path),
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--skip-tree-inference",
            "--raxml-path", "/nonexistent/raxml-ng",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
    )
    assert completed.returncode != 0
    assert "seg2.fasta" in completed.stderr
    assert "seg3.fasta" in completed.stderr


def test_run_arg_analysis_startup_warnings_for_case_order_and_overlapping_cds(tmp_path, caplog):
    aln_dir = tmp_path / "bcov_like"
    aln_dir.mkdir()

    # Exact prefix (ORF1a inside ORF1ab), exact substring (I inside N), and ASCII case-order inversion.
    orf1a_a = "ACGT" * 15  # 60 bp
    orf1ab_a = orf1a_a + "GGTTCCAA" * 5  # 100 bp (ORF1a is exact prefix)
    orf1a_b = "ACGA" * 15
    orf1ab_b = orf1a_b + "GGTTCCAT" * 5

    i_gene_a = "TTAACCGG" * 5  # 40 bp
    n_gene_a = "ACACACACAC" + i_gene_a + "GTGTGTGTGT"  # 60 bp (I is exact substring)
    i_gene_b = "TTAACCGA" * 5
    n_gene_b = "ACACACACAT" + i_gene_b + "GTGTGTGTGA"

    he_a = "CCCCCCCCCCGGGGGGGGGGAAAAAAAAAA"  # 30 bp distinct
    he_b = "CCCCCCCCCCGGGGGGGGGGTTTTTTTTTT"

    f_he = aln_dir / "BCOV_CDS_QEG03793.fasta"  # uppercase BCOV sorts before BCoV under ASCII!
    f_orf1a = aln_dir / "BCoV_CDS1_QEG03791.fasta"
    f_orf1ab = aln_dir / "BCoV_CDS2_QEG03790.fasta"
    f_n = aln_dir / "BCoV_CDS_QEG03798.fasta"
    f_i = aln_dir / "BCoV_CDS_QEG03799.fasta"

    f_he.write_text(f">t1\n{he_a}\n>t2\n{he_b}\n")
    f_orf1a.write_text(f">t1\n{orf1a_a[:30]}--{orf1a_a[30:]}\n>t2\n{orf1a_b[:30]}--{orf1a_b[30:]}\n")
    f_orf1ab.write_text(f">t1\n{orf1ab_a}\n>t2\n{orf1ab_b}\n")
    f_n.write_text(f">t1\n{n_gene_a}\n>t2\n{n_gene_b}\n")
    f_i.write_text(f">t1\n{i_gene_a}\n>t2\n{i_gene_b}\n")

    seq_files = sorted(str(p) for p in aln_dir.iterdir())
    with caplog.at_level(logging.WARNING):
        RunArgAnalysis._warn_alignment_order_and_overlaps(seq_files)

    warnings = "\n".join(rec.getMessage() for rec in caplog.records if rec.levelno == logging.WARNING)
    assert "ASCII vs case-insensitive order" in warnings
    assert "exact prefix" in warnings
    assert "BCoV_CDS1_QEG03791.fasta" in warnings
    assert "exact substring" in warnings
    assert "BCoV_CDS_QEG03799.fasta" in warnings

    # Clean non-overlapping lowercase-consistent segments should emit zero warnings.
    caplog.clear()
    clean_dir = tmp_path / "clean_segs"
    clean_dir.mkdir()
    (clean_dir / "seg1.fasta").write_text(">t1\n" + "ACGT" * 10 + "\n>t2\n" + "ACGA" * 10 + "\n")
    (clean_dir / "seg2.fasta").write_text(">t1\n" + "TTGG" * 10 + "\n>t2\n" + "TTGC" * 10 + "\n")
    with caplog.at_level(logging.WARNING):
        RunArgAnalysis._warn_alignment_order_and_overlaps(
            [str(clean_dir / "seg1.fasta"), str(clean_dir / "seg2.fasta")]
        )
    assert [r for r in caplog.records if r.levelno == logging.WARNING] == []


def test_run_arg_analysis_explicit_model_skips_auto_fit(tmp_path, monkeypatch):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_explicit_model", dated=False)
    out_base = tmp_path / "out_explicit_model"

    fit_called = []
    monkeypatch.setattr(RunArgAnalysis, "fit_substitution_model", lambda *a, **kw: fit_called.append(True))
    monkeypatch.setattr(RunArgAnalysis, "reconstruct_arg_basic", lambda *a, **kw: ([], []))
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--model", "JC",
            "--skip-em",
        ],
    )

    output_dir = Path(RunArgAnalysis.main())
    assert fit_called == []
    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    assert diagnostics["substitution_model"] == "JC"
    assert diagnostics["substitution_model_setting"] == "JC"


def test_map_recombinations_to_segments_reuses_segment_lengths_without_reparsing():
    # Nonexistent FASTA paths prove segment_lengths are reused without opening files.
    boundaries, names = RunArgAnalysis.map_recombinations_to_segments(
        {"breakpoints": [0.0, 120.0, 300.0]},
        ["/does/not/exist/seg1.fa", "/does/not/exist/seg2.aln"],
        segment_lengths=[120, 180],
    )
    assert boundaries == [0, 120, 300]
    assert names == ["seg1", "seg2"]


def test_extract_recombination_info_uses_zero_copy_arrays_and_supports_tables_fallback(tmp_path, monkeypatch):
    tables = tskit.TableCollection(100)
    s0 = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0.0)
    r_left = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.5)
    r_right = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.5)
    root = tables.nodes.add_row(flags=0, time=3.0)
    tables.edges.add_row(0, 50, r_left, s0)
    tables.edges.add_row(50, 100, r_right, s0)
    tables.edges.add_row(0, 50, root, r_left)
    tables.edges.add_row(50, 100, root, r_right)
    tables.sort()
    real_ts = tables.tree_sequence()
    real_summary = RunArgAnalysis.summarize_recombination_events(real_ts)

    class _NoTablesProxy:
        """Exposes zero-copy arrays directly; raises if .tables is touched."""

        def __init__(self, ts):
            self._ts = ts
            self.nodes_time = ts.nodes_time
            self.nodes_flags = ts.nodes_flags
            self.edges_parent = ts.edges_parent
            self.edges_child = ts.edges_child
            self.edges_left = ts.edges_left
            self.edges_right = ts.edges_right
            self.num_trees = ts.num_trees

        @property
        def tables(self):
            raise AssertionError("extract_recombination_info should use zero-copy arrays, not ts.tables")

        def breakpoints(self):
            return self._ts.breakpoints()

        def trees(self):
            return self._ts.trees()

    monkeypatch.setattr(RunArgAnalysis, "summarize_recombination_events", lambda _ts: real_summary)

    info = RunArgAnalysis.extract_recombination_info(
        _NoTablesProxy(real_ts),
        [str(tmp_path / "seg1.fasta")],
        str(tmp_path),
    )
    assert info["n_recomb_events"] == 1
    assert len(info["recomb_nodes"]) == 2
    assert info["recomb_nodes"][0]["time"] == pytest.approx(1.5)

    # Also verify fallback when an object only provides ts.tables (no zero-copy attrs).
    class _TablesOnlyProxy:
        def __init__(self, ts):
            self._ts = ts
            self.tables = ts.tables
            self.num_trees = ts.num_trees

        def breakpoints(self):
            return self._ts.breakpoints()

        def trees(self):
            return self._ts.trees()

    fallback_info = RunArgAnalysis.extract_recombination_info(
        _TablesOnlyProxy(real_ts),
        [str(tmp_path / "seg1.fasta")],
        str(tmp_path),
    )
    assert fallback_info["n_recomb_events"] == 1
    assert fallback_info["recomb_nodes"][0]["time"] == pytest.approx(1.5)


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_run_arg_analysis_e2e_recombination_mode_substitutions_and_keep_temp(tmp_path):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_subs", dated=False)
    script_path = REPO_ROOT / "scripts" / "run_arg_analysis.py"

    out_base = tmp_path / "out_subs"
    completed = subprocess.run(
        [
            sys.executable,
            str(script_path),
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "substitutions",
            "--em-iters", "1",
            "--rec-rate", "1e-3",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, f"STDOUT:\n{completed.stdout}\nSTDERR:\n{completed.stderr}"

    output_dirs = sorted(out_base.glob("arg_output_*"))
    assert len(output_dirs) == 1
    output_dir = output_dirs[0]

    assert (output_dir / "arg_treesequence.trees").exists()
    assert (output_dir / "recombination_summary.txt").exists()
    assert (output_dir / "consensus_reference.tre").exists()
    assert not (output_dir / "temp").exists(), "temp_dir should be cleaned up by default"

    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    assert diagnostics["analysis_mode"] == "recombination"
    assert diagnostics["rate_model_name"] == "uniform_site"
    assert diagnostics["tree_time_unit"] == "divergence"
    assert diagnostics["estimated_rate_units"] == "per_site_per_substitution_site"
    assert diagnostics["estimated_rate_display_units"] == "per site per substitution/site"
    assert diagnostics["estimated_rate_per_year"] is None
    assert diagnostics["generation_time_days"] is None
    assert diagnostics["has_treesequence"] is True
    assert diagnostics["substitution_model_setting"] == "auto"
    assert diagnostics["substitution_model"].startswith("GTR{")
    assert "+G4" in diagnostics["substitution_model"]
    assert np.isfinite(diagnostics["estimated_rate"])
    assert diagnostics["segment_lengths"] == [90, 90]

    # With --keep-temp, the temp directory is preserved.
    out_keep = tmp_path / "out_keep"
    completed_keep = subprocess.run(
        [
            sys.executable,
            str(script_path),
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_keep),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "substitutions",
            "--skip-em",
            "--keep-temp",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
    )
    assert completed_keep.returncode == 0, completed_keep.stderr
    keep_dir = sorted(out_keep.glob("arg_output_*"))[0]
    assert (keep_dir / "temp").is_dir()


@pytest.mark.requires_raxml
@pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required")
def test_run_arg_analysis_e2e_recombination_mode_dated(tmp_path):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_dated", dated=True)
    script_path = REPO_ROOT / "scripts" / "run_arg_analysis.py"

    out_base = tmp_path / "out_dated"
    completed = subprocess.run(
        [
            sys.executable,
            str(script_path),
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "dated",
            "--em-iters", "1",
            "--rec-rate", "1e-3",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, f"STDOUT:\n{completed.stdout}\nSTDERR:\n{completed.stderr}"

    output_dir = sorted(out_base.glob("arg_output_*"))[0]
    assert (output_dir / "arg_treesequence.trees").exists()
    assert not (output_dir / "temp").exists()

    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    assert diagnostics["analysis_mode"] == "recombination"
    assert diagnostics["rate_model_name"] == "uniform_site"
    assert diagnostics["tree_time_unit"] == "time"
    assert diagnostics["estimated_rate_units"] == "per_site_per_year"
    assert diagnostics["estimated_rate_display_units"] == "per site per year"
    assert diagnostics["generation_time_days"] is None
    assert diagnostics["estimated_rate_per_year"] == pytest.approx(diagnostics["estimated_rate"])
    assert diagnostics["substitution_model_setting"] == "auto"
    assert diagnostics["substitution_model"].startswith("GTR{")
    assert "+G4" in diagnostics["substitution_model"]
    assert diagnostics["has_treesequence"] is True

    ts = tskit.load(str(output_dir / "arg_treesequence.trees"))
    sample_times = sorted(round(float(ts.node(u).time), 4) for u in ts.samples())
    assert sample_times == [0.0, 0.0, 1.0, 1.0, 2.0, 4.0]


def test_run_arg_analysis_recombination_generations_does_not_apply_flu_annualization(tmp_path, monkeypatch):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_gen", dated=True)
    out_base = tmp_path / "out_gen"

    tables = tskit.TableCollection(180)
    s0 = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0.0)
    s1 = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0.0)
    root = tables.nodes.add_row(flags=0, time=10.0)
    tables.edges.add_row(0, 180, root, s0)
    tables.edges.add_row(0, 180, root, s1)
    tables.sort()
    fake_ts = tables.tree_sequence()

    monkeypatch.setattr(RunArgAnalysis, "reconstruct_arg_basic", lambda *a, **kw: ([], []))
    monkeypatch.setattr(
        RunArgAnalysis,
        "run_em_estimation",
        lambda *a, **kw: (
            fake_ts,
            0.002,
            0,
            {
                "estimate_source": "opt_mle",
                "estimate_status": "interior",
                "rate_model_name": "uniform_site",
            },
        ),
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "generations",
            "--generation-time-days", "3.0",
            "--model", "JC",
            "--em-iters", "1",
        ],
    )

    output_dir = Path(RunArgAnalysis.main())
    assert not (output_dir / "temp").exists()
    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    assert diagnostics["analysis_mode"] == "recombination"
    assert diagnostics["estimated_rate"] == pytest.approx(0.002)
    assert diagnostics["estimated_rate_units"] == "per_site_per_generation"
    assert diagnostics["estimated_rate_display_units"] == "per site per generation"
    # Must NOT multiply by 365.25 / 3.0!
    assert diagnostics["estimated_rate_per_year"] is None
    assert diagnostics["generation_time_days"] is None


def test_run_arg_analysis_ts_none_preserves_em_diagnostics_and_fails_nonzero(tmp_path, monkeypatch):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_ts_none", dated=False)
    out_base = tmp_path / "out_ts_none"

    extract_called = []
    monkeypatch.setattr(RunArgAnalysis, "reconstruct_arg_basic", lambda *a, **kw: ([], []))
    monkeypatch.setattr(
        RunArgAnalysis,
        "extract_recombination_info",
        lambda *a, **kw: extract_called.append(True),
    )
    monkeypatch.setattr(
        RunArgAnalysis,
        "run_em_estimation",
        lambda *a, **kw: (
            None,
            0.0042,
            1,
            {
                "estimate_source": "fallback_tree_length",
                "estimate_status": "fallback",
                "ts_conversion_failures": 5,
                "rate_model_name": "uniform_site",
            },
        ),
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "substitutions",
            "--model", "JC",
            "--em-iters", "1",
        ],
    )

    with pytest.raises(RunArgAnalysis.EMAnalysisError, match="TreeSequence"):
        RunArgAnalysis.main()

    assert extract_called == [], "extract_recombination_info must not be called when ts is None"
    output_dir = sorted(out_base.glob("arg_output_*"))[0]
    assert not (output_dir / "temp").exists()

    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    # Preserves original EM diagnostics without overwriting with AttributeError.
    assert diagnostics["estimate_source"] == "fallback_tree_length"
    assert diagnostics["estimate_status"] == "fallback"
    assert diagnostics["ts_conversion_failures"] == 5
    assert diagnostics["has_treesequence"] is False
    assert "AttributeError" not in diagnostics.get("em_error", "")
    assert "NoneType" not in diagnostics.get("em_error", "")


def test_run_arg_analysis_em_exception_logs_traceback_does_not_write_initial_rate_and_exits_nonzero(
    tmp_path, monkeypatch, caplog
):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_em_err", dated=False)
    out_base = tmp_path / "out_em_err"

    def _boom(*a, **kw):
        raise RuntimeError("synthetic EM failure")

    monkeypatch.setattr(RunArgAnalysis, "reconstruct_arg_basic", lambda *a, **kw: ([], []))
    monkeypatch.setattr(RunArgAnalysis, "run_em_estimation", _boom)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--rec-rate", "0.0077",
            "--model", "JC",
            "--em-iters", "1",
        ],
    )

    with caplog.at_level(logging.ERROR):
        with pytest.raises(RunArgAnalysis.EMAnalysisError, match="synthetic EM failure"):
            RunArgAnalysis.main()

    assert any("Traceback" in rec.getMessage() or rec.exc_info is not None for rec in caplog.records)

    output_dir = sorted(out_base.glob("arg_output_*"))[0]
    assert not (output_dir / "temp").exists()

    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    assert diagnostics["estimate_source"] == "em_failure"
    assert diagnostics["estimate_status"] == "failed"
    assert diagnostics["estimated_rate"] is None
    assert diagnostics["initial_rate"] == pytest.approx(0.0077)
    assert "RuntimeError: synthetic EM failure" in diagnostics["em_error"]
    assert diagnostics["has_treesequence"] is False


def test_run_arg_analysis_cli_subprocess_exits_nonzero_on_em_failure(tmp_path):
    aln_dir, tree_dir = _write_synthetic_two_segment_dataset(tmp_path / "data_cli_fail", dated=False)
    out_base = tmp_path / "out_cli_fail"
    script_path = REPO_ROOT / "scripts" / "run_arg_analysis.py"

    # Execute the actual __main__ entrypoint of scripts/run_arg_analysis.py with ARGBuilder.run_EM failing.
    harness = (
        "import runpy, sys\n"
        "from Espalier.ARGBuilder import ARGBuilder\n"
        "def _noop_reconstruct(self, *a, **kw):\n"
        "    self.tree_source_path = []\n"
        "    return []\n"
        "def _fail_em(self, *a, **kw):\n"
        "    raise RuntimeError('forced subprocess EM crash')\n"
        "ARGBuilder.reconstruct_ARG = _noop_reconstruct\n"
        "ARGBuilder.run_EM = _fail_em\n"
        "sys.argv = [\n"
        f"    {str(script_path)!r},\n"
        f"    '--alignments', {str(aln_dir)!r},\n"
        f"    '--trees', {str(tree_dir)!r},\n"
        f"    '--output', {str(out_base)!r},\n"
        "    '--analysis-mode', 'recombination',\n"
        "    '--model', 'JC',\n"
        "    '--em-iters', '1',\n"
        "]\n"
        f"runpy.run_path({str(script_path)!r}, run_name='__main__')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", harness],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 1
    assert "Traceback" in completed.stderr
    assert "forced subprocess EM crash" in completed.stderr

    output_dir = sorted(out_base.glob("arg_output_*"))[0]
    assert not (output_dir / "temp").exists()
    diagnostics = json.loads((output_dir / "em_diagnostics.json").read_text())
    assert diagnostics["estimate_source"] == "em_failure"
    assert diagnostics["estimated_rate"] is None


# ---------------------------------------------------------------------------
# 5. Packaging & dead-file cleanup verification
# ---------------------------------------------------------------------------


def test_packaging_files_have_realistic_consistent_bounds_and_drop_unused_deps():
    setup_text = (REPO_ROOT / "setup.py").read_text()
    req_text = (REPO_ROOT / "requirements.txt").read_text()
    env_text = (REPO_ROOT / "environment.yml").read_text()

    # Unrealistic bleeding-edge lower bounds must be gone.
    for bad in ("2.4.6", "3.0.3", "1.0.3", "8.4.1", "1.4.2", "1.87", "1.17.1", "9.0.3"):
        assert bad not in setup_text
        assert bad not in req_text
        assert bad not in env_text

    # Unused packages dropped from environment.yml.
    assert "spyder" not in env_text
    assert "seaborn" not in env_text

    # Expected compatible bounds present consistently.
    for dep in ("numpy>=2.0", "pandas>=2.0", "tskit>=0.6.0", "biopython>=1.85", "scipy>=1.14", "click>=7.1"):
        assert dep in setup_text
        assert dep in req_text
        assert dep in env_text

    # Dead files removed and broken doc links gone from README.
    assert not (REPO_ROOT / "Espalier" / "viz" / "TreePlotter.py").exists()
    assert not (REPO_ROOT / "scripts" / "TSPlayground.ipynb").exists()
    assert not (REPO_ROOT / ".spyproject").exists()
    readme_text = (REPO_ROOT / "README.md").read_text()
    assert "docs/raxml_v2_validation_20260914.md" not in readme_text
    assert "docs/arg_support_benchmark.md" not in readme_text


# ---------------------------------------------------------------------------
# 6. Cross-module integration verification
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("tree_units_in", "expected_tskit_units", "expected_diag_units"),
    [
        ("substitutions", "uncalibrated", "substitutions"),
        ("dated", "years", "dated"),
        ("generations", "generations", "dated"),
    ],
)
@pytest.mark.parametrize("converter_kind", ["modern", "legacy"])
def test_argbuilder_run_em_propagates_tree_units_and_tip_metadata(
    tmp_path, monkeypatch, tree_units_in, expected_tskit_units, expected_diag_units, converter_kind
):
    from Espalier import Dendro2TSConverter, ModernDendro2TSConverter
    from Espalier.ARGBuilder import ARGBuilder, _get_rSPR_array
    from Espalier.Reconciler import Reconciler
    from Espalier.SCARLikelihood import SCAR

    ns = dendropy.TaxonNamespace()
    t1 = _tree("((tax_A:1.0,tax_B:1.0):1.0,(tax_C:1.0,tax_D:1.0):1.0);", namespace=ns)
    t2 = _tree("((tax_A:1.0,tax_C:1.0):1.0,(tax_B:1.0,tax_D:1.0):1.0);", namespace=ns)

    seq1 = tmp_path / "seg1.fasta"
    seq2 = tmp_path / "seg2.fasta"
    fasta = ">tax_A\nACGTACGTAC\n>tax_B\nACGTACGTAC\n>tax_C\nACGTACGTAC\n>tax_D\nACGTACGTAC\n"
    seq1.write_text(fasta)
    seq2.write_text(fasta)

    tree1_file = tmp_path / "seg1.tre"
    tree2_file = tmp_path / "seg2.tre"
    t1.write(path=str(tree1_file), schema="newick", suppress_rooting=True, unquoted_underscores=True)
    t2.write(path=str(tree2_file), schema="newick", suppress_rooting=True, unquoted_underscores=True)

    raxml = RAxMLRunner(temp_dir=str(tmp_path))
    rec = Reconciler(raxml, temp_dir=str(tmp_path), tree_units=tree_units_in)
    argb = ARGBuilder(rec, raxml, temp_dir=str(tmp_path), seed=7)
    assert argb.tree_units == expected_diag_units
    assert argb.raw_tree_units == tree_units_in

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

    scar = SCAR(1e-3, [[0]], 1.0, 20, bounds=(0.0, 1.0))
    ts_converter = (
        ModernDendro2TSConverter.convert
        if converter_kind == "modern"
        else Dendro2TSConverter.convert
    )
    ts, _rate, n_events, diagnostics = argb.run_EM(
        [str(tree1_file), str(tree2_file)],
        [str(seq1), str(seq2)],
        t1,
        scar,
        iters=1,
        return_diagnostics=True,
        ts_converter=ts_converter,
        ts_converter_name=converter_kind,
    )

    assert ts is not None
    assert n_events >= 1
    assert ts.time_units == expected_tskit_units
    assert diagnostics["tree_units"] == expected_diag_units
    tip_names = sorted(
        ts.node(sample_id).metadata["name"] for sample_id in ts.samples()
    )
    assert tip_names == ["tax_A", "tax_B", "tax_C", "tax_D"]

    # Order-invariant canonical exposure TreeSequence also preserves raw_tree_units.
    if converter_kind == "modern":
        canonical_ts = RunArgAnalysis._canonical_exposure_treesequence(
            argb.last_clean_tree_path, [(0, 10), (10, 20)], tree_units=argb.raw_tree_units
        )
        assert canonical_ts is not None
        assert canonical_ts.time_units == expected_tskit_units


def test_extract_recombination_info_handles_multi_breakpoint_events_zero_copy(tmp_path):
    from Espalier.SCARLikelihood import BoundarySCAR

    # Single child lineage s0 with 3 distinct recombination timestamps (6 recombinant nodes -> 3 events).
    tables = tskit.TableCollection(400.0)
    s0 = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0.0)
    r1a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    r1b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=1.0)
    r2a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r2b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=2.0)
    r3a = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=3.0)
    r3b = tables.nodes.add_row(flags=RECOMBINANT_FLAG, time=3.0)
    root = tables.nodes.add_row(flags=0, time=5.0)

    tables.edges.add_row(0.0, 100.0, r1a, s0)
    tables.edges.add_row(100.0, 200.0, r1b, s0)
    tables.edges.add_row(200.0, 300.0, r2a, s0)
    tables.edges.add_row(300.0, 400.0, r2b, s0)
    tables.edges.add_row(0.0, 100.0, r3a, r1a)
    tables.edges.add_row(100.0, 200.0, r3b, r1b)
    for left, right, child in (
        (0.0, 100.0, r3a),
        (100.0, 200.0, r3b),
        (200.0, 300.0, r2a),
        (300.0, 400.0, r2b),
    ):
        tables.edges.add_row(left, right, root, child)
    tables.sort()
    real_ts = tables.tree_sequence()

    class _StrictZeroCopyProxy:
        def __init__(self, ts):
            self._ts = ts
            self.nodes_time = ts.nodes_time
            self.nodes_flags = ts.nodes_flags
            self.nodes_population = ts.nodes_population
            self.edges_parent = ts.edges_parent
            self.edges_child = ts.edges_child
            self.edges_left = ts.edges_left
            self.edges_right = ts.edges_right
            self.num_trees = ts.num_trees

        @property
        def tables(self):
            raise AssertionError("Zero-copy path must not access ts.tables")

        def breakpoints(self):
            return self._ts.breakpoints()

        def trees(self):
            return self._ts.trees()

    # Do NOT monkeypatch summarize_recombination_events: verify end-to-end zero-copy agreement.
    info = RunArgAnalysis.extract_recombination_info(
        _StrictZeroCopyProxy(real_ts),
        [str(tmp_path / f"seg{i}.fasta") for i in range(1, 5)],
        str(tmp_path),
    )
    assert info["n_recomb_events"] == 3
    assert info["n_recomb_nodes"] == 6
    assert info["unpaired_recomb_node_count"] == 0
    assert len(info["structural_recombination_events"]) == 3

    bscar = BoundarySCAR(0.1, [[0]], 1.0, 400, [100, 200, 300], bounds=(0.0, 10.0))
    bscar.opt_MLE(real_ts)
    assert bscar.last_likelihood_diagnostics["observed_recombination_events"] == info["n_recomb_events"]

    summary_text = (tmp_path / "recombination_summary.txt").read_text()
    assert "Total recombination events: 3" in summary_text
    assert summary_text.count("parents=[") == 3


def _build_deep_ladder_tree(depth: int, namespace: dendropy.TaxonNamespace, swap_top: bool = False):
    tree = dendropy.Tree(taxon_namespace=namespace)
    tree.is_rooted = True
    cur = tree.seed_node
    labels = [f"T{i:03d}" for i in range(depth)]
    if swap_top:
        labels[0], labels[2] = labels[2], labels[0]
    for idx in range(depth - 1):
        leaf = cur.new_child(taxon=namespace.get_taxon(labels[idx]), edge_length=0.05)
        nxt = cur.new_child(edge_length=0.05)
        cur = nxt
    cur.taxon = namespace.get_taxon(labels[-1])
    return tree


def test_depth_300_ladder_tree_avoids_recursion_error_in_raxml_sprtester_and_canonical_exposure(tmp_path):
    ns = dendropy.TaxonNamespace([f"T{i:03d}" for i in range(300)])
    deep_ref = _build_deep_ladder_tree(300, ns, swap_top=False)
    deep_alt = _build_deep_ladder_tree(300, ns, swap_top=True)

    # Confirm stdlib deepcopy / DendroPy clone(depth=2) would indeed crash at this depth.
    with pytest.raises(RecursionError):
        deep_ref.clone(depth=2)

    # 1. RAxML serialize_tree_for_raxml on a depth-300 tree with a unifurcation.
    first_internal = [ch for ch in deep_ref.seed_node.child_nodes() if not ch.is_leaf()][0]
    deep_ref.seed_node.remove_child(first_internal)
    uni = deep_ref.seed_node.new_child(edge_length=0.02)
    uni.add_child(first_internal)

    nwk = RAxMLModule.serialize_tree_for_raxml(deep_ref)
    assert "T000" in nwk and "T299" in nwk
    # Original tree was not mutated (unifurcation still present).
    assert any(len(nd.child_nodes()) == 1 for nd in deep_ref.postorder_internal_node_iter())

    # Restore clean bifurcating tree for MAF / SPRTester / canonical exposure checks.
    deep_ref.suppress_unifurcations(update_bipartitions=False)

    # 2. SPRTester on depth-300 ladder pair with mocked RAxML.
    class _StubRAxML:
        def get_tree_likelihood(self, tree_file, seq_file, **kwargs):
            return -100.0

    maf = MAF.get_maf_4cut(deep_ref, deep_alt)
    assert len(maf) >= 2
    tester = SPRTester(_StubRAxML(), temp_dir=str(tmp_path / "spr_deep"))
    df = tester(deep_ref, str(tmp_path / "s1.fa"), deep_alt, str(tmp_path / "s2.fa"), maf)
    assert len(df) == len(maf) - 1

    # 3. _canonical_exposure_treesequence on depth-300 clean tree path.
    canonical_ts = RunArgAnalysis._canonical_exposure_treesequence(
        [deep_ref, deep_alt], [(0, 100), (100, 200)], tree_units="substitutions"
    )
    assert canonical_ts is not None
    assert canonical_ts.num_samples == 300
    assert canonical_ts.time_units == "uncalibrated"


def test_write_tip_dates_and_get_raxml_tree_preserve_underscores_unquoted(tmp_path, monkeypatch):
    """Regression for #29 Must-fix 4: underscore labels stay unquoted/intact for LSD."""
    from Espalier import Utils

    def _fake_run(cmd, **kwargs):
        prefix_idx = cmd.index("--prefix") + 1
        prefix = cmd[prefix_idx]
        Path(f"{prefix}.raxml.bestTree").write_text(
            "((virus_A_1:0.1,virus_B_2:0.2):0.1,virus_C_3:0.3,virus_D_4:0.4);\n"
        )
        return SimpleNamespace(returncode=0, stdout="")

    monkeypatch.setattr(RAxMLModule.subprocess, "run", _fake_run)

    seq_file = tmp_path / "aln.fasta"
    seq_file.write_text(
        ">virus_A_1\nACGT\n>virus_B_2\nACGA\n>virus_C_3\nAGGT\n>virus_D_4\nTGCA\n"
    )
    out_tree = tmp_path / "ml.tre"

    runner = RAxMLRunner(raxml_path="fake-raxml", temp_dir=str(tmp_path))
    runner.get_raxml_tree(str(seq_file), str(out_tree), parse_model=False, root=True)

    tree_text = out_tree.read_text()
    for name in ("virus_A_1", "virus_B_2", "virus_C_3", "virus_D_4"):
        assert name in tree_text
        assert f"'{name}'" not in tree_text

    date_file = tmp_path / "dates.txt"
    Utils.write_tip_dates(str(out_tree), str(date_file))
    lines = date_file.read_text().strip().splitlines()
    assert lines[0] == "4"
    parsed_taxa = {}
    for line in lines[1:]:
        fields = line.split("\t")
        assert len(fields) == 2
        assert " " not in fields[0]
        parsed_taxa[fields[0]] = float(fields[1])
    assert set(parsed_taxa) == {"virus_A_1", "virus_B_2", "virus_C_3", "virus_D_4"}


def test_raxml_batch_opt_branches_deduplicates_topologies(tmp_path, monkeypatch):
    """opt_branches=True deduplicates identical rooted topologies and forwards opt_branches=True."""
    calls = []

    def _fake_get_ll(self, tree_file, seq_file, opt_model=False, opt_branches=False):
        calls.append((Path(tree_file).read_text().strip(), opt_model, opt_branches))
        return -10.0 - float(len(calls))

    monkeypatch.setattr(RAxMLRunner, "get_tree_likelihood", _fake_get_ll)
    runner = RAxMLRunner(raxml_path="fake-raxml", temp_dir=str(tmp_path))

    t1 = dendropy.Tree.get(data="((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);", schema="newick")
    t1_rescaled = dendropy.Tree.get(data="((B:0.9,A:0.4):0.5,(D:0.2,C:0.8):0.3);", schema="newick")
    t2 = dendropy.Tree.get(data="((A:0.1,C:0.1):0.1,(B:0.1,D:0.1):0.1);", schema="newick")

    scores = runner.get_tree_likelihoods_batch([t1, t1_rescaled, t2], "seg.fa", opt_branches=True)
    assert len(calls) == 2
    assert all(opt_m is False and opt_b is True for _, opt_m, opt_b in calls)
    assert scores[0] == scores[1]
    assert scores[2] != scores[0]


def test_argbuilder_trellis_opt_branches_cache_key_and_forwarding(tmp_path):
    """ARGBuilder includes trellis_opt_branches in cache key and forwards opt_branches only when enabled."""
    from Espalier.ARGBuilder import ARGBuilder

    seen_kwargs = []

    class _StubRAxML:
        model = "JC"
        precision = 6

        def get_tree_likelihoods_batch(self, trees, seq_file, **kwargs):
            seen_kwargs.append(dict(kwargs))
            return [-5.0 for _ in trees]

    class _StubReconciler:
        tree_units = "substitutions"
        clock_rate = None

    ref = dendropy.Tree.get(data="((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1);", schema="newick")
    t_ml = dendropy.Tree.get(data="((A:0.5,B:0.5):0.5,(C:0.5,D:0.5):0.5);", schema="newick")

    ab_off = ARGBuilder(_StubReconciler(), _StubRAxML(), temp_dir=str(tmp_path), trellis_opt_branches=False)
    ab_on = ARGBuilder(_StubReconciler(), _StubRAxML(), temp_dir=str(tmp_path), trellis_opt_branches=True)

    assert ab_off._trellis_cache_key(["t1.tre"], ["s1.fa"], ref) != ab_on._trellis_cache_key(["t1.tre"], ["s1.fa"], ref)

    ab_off._get_like_array(["s1.fa"], [[t_ml, ref]])
    ab_on._get_like_array(["s1.fa"], [[t_ml, ref]])
    assert "opt_branches" not in seen_kwargs[0]
    assert seen_kwargs[1].get("opt_branches") is True


def test_deduplicate_exact_inputs_collapses_identical_and_keeps_recombinants(tmp_path):
    """Exact deduplication removes only 100%-identical multi-segment genomes and prunes ML trees."""
    aln_dir = tmp_path / "alns"
    tree_dir = tmp_path / "trees"
    out_dir = tmp_path / "out"
    temp_dir = tmp_path / "temp"
    aln_dir.mkdir()
    tree_dir.mkdir()
    out_dir.mkdir()
    temp_dir.mkdir()

    # T1 and T2 are 100% identical across both segments; T3 is a recombinant (matches T1 on seg1, T4 on seg2)
    seg1 = aln_dir / "01_seg1.fasta"
    seg2 = aln_dir / "02_seg2.fasta"
    seg1.write_text(">T1\nAAAAACCCCC\n>T2\nAAAAACCCCC\n>T3\nAAAAACCCCC\n>T4\nGGGGGTTTTT\n")
    seg2.write_text(">T1\nAAAAAAAAAA\n>T2\nAAAAAAAAAA\n>T3\nCCCCCCCCCC\n>T4\nCCCCCCCCCC\n")

    t1 = tree_dir / "01_seg1_ML.tre"
    t2 = tree_dir / "02_seg2_ML.tre"
    t1.write_text("(((T1:0.001,T2:0.001):0.01,T3:0.02):0.1,T4:0.1);\n")
    t2.write_text("((T1:0.001,T2:0.001):0.1,(T3:0.01,T4:0.01):0.1);\n")

    new_seqs, new_trees, summary = RunArgAnalysis.deduplicate_exact_inputs(
        [str(seg1), str(seg2)],
        [str(t1), str(t2)],
        str(out_dir),
        str(temp_dir),
    )
    assert summary["n_input_taxa"] == 4
    assert summary["n_kept_taxa"] == 3
    assert summary["n_removed_taxa"] == 1
    assert summary["n_duplicate_clusters"] == 1
    clusters = json.loads(Path(summary["clusters_path"]).read_text())
    assert clusters["clusters"] == {"T1": ["T1", "T2"]}

    # T3 (recombinant) MUST be preserved in both alignments and pruned trees
    for sf in new_seqs:
        ids = [line[1:].strip() for line in Path(sf).read_text().splitlines() if line.startswith(">")]
        assert sorted(ids) == ["T1", "T3", "T4"]
    for tf in new_trees:
        tr = dendropy.Tree.get(path=tf, schema="newick", preserve_underscores=True)
        assert sorted(nd.taxon.label for nd in tr.leaf_node_iter()) == ["T1", "T3", "T4"]


def test_preflight_only_and_recommendations_and_upper_bound_hint(tmp_path, monkeypatch, caplog):
    """Preflight recommends concrete flags for low-signal/rate-heterogeneous/duplicate data and stops nagging once set."""
    aln_dir = tmp_path / "alns"
    tree_dir = tmp_path / "trees"
    aln_dir.mkdir()
    tree_dir.mkdir()

    # 20 taxa: 2 identical duplicates (T01 == T02, 1/20 = 5% >= 2% threshold),
    # seg1 well-resolved (TL ~ 4.5), seg2 tiny/constant (TL << seg1, 100% <= 1e-6)
    taxa = [f"T{i:02d}" for i in range(1, 21)]
    seg1_lines = []
    seg2_lines = []
    for idx, tx in enumerate(taxa):
        eff = 0 if idx in (0, 1) else idx  # Only T01 and T02 are identical
        chars = ["A"] * 120
        # Add informative clade splits plus a unique marker per lineage so exactly 19/20 are unique
        for bit in range(5):
            if (eff >> bit) & 1:
                for p in range(bit * 12, (bit + 1) * 12):
                    chars[p] = "G"
        chars[60 + eff] = "T"
        s1 = "".join(chars)
        s2 = "A" * 40  # 0 PI sites -> PI/br = 0.0
        seg1_lines.append(f">{tx}\n{s1}\n")
        seg2_lines.append(f">{tx}\n{s2}\n")

    (aln_dir / "01_seg1.fasta").write_text("".join(seg1_lines))
    (aln_dir / "02_seg2.fasta").write_text("".join(seg2_lines))

    def _build_ladder(bl_internal, bl_tip):
        cur = f"({taxa[0]}:{bl_tip},{taxa[1]}:{bl_tip})"
        for tx in taxa[2:]:
            cur = f"({cur}:{bl_internal},{tx}:{bl_tip})"
        return cur + ";\n"

    (tree_dir / "01_seg1_ML.tre").write_text(_build_ladder(0.15, 0.10))
    (tree_dir / "02_seg2_ML.tre").write_text(_build_ladder(1e-7, 1e-7))  # 100% <= 1e-6, TL << seg1

    out_base = tmp_path / "out_preflight"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "substitutions",
            "--skip-tree-inference",
            "--preflight-only",
        ],
    )
    caplog.set_level("INFO")
    out_dir = Path(RunArgAnalysis.main())
    report_path = out_dir / "preflight_report.json"
    assert report_path.exists()
    assert not (out_dir / "arg_treesequence.trees").exists()
    report = json.loads(report_path.read_text())
    assert report["n_taxa"] == 20
    assert report["exact_duplicate_taxa"] == 1
    assert "--beam-mode pareto" in report["recommended_flags"]
    assert "--beam-width 16" in report["recommended_flags"]
    assert "--min-alt-logl-gain 2.0" in report["recommended_flags"]
    assert "--trellis-opt-branches" in report["recommended_flags"]
    assert "--deduplicate-exact" in report["recommended_flags"]
    assert "Recommended flags for this dataset:" in caplog.text

    # Re-run with recommended flags enabled: no flag recommendations should remain
    out_base2 = tmp_path / "out_preflight_clean"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_arg_analysis.py",
            "--alignments", str(aln_dir),
            "--trees", str(tree_dir),
            "--output", str(out_base2),
            "--analysis-mode", "recombination",
            "--tree-time-unit", "substitutions",
            "--skip-tree-inference",
            "--beam-mode", "pareto",
            "--beam-width", "16",
            "--min-alt-logl-gain", "2.0",
            "--trellis-opt-branches",
            "--deduplicate-exact",
            "--preflight-only",
        ],
    )
    out_dir2 = Path(RunArgAnalysis.main())
    report2 = json.loads((out_dir2 / "preflight_report.json").read_text())
    assert report2["n_taxa"] == 19
    assert report2["recommended_flags"] == []
    assert (out_dir2 / "deduplicated_clusters.json").exists()

    # Verify upper-bound clipping logs a concrete --rec-rate-upper recommendation
    caplog.clear()
    args_stub = SimpleNamespace(
        tree_time_unit="divergence",
        generation_time_days=3.0,
        clock_rate=None,
        seed=12345,
        model="auto",
    )
    RunArgAnalysis._finalize_and_write_diagnostics(
        output_dir=str(out_dir2),
        args=args_stub,
        analysis_mode="recombination",
        initial_rate=1e-4,
        rate_bounds=(0.0, 0.01),
        rec_rate_est=0.01,
        n_recomb=200,
        ts=None,
        seq_files=[str(aln_dir / "01_seg1.fasta")],
        segment_lengths=[120],
        boundary_positions=[],
        em_diagnostics={
            "estimate_status": "hit_upper_bound",
            "likelihood_diagnostics": {
                "observed_recombination_events": 200,
                "recomb_exposure": 10000.0,
            },
        },
        em_failed=False,
    )
    assert "--rec-rate-upper" in caplog.text
    assert "0.02" in caplog.text


