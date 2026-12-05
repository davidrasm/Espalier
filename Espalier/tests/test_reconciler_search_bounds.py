"""Search-space bounds for the reconciler's regrafting search.

Each search node scores two candidate regrafts and keeps the lower-likelihood one
whenever the two are within -log(lower_bound_ratio) of each other. When the sequence
data cannot separate the two placements, every level doubles, so an unbounded search
grows as 2**(number of MAF subtrees).

These tests drive the search loop with a stubbed scorer so the control flow can be
checked without RAxML or real alignments.
"""

import dendropy
import pytest

from Espalier.Reconciler import Reconciler

TAXA = ("A", "B", "C", "D", "E")

REF_NEWICK = "((A:1.0,B:1.0):1.0,(C:1.0,(D:1.0,E:1.0):1.0):1.0);"
ALT_NEWICK = "((A:1.0,C:1.0):1.0,(B:1.0,(D:1.0,E:1.0):1.0):1.0);"


@pytest.fixture
def seq_file(tmp_path):
    path = tmp_path / "seqs.fasta"
    path.write_text("".join(f">{taxon}\nACGTACGTAC\n" for taxon in TAXA))
    return str(path)


@pytest.fixture
def trees():
    namespace = dendropy.TaxonNamespace()
    get = lambda data: dendropy.Tree.get(
        data=data,
        schema="newick",
        rooting="default-rooted",
        taxon_namespace=namespace,
        preserve_underscores=True,
    )
    return get(REF_NEWICK), get(ALT_NEWICK)


def _maf(ref, n_subtrees):
    """A MAF of n components drives a search of depth n-1."""
    return [ref.clone(depth=2) for _ in range(n_subtrees)]


def _stub_scorer(ref_like, alt_like, calls):
    """Replace the RAxML-backed scorer with fixed likelihoods."""

    def scorer(self, parent, sub_tree, ref, alt, seq_dict, start_pos, end_pos,
               left_dists, right_dists):
        calls.append(parent.index)
        tree = parent.tree
        return tree.clone(depth=2), ref_like, tree.clone(depth=2), alt_like

    return scorer


def _run(monkeypatch, trees, seq_file, maf_size, ref_like, alt_like, **kwargs):
    ref, alt = trees
    calls = []
    monkeypatch.setattr(Reconciler, "_score_candidates",
                        _stub_scorer(ref_like, alt_like, calls))
    reconciler = Reconciler(raxml=None, **kwargs)
    sampled = reconciler(ref, alt, _maf(ref, maf_size), seq_file)
    return sampled, calls


def test_decisive_likelihoods_keep_search_linear(monkeypatch, trees, seq_file):
    # A clear winner at every level means no branching at all.
    sampled, calls = _run(monkeypatch, trees, seq_file, 6, -100.0, -500.0,
                          beam_width=None, max_search_nodes=None)

    assert len(sampled) == 1
    assert len(calls) == 5  # one expansion per MAF subtree after the first


def test_tied_likelihoods_double_at_every_level(monkeypatch, trees, seq_file):
    # Equal likelihoods give a ratio of exactly 1.0, which always clears
    # lower_bound_ratio, so an unbounded search grows as 2**depth.
    sampled, _ = _run(monkeypatch, trees, seq_file, 6, -100.0, -100.0,
                      beam_width=None, max_search_nodes=None)

    assert len(sampled) == 2 ** 5


def test_beam_width_bounds_retained_trees(monkeypatch, trees, seq_file):
    sampled, calls = _run(monkeypatch, trees, seq_file, 8, -100.0, -100.0,
                          beam_width=4, max_search_nodes=None)

    assert len(sampled) <= 4
    # Without the beam this would be 2**7 - 1 = 127 expansions.
    assert len(calls) <= 4 * 7


def test_search_budget_still_returns_a_complete_tree(monkeypatch, trees, seq_file):
    maf_size = 10
    sampled, calls = _run(monkeypatch, trees, seq_file, maf_size, -100.0, -100.0,
                          beam_width=None, max_search_nodes=12)

    # Budget exhaustion falls back to a single greedy descent rather than
    # returning nothing, so the caller always gets a usable tree.
    assert len(sampled) == 1
    assert sampled[0].index == maf_size - 1
    assert sampled[0].source == "Reconciled"
    # Budgeted expansions plus at most one greedy descent to full depth.
    assert len(calls) <= 12 + maf_size


def test_defaults_do_not_truncate_well_behaved_searches(monkeypatch, trees, seq_file):
    default = Reconciler(raxml=None)
    assert default.beam_width == 256
    assert default.max_search_nodes == 25000

    sampled, _ = _run(monkeypatch, trees, seq_file, 6, -100.0, -100.0)

    # 32 tied leaves stays well inside the default beam, so the defaults are
    # inactive here and the search behaves exactly as it did before.
    assert len(sampled) == 2 ** 5
