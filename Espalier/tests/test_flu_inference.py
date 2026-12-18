from pathlib import Path

import pytest
import tskit

from Espalier.tests.conftest import (
    FLU_SMOKE_ALIGNMENTS,
    FLU_SMOKE_TREES,
    FLU_SUBSAMPLED_ALIGNMENTS,
    FLU_SUBSAMPLED_TREES,
    extract_pipeline_signature,
    has_raxml,
    load_inference_diagnostics,
    run_arg_analysis,
)


pytestmark = [
    pytest.mark.requires_raxml,
    pytest.mark.realdata,
    pytest.mark.skipif(not has_raxml(), reason="raxml-ng is required for inference benchmarks"),
]


# The 40-taxon fixture runs end to end in seconds and covers every pipeline stage, so it
# carries the default coverage. The 434-taxon fixture takes tens of minutes, so it is
# marked slow (deselected by default) and can be requested with -m fullsize.
FLU_FIXTURES = [
    pytest.param(FLU_SMOKE_ALIGNMENTS, FLU_SMOKE_TREES, id="smoke_n40"),
    pytest.param(
        FLU_SUBSAMPLED_ALIGNMENTS,
        FLU_SUBSAMPLED_TREES,
        id="full_n434",
        marks=[pytest.mark.slow, pytest.mark.fullsize],
    ),
]


@pytest.mark.parametrize("alignments,trees", FLU_FIXTURES)
def test_flu_reassortment_pipeline_produces_expected_artifacts(tmp_path, alignments, trees):
    output_dir, completed = run_arg_analysis(
        tmp_path / "flu_output",
        alignments,
        trees,
        extra_args=["--em-iters", "1", "--rec-rate", "1e-4"],
    )

    assert (output_dir / "derived" / "label_map.tsv").exists()
    assert (output_dir / "derived" / "normalized_alignments").is_dir()
    assert (output_dir / "derived" / "normalized_trees").is_dir()
    assert (output_dir / "consensus_reference.tre").exists()
    assert any(path.name.endswith("_ARG_with_recomb.tre") for path in output_dir.iterdir())
    assert "Analysis mode: reassortment" in completed.stderr
    diagnostics = load_inference_diagnostics(output_dir)
    assert diagnostics["rate_model_name"] == "boundary_hotspot"
    # The committed flu trees are RAxML trees in substitutions/site, so the pipeline's
    # default divergence time unit applies.
    assert diagnostics["rate_units"] == "per_boundary_per_substitution_site"

    if (output_dir / "arg_treesequence.trees").exists():
        ts = tskit.load(str(output_dir / "arg_treesequence.trees"))
        assert ts.num_trees >= 1
        assert list(ts.breakpoints()) == sorted(ts.breakpoints())

    if (output_dir / "recombination_summary.txt").exists():
        summary_text = (output_dir / "recombination_summary.txt").read_text()
        assert "ARG Recombination Summary" in summary_text
        assert "Breakpoints:" in summary_text


@pytest.mark.parametrize("alignments,trees", FLU_FIXTURES)
def test_flu_reassortment_pipeline_is_repeatable_at_coarse_artifact_level(
    tmp_path, alignments, trees
):
    first_output, _ = run_arg_analysis(
        tmp_path / "flu_run_1",
        alignments,
        trees,
        extra_args=["--em-iters", "1", "--rec-rate", "1e-4"],
    )
    second_output, _ = run_arg_analysis(
        tmp_path / "flu_run_2",
        alignments,
        trees,
        extra_args=["--em-iters", "1", "--rec-rate", "1e-4"],
    )

    first_signature = extract_pipeline_signature(first_output)
    second_signature = extract_pipeline_signature(second_output)

    assert first_signature["has_label_map"]
    assert second_signature["has_label_map"]
    assert first_signature["summary"] == second_signature["summary"]
    if first_signature["has_trees"] and second_signature["has_trees"]:
        assert first_signature["ts_breakpoints"] == second_signature["ts_breakpoints"]
        assert first_signature["ts_num_trees"] == second_signature["ts_num_trees"]
