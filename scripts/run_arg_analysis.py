#!/usr/bin/env python3
"""
ARG Reconstruction and Recombination Rate Estimation Script

This script demonstrates the full Espalier pipeline:
1. Infer ML trees for each genomic segment using RAxML-NG
2. Build a consensus reference tree
3. Reconstruct the ARG using the Viterbi algorithm
4. Estimate recombination rate using EM algorithm with SCAR model
5. Extract and visualize recombination nodes/breakpoints

For reassortment analysis (e.g., segmented viruses), each segment file
represents a breakpoint boundary.

Usage:
    # Default (Hantavirus test data):
    python run_arg_analysis.py

    # Custom dataset:
    python run_arg_analysis.py --alignments TestFiles/FluTest/alignments --trees TestFiles/FluTest/trees

    # With custom parameters:
    python run_arg_analysis.py --alignments /path/to/alignments --trees /path/to/trees --em-iters 10 --rec-rate 1e-5

Author: Generated for Espalier analysis
"""

import os
import shutil
import sys
import tempfile
import argparse
import datetime
import inspect
import logging
import numpy as np

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# Add scripts directory for ab_testing module
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from Espalier.ARGBuilder import ARGBuilder
from Espalier.Reassortment import (
    ANALYSIS_MODE_REASSORTMENT,
    ANALYSIS_MODE_RECOMBINATION,
    find_matching_tree,
    prepare_analysis_inputs,
)
from Espalier.Reconciler import Reconciler
from Espalier.RAxML import RAxMLRunner, serialize_tree_for_raxml
from Espalier.ReassortmentEvents import cluster_reassortment_events
from Espalier.SCARLikelihood import BoundarySCAR, SCAR
from Espalier.TreeTime import estimate_tree_clock_scale
from Espalier import TreeOps, Utils
from Espalier.ARGNodeTypes import (
    get_edges_left,
    get_edges_parent,
    get_edges_right,
    get_nodes_time,
    summarize_recombination_events,
)
from Espalier.AnalysisUtils import write_json

# Modern converter for improved TreeSequence conversion
try:
    from Espalier.ModernDendro2TSConverter import convert as modern_convert
    MODERN_CONVERTER_AVAILABLE = True
except ImportError:
    modern_convert = None
    MODERN_CONVERTER_AVAILABLE = False

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


DEFAULT_RECOMBINATION_REC_RATE = 1e-4
DEFAULT_REASSORTMENT_REC_RATE_PER_YEAR = 0.1
DEFAULT_REASSORTMENT_RATE_UPPER_PER_YEAR = 3.0
DEFAULT_REASSORTMENT_REC_RATE_PER_DIVERGENCE = 0.1
DEFAULT_REASSORTMENT_RATE_UPPER_PER_DIVERGENCE = 500.0

TREE_TIME_UNIT_DIVERGENCE = "divergence"
TREE_TIME_UNIT_SUBSTITUTIONS = "substitutions"
TREE_TIME_UNIT_TIME = "time"
TREE_TIME_UNIT_DATED = "dated"
TREE_TIME_UNIT_GENERATIONS = "generations"


def normalize_cli_tree_time_unit(tree_time_unit):
    mapping = {
        TREE_TIME_UNIT_DIVERGENCE: TREE_TIME_UNIT_DIVERGENCE,
        TREE_TIME_UNIT_SUBSTITUTIONS: TREE_TIME_UNIT_DIVERGENCE,
        TREE_TIME_UNIT_TIME: TREE_TIME_UNIT_TIME,
        TREE_TIME_UNIT_DATED: TREE_TIME_UNIT_TIME,
        TREE_TIME_UNIT_GENERATIONS: TREE_TIME_UNIT_GENERATIONS,
    }
    key = str(tree_time_unit).strip().lower()
    if key not in mapping:
        raise ValueError(f"Unsupported tree time unit '{tree_time_unit}'")
    return mapping[key]


def annual_rate_to_generation_rate(rate_per_year, generation_time_days):
    return float(rate_per_year) * (float(generation_time_days) / 365.25)


def generation_rate_to_annual_rate(rate_per_generation, generation_time_days):
    return float(rate_per_generation) * (365.25 / float(generation_time_days))


def get_reassortment_rate_units(tree_time_unit):
    unit = normalize_cli_tree_time_unit(tree_time_unit)
    if unit == TREE_TIME_UNIT_DIVERGENCE:
        return (
            "per_boundary_per_substitution_site",
            "per boundary per substitution/site",
        )
    if unit == TREE_TIME_UNIT_TIME:
        return (
            "per_boundary_per_year",
            "per boundary per year",
        )
    if unit == TREE_TIME_UNIT_GENERATIONS:
        return (
            "per_boundary_per_generation",
            "per boundary per generation",
        )
    raise ValueError(f"Unsupported tree time unit '{tree_time_unit}'")


def get_reassortment_genome_rate_units(tree_time_unit):
    unit = normalize_cli_tree_time_unit(tree_time_unit)
    if unit == TREE_TIME_UNIT_DIVERGENCE:
        return (
            "per_lineage_per_substitution_site",
            "per lineage per substitution/site",
        )
    if unit == TREE_TIME_UNIT_TIME:
        return (
            "per_lineage_per_year",
            "per lineage per year",
        )
    if unit == TREE_TIME_UNIT_GENERATIONS:
        return (
            "per_lineage_per_generation",
            "per lineage per generation",
        )
    raise ValueError(f"Unsupported tree time unit '{tree_time_unit}'")


def get_recombination_rate_units(tree_time_unit):
    unit = normalize_cli_tree_time_unit(tree_time_unit)
    if unit == TREE_TIME_UNIT_DIVERGENCE:
        return (
            "per_site_per_substitution_site",
            "per site per substitution/site",
        )
    if unit == TREE_TIME_UNIT_TIME:
        return (
            "per_site_per_year",
            "per site per year",
        )
    if unit == TREE_TIME_UNIT_GENERATIONS:
        return (
            "per_site_per_generation",
            "per site per generation",
        )
    raise ValueError(f"Unsupported tree time unit '{tree_time_unit}'")


class EMAnalysisError(RuntimeError):
    """Raised when EM ARG reconstruction / rate estimation fails."""


def annualize_reassortment_rate(rate, tree_time_unit, generation_time_days, clock_rate):
    if rate is None:
        return None
    unit = normalize_cli_tree_time_unit(tree_time_unit)
    if unit == TREE_TIME_UNIT_TIME:
        return float(rate)
    if unit == TREE_TIME_UNIT_GENERATIONS:
        return generation_rate_to_annual_rate(rate, generation_time_days)
    if unit == TREE_TIME_UNIT_DIVERGENCE and clock_rate is not None:
        return float(rate) * float(clock_rate)
    return None


def annualize_recombination_rate(rate, tree_time_unit, clock_rate=None):
    """Convert a recombination rate to per-site-per-year when time or clock scale is known.

    Unlike ``annualize_reassortment_rate``, this never applies influenza's
    generation-time scaling to generation-unit recombination trees.
    """
    if rate is None:
        return None
    unit = normalize_cli_tree_time_unit(tree_time_unit)
    if unit == TREE_TIME_UNIT_TIME:
        return float(rate)
    if unit == TREE_TIME_UNIT_DIVERGENCE and clock_rate is not None:
        return float(rate) * float(clock_rate)
    return None


def get_segment_lengths(seq_files):
    from Bio import SeqIO

    lengths = []
    for seq_file in seq_files:
        with open(seq_file) as handle:
            lengths.append(len(next(SeqIO.parse(handle, "fasta"))))
    return lengths


def get_boundary_positions(segment_lengths):
    cumulative = 0
    boundary_positions = []
    for length in segment_lengths[:-1]:
        cumulative += int(length)
        boundary_positions.append(cumulative)
    return boundary_positions


def resolve_rate_configuration(args):
    unit = normalize_cli_tree_time_unit(args.tree_time_unit)
    if args.analysis_mode == ANALYSIS_MODE_REASSORTMENT:
        lower = args.rec_rate_lower if args.rec_rate_lower is not None else 0.0
        upper = args.rec_rate_upper
        if upper is None:
            if unit == TREE_TIME_UNIT_GENERATIONS:
                upper = annual_rate_to_generation_rate(
                    DEFAULT_REASSORTMENT_RATE_UPPER_PER_YEAR,
                    args.generation_time_days,
                )
            elif unit == TREE_TIME_UNIT_TIME:
                upper = DEFAULT_REASSORTMENT_RATE_UPPER_PER_YEAR
            else:
                upper = DEFAULT_REASSORTMENT_RATE_UPPER_PER_DIVERGENCE
        initial_rate = args.rec_rate
        if initial_rate is None:
            if unit == TREE_TIME_UNIT_GENERATIONS:
                initial_rate = annual_rate_to_generation_rate(
                    DEFAULT_REASSORTMENT_REC_RATE_PER_YEAR,
                    args.generation_time_days,
                )
            elif unit == TREE_TIME_UNIT_TIME:
                initial_rate = DEFAULT_REASSORTMENT_REC_RATE_PER_YEAR
            else:
                clock_rate = getattr(args, "clock_rate", None)
                if clock_rate is not None and float(clock_rate) > 0.0:
                    derived = DEFAULT_REASSORTMENT_REC_RATE_PER_YEAR / float(clock_rate)
                    initial_rate = float(np.clip(derived, float(lower), float(upper)))
                else:
                    initial_rate = DEFAULT_REASSORTMENT_REC_RATE_PER_DIVERGENCE
        return float(initial_rate), (float(lower), float(upper))

    initial_rate = args.rec_rate if args.rec_rate is not None else DEFAULT_RECOMBINATION_REC_RATE
    lower = args.rec_rate_lower if args.rec_rate_lower is not None else 0.0
    upper = args.rec_rate_upper if args.rec_rate_upper is not None else 0.01
    return float(initial_rate), (float(lower), float(upper))


def write_inference_diagnostics(output_dir, diagnostics):
    path = os.path.join(output_dir, "em_diagnostics.json")
    write_json(path, diagnostics)
    return path


def write_reassortment_event_clusters(output_dir, cluster_summary):
    path = os.path.join(output_dir, "reassortment_event_clusters.json")
    write_json(path, cluster_summary)
    return path


def _segment_name_from_file(seq_file):
    name = os.path.basename(seq_file)
    for suffix in (".fasta.aln", ".fa.aln", ".fasta", ".aln", ".fa"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name.replace("_aligned_common", "")


def _segment_names_from_files(seq_files):
    return [_segment_name_from_file(seq_file) for seq_file in seq_files]


def add_reassortment_cluster_diagnostics(
    diagnostics,
    cluster_summary,
    ordered_structural_recombination_events=None,
):
    diagnostics.update(
        {
            "maf_event_cluster_count": cluster_summary["event_cluster_count"],
            "pairwise_maf_event_cluster_count": cluster_summary.get(
                "pairwise_maf_event_cluster_count",
                cluster_summary["event_cluster_count"],
            ),
            "maf_event_clusters": cluster_summary["event_clusters"],
            "segment_set_event_count": cluster_summary.get("segment_set_event_count", 0),
            "segment_set_events": cluster_summary.get("segment_set_events", []),
            "segment_topology_groups": cluster_summary["segment_topology_groups"],
        }
    )
    if ordered_structural_recombination_events is not None:
        diagnostics["ordered_structural_recombination_events"] = int(
            ordered_structural_recombination_events
        )
    return diagnostics


def _canonical_exposure_treesequence(clean_tree_path, tree_intervals, tree_units=TREE_TIME_UNIT_DIVERGENCE):

    """
        Build a TreeSequence whose recombination times are placed at interval midpoints.

        The reported ARG may use seeded random times, which change edge structure and
        therefore the SCAR recombination exposure. Exposure used as the denominator of
        the order-invariant rate must not inherit that seed noise, so it is computed
        from this canonical placement on the same clean tree path.
    """

    from Espalier.ARGBuilder import add_path_rec_nodes
    from Espalier.ModernDendro2TSConverter import convert as modern_convert

    path = [TreeOps.clone_tree(tree) for tree in clean_tree_path]
    path, _ = add_path_rec_nodes(path, time_placement="midpoint", tree_units=tree_units)
    try:
        converter_result = modern_convert(path, tree_intervals, tree_units=tree_units)
    except Exception as exc:
        logger.warning("  Canonical exposure TreeSequence conversion failed: %s", exc)
        return None
    return converter_result[0] if isinstance(converter_result, tuple) else converter_result


def _compute_order_invariant_genome_exposure(clean_tree_path, scar_model=None):
    """Compute order-invariant whole-genome lineage-time exposure from local segment trees.

    Matches CoalRe's observability-adjusted denominator:
    ``E_genome = (1 - 2^(1 - K)) * mean(L(T_s))``.
    Delegates to ``scar_model.compute_genome_exposure_from_trees`` when available.
    """
    if not clean_tree_path:
        return None, None, None
    n_segments = len(clean_tree_path)
    tree_lengths = sorted(float(tree.length()) for tree in clean_tree_path)
    mean_tree_length = float(np.mean(tree_lengths)) if tree_lengths else 0.0
    obs_factor = (1.0 - 2.0 ** (1 - n_segments)) if n_segments >= 2 else 0.0
    compute_fn = getattr(scar_model, "compute_genome_exposure_from_trees", None)
    if callable(compute_fn):
        raw_val = compute_fn(clean_tree_path, n_segments=n_segments)
        genome_exposure = float(raw_val[0] if isinstance(raw_val, tuple) else raw_val)
    else:
        genome_exposure = float(obs_factor * mean_tree_length)
    return genome_exposure, mean_tree_length, obs_factor


def _classify_rate_against_bounds(rate, bounds, scar_model=None):
    """Classify a rate against optimization bounds without leaking stale unidentifiable flags."""
    if scar_model is not None and hasattr(scar_model, "_classify_rate_estimate"):
        last_diag = getattr(scar_model, "last_likelihood_diagnostics", None)
        if last_diag is None or last_diag.get("rate_identifiable") is not False:
            return scar_model._classify_rate_estimate(rate)
    lower, upper = float(bounds[0]), float(bounds[1])
    lower_tol = max(1e-12, abs(lower) * 1e-12)
    upper_tol = max(1e-12, abs(upper) * 1e-12) if np.isfinite(upper) else 0.0
    if np.isfinite(lower) and rate <= lower + lower_tol:
        return "hit_lower_bound"
    if np.isfinite(upper) and rate >= upper - upper_tol:
        return "hit_upper_bound"
    return "interior"


def apply_order_invariant_rate_estimate(
    scar_model,
    ts,
    cluster_summary,
    diagnostics,
    mle_rate,
    argb=None,
    tree_intervals=None,
):

    """
        Re-estimate the reassortment rate from the order-invariant segment-set event count.

        The structural event count read off the ARG depends on the order the segments were
        concatenated in, because only adjacent segment trees are contrasted, and it drops
        further events when the converter squashes edges. The segment-set count from MAF
        clustering is invariant to that ordering. Computing whole-genome lineage-time
        exposure directly from ``clean_tree_path`` as ``(1 - 2^(1 - K)) * mean(tree.length())``
        makes both the whole-genome per-lineage rate (comparable to CoalRe's rho) and the
        derived per-boundary rate (``genome_rate / (K - 1)``) completely invariant to segment
        order and placement seed, including for 0-event runs.

        The MLE is retained alongside as scar_mle_rate so the two can be compared.

        Returns the per-boundary rate (matching ``scar_model.rate_units``), or None to leave
        the MLE in place.
    """

    if cluster_summary is None:
        return None

    event_count = cluster_summary.get("segment_set_event_count")
    if event_count is None:
        return None
    event_count = int(event_count)

    clean_tree_path = getattr(argb, "last_clean_tree_path", None) if argb is not None else None
    if not clean_tree_path and ts is None:
        return None

    if clean_tree_path:
        n_segments = len(clean_tree_path)
        n_boundaries = max(
            1,
            int(getattr(scar_model, "n_boundaries", 0) or max(1, n_segments - 1)),
        )
        genome_exposure, mean_tree_length, obs_factor = _compute_order_invariant_genome_exposure(
            clean_tree_path, scar_model=scar_model
        )
        if genome_exposure is None or not np.isfinite(genome_exposure) or genome_exposure <= 0.0:
            logger.warning(
                "  Order-invariant rate estimate unavailable (no positive genome exposure); "
                "keeping the ARG-based MLE"
            )
            return None
        # BoundarySCAR / msprime boundary hotspots always split across a boundary
        # (no 1 - 2^(1 - K) non-splitting fraction), so the order-invariant
        # per-boundary exposure is (K - 1) * mean(tree.length()), whereas CoalRe's
        # whole-genome exposure is (1 - 2^(1 - K)) * mean(tree.length()).
        effective_mean_length = (
            float(genome_exposure) / float(obs_factor)
            if obs_factor is not None and obs_factor > 0.0
            else float(mean_tree_length)
        )
        per_boundary_exposure = float(effective_mean_length) * float(n_boundaries)
        exposure_source = "clean_tree_path_genome"
        scar_model.last_recomb_exposure = per_boundary_exposure
    else:
        n_boundaries = max(1, int(getattr(scar_model, "n_boundaries", 1) or 1))
        per_boundary_exposure = scar_model.compute_recomb_exposure(ts)
        if per_boundary_exposure is None or not np.isfinite(per_boundary_exposure) or per_boundary_exposure <= 0.0:
            logger.warning(
                "  Order-invariant rate estimate unavailable (no positive recombination exposure); "
                "keeping the ARG-based MLE"
            )
            return None
        per_boundary_exposure = float(per_boundary_exposure)
        n_segments_est = n_boundaries + 1
        obs_factor = 1.0 - 2.0 ** (1 - n_segments_est)
        mean_tree_length = per_boundary_exposure / float(n_boundaries)
        genome_exposure = float(obs_factor) * float(mean_tree_length)
        exposure_source = "reported_arg"

    unconstrained_genome_rate = float(event_count) / float(genome_exposure)
    unconstrained_per_boundary_rate = float(event_count) / float(per_boundary_exposure)
    lower, upper = float(scar_model.bounds[0]), float(scar_model.bounds[1])
    per_boundary_rate = float(np.clip(unconstrained_per_boundary_rate, lower, upper))
    genome_lower = lower * float(n_boundaries)
    genome_upper = upper * float(n_boundaries)
    genome_rate = float(np.clip(unconstrained_genome_rate, genome_lower, genome_upper))

    diagnostics["exposure_source"] = exposure_source
    diagnostics["scar_mle_rate"] = mle_rate
    diagnostics["scar_mle_status"] = diagnostics.get("estimate_status")
    diagnostics["recomb_exposure"] = per_boundary_exposure
    diagnostics["genome_exposure"] = float(genome_exposure)
    if mean_tree_length is not None:
        diagnostics["mean_segment_tree_length"] = float(mean_tree_length)
    if obs_factor is not None:
        diagnostics["coalre_observability_factor"] = float(obs_factor)
    diagnostics["n_boundaries"] = int(n_boundaries)
    diagnostics["rate_event_count"] = int(event_count)
    diagnostics["estimated_genome_rate"] = genome_rate
    diagnostics["unconstrained_genome_rate"] = float(unconstrained_genome_rate)
    diagnostics["estimated_per_boundary_rate"] = per_boundary_rate
    diagnostics["unconstrained_per_boundary_rate"] = float(unconstrained_per_boundary_rate)
    diagnostics["estimate_source"] = "segment_set_moment"
    diagnostics["estimate_status"] = _classify_rate_against_bounds(
        per_boundary_rate, scar_model.bounds, scar_model=scar_model
    )
    logger.info(
        "  Order-invariant reassortment rate: %.6g per lineage (whole-genome, E_genome=%.4f) / "
        "%.6g per boundary (E_boundary=%.4f) from %d segment-set events "
        "(ARG-based MLE was %s; exposure=%s)",
        genome_rate,
        genome_exposure,
        per_boundary_rate,
        per_boundary_exposure,
        event_count,
        "unavailable" if mle_rate is None else f"{mle_rate:.6g}",
        exposure_source,
    )
    return per_boundary_rate


def summarize_reassortment_event_clusters(argb, seq_files, output_dir, n_recomb=None):
    clean_tree_path = getattr(argb, "last_clean_tree_path", None)
    if not clean_tree_path:
        logger.warning("  MAF reassortment clustering skipped: no clean tree path available")
        return None

    logger.info("=" * 60)
    logger.info("Step 6: MAF-based reassortment event clustering")
    logger.info("=" * 60)
    cluster_summary = cluster_reassortment_events(
        clean_tree_path,
        segment_names=_segment_names_from_files(seq_files),
    )
    cluster_path = write_reassortment_event_clusters(output_dir, cluster_summary)
    logger.info(
        "  MAF-clustered reassortment events: %s",
        cluster_summary["event_cluster_count"],
    )
    logger.info(
        "  Segment-set reassortment events: %s",
        cluster_summary.get("segment_set_event_count", 0),
    )
    if n_recomb is not None:
        logger.info("  Ordered structural recombination events: %s", int(n_recomb))
    logger.info("  Reassortment event clusters saved: %s", cluster_path)
    return cluster_summary


def setup_directories(base_dir, output_base=None):
    """Create output and temp directories.

    Parameters:
        base_dir: Base directory of the project
        output_base: Base directory for outputs (default: TestFiles/Outputs)

    Returns:
        output_dir: Timestamped output directory
        temp_dir: Temp directory within output_dir
    """
    timestamp = datetime.datetime.now().strftime('%Y-%m-%d_%H%M%S')

    if output_base is None:
        output_base = os.path.join(base_dir, 'TestFiles', 'Outputs')

    os.makedirs(output_base, exist_ok=True)

    output_dir = os.path.join(output_base, f'arg_output_{timestamp}')
    temp_dir = os.path.join(output_dir, 'temp')

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(temp_dir, exist_ok=True)

    return output_dir, temp_dir


def infer_ml_trees(seq_files, output_dir, temp_dir, raxml_path='raxml-ng', raxml_threads=1):
    """
    Infer ML trees for each segment using RAxML-NG.

    Parameters:
        seq_files: List of FASTA alignment files
        output_dir: Directory for output trees
        temp_dir: Directory for temp files
        raxml_path: Path to raxml-ng executable
        raxml_threads: Threads passed to raxml-ng

    Returns:
        List of ML tree file paths
    """
    logger.info("=" * 60)
    logger.info("Step 1: Inferring ML trees for each segment")
    logger.info("=" * 60)
    logger.info(f"  RAxML threads: {raxml_threads}")

    raxml = RAxMLRunner(raxml_path=raxml_path, temp_dir=temp_dir, threads=raxml_threads)
    ml_tree_files = []
    segment_names = _segment_names_from_files(seq_files)

    for i, (seq_file, segment_name) in enumerate(zip(seq_files, segment_names)):
        logger.info(f"  Inferring tree for segment {i+1}/{len(seq_files)}: {segment_name}")

        tree_file = os.path.join(output_dir, f'{segment_name}_ML.tre')

        try:
            # Run RAxML-NG to get ML tree
            raxml.get_raxml_tree(seq_file, tree_file)
            ml_tree_files.append(tree_file)
            logger.info(f"    -> Saved: {tree_file}")
        except Exception as e:
            logger.error(f"    -> Failed to infer tree: {e}")
            raise

    return ml_tree_files


def get_reference_tree(ml_tree_files, output_dir):
    """
    Compute a consensus reference tree from local ML trees.

    Parameters:
        ml_tree_files: List of ML tree file paths
        output_dir: Directory for output

    Returns:
        dendropy.Tree: Consensus reference tree
    """
    logger.info("=" * 60)
    logger.info("Step 2: Building consensus reference tree")
    logger.info("=" * 60)

    ref = Utils.get_consensus_tree(ml_tree_files, root=True)

    # Save reference tree
    ref_file = os.path.join(output_dir, 'consensus_reference.tre')
    ref.write(path=ref_file, schema='newick', suppress_annotations=True, suppress_rooting=True)
    logger.info(f"  Consensus tree saved: {ref_file}")

    return ref


def reconstruct_arg_basic(argb, ml_tree_files, seq_files, ref, rec_rate, output_dir, boundary_mode=False):
    """
    Basic ARG reconstruction using fixed recombination rate.

    Parameters:
        argb: ARGBuilder instance
        ml_tree_files: List of ML tree files
        seq_files: List of sequence files
        ref: Reference tree
        rec_rate: Fixed recombination rate
        output_dir: Output directory
        boundary_mode: Treat rate as per-boundary (reassortment) rather than per-site

    Returns:
        tree_path: List of local trees in the ARG
    """
    logger.info("=" * 60)
    logger.info("Step 3a: Basic ARG reconstruction (fixed rec rate)")
    logger.info("=" * 60)
    logger.info(f"  Using recombination rate: {rec_rate:.2e}")

    tree_path = argb.reconstruct_ARG(
        ml_tree_files, seq_files, ref, rec_rate, boundary_mode=boundary_mode
    )

    # Save reconstructed local trees
    logger.info("  Saving ARG local trees...")
    arg_tree_files = []
    segment_names = _segment_names_from_files(seq_files)
    for idx, tree in enumerate(tree_path):
        seg_name = segment_names[idx]
        tree_file = os.path.join(output_dir, f'{seg_name}_ARG_local.tre')
        tree.write(path=tree_file, schema='newick', suppress_annotations=True, suppress_rooting=True)
        arg_tree_files.append(tree_file)
        logger.info(f"    -> {tree_file}")

    logger.info(f"  Tree sources: {' -> '.join(argb.tree_source_path)}")

    return tree_path, arg_tree_files


def run_em_estimation(
    argb,
    ml_tree_files,
    seq_files,
    ref,
    scar_model,
    output_dir,
    em_iters=10,
    use_modern_converter=False,
    generation_time_days=3.0,
):
    """
    Run EM algorithm for joint ARG reconstruction and recombination rate estimation.

    Parameters:
        argb: ARGBuilder instance
        ml_tree_files: List of ML tree files
        seq_files: List of sequence files
        ref: Reference tree
        scar_model: SCAR coalescent model
        output_dir: Output directory
        em_iters: Number of EM iterations
        use_modern_converter: Use the modernized TreeSequence converter

    Returns:
        ts: TreeSequence with full ARG
        rec_rate_est: Estimated recombination/reassortment rate in model-native units
        n_recomb: Number of inferred recombination events
        diagnostics: Estimation diagnostics and provenance
    """
    logger.info("=" * 60)
    logger.info("Step 3b: EM-based ARG reconstruction & rate estimation")
    logger.info("=" * 60)
    logger.info(f"  Initial recombination rate: {scar_model.rec_rate:.2e}")
    logger.info(f"  Running {em_iters} EM iterations...")
    if use_modern_converter:
        if MODERN_CONVERTER_AVAILABLE:
            logger.info("  Using modern TreeSequence converter")
            ts_converter = modern_convert
            ts_converter_name = "modern"
        else:
            logger.warning("  Modern converter unavailable; using legacy converter")
            ts_converter = None
            ts_converter_name = None
    else:
        logger.info("  Using legacy TreeSequence converter")
        from Espalier import Dendro2TSConverter
        ts_converter = Dendro2TSConverter.convert
        ts_converter_name = "legacy"

    ts, rec_rate_est, n_recomb, tree_path_with_recs, diagnostics = argb.run_EM(
        ml_tree_files,
        seq_files,
        ref,
        scar_model,
        iters=em_iters,
        return_tree_path=True,
        return_diagnostics=True,
        ts_converter=ts_converter,
        ts_converter_name=ts_converter_name,
    )

    if rec_rate_est is not None:
        logger.info(
            f"  Final estimated rate: {rec_rate_est:.6f} {scar_model.rate_display_units}"
        )
        if scar_model.rate_units == "per_boundary_per_generation":
            annual_rate = generation_rate_to_annual_rate(rec_rate_est, generation_time_days)
            logger.info(
                f"  Annualized reassortment rate: {annual_rate:.6f} per boundary per year "
                f"(generation time {generation_time_days:.3f} days)"
            )
    logger.info(f"  Inferred recombination events: {int(n_recomb)}")

    # Save trees with recombination nodes (even if TreeSequence conversion fails)
    if tree_path_with_recs is not None:
        logger.info("  Saving ARG trees with recombination nodes...")
        segment_names = _segment_names_from_files(seq_files)
        for idx, tree in enumerate(tree_path_with_recs):
            seg_name = segment_names[idx]
            tree_file = os.path.join(output_dir, f'{seg_name}_ARG_with_recomb.tre')
            tree.write(path=tree_file, schema='newick', suppress_annotations=True, suppress_rooting=True)
            logger.info(f"    -> {tree_file}")

            # Count recombination nodes (unifurcations) in the tree
            n_rec_nodes = sum(1 for node in tree.preorder_node_iter() if len(node.child_nodes()) == 1 and node.parent_node is not None)
            logger.info(f"       Recombination nodes in {seg_name}: {n_rec_nodes}")

    # Save TreeSequence if available
    if ts is not None:
        ts_file = os.path.join(output_dir, 'arg_treesequence.trees')
        ts.dump(ts_file)
        logger.info(f"  TreeSequence saved: {ts_file}")
    else:
        logger.warning("  TreeSequence conversion failed - no .trees file saved")
        if tree_path_with_recs is None:
            logger.error("  No annotated tree path was produced during EM")

    return ts, rec_rate_est, n_recomb, diagnostics


def apply_rate_unit_metadata(scar_model, tree_time_unit):
    if getattr(scar_model, "rate_model_name", None) == "boundary_hotspot":
        rate_units, rate_display_units = get_reassortment_rate_units(tree_time_unit)
    else:
        rate_units, rate_display_units = get_recombination_rate_units(tree_time_unit)
    scar_model.rate_units = rate_units
    scar_model.rate_display_units = rate_display_units


def extract_recombination_info(ts, seq_files, output_dir):
    """
    Extract and summarize recombination nodes and breakpoints from TreeSequence.

    Parameters:
        ts: tskit TreeSequence
        seq_files: List of sequence files (for segment info)
        output_dir: Output directory

    Returns:
        dict: Recombination summary information
    """
    logger.info("=" * 60)
    logger.info("Step 4: Extracting recombination information")
    logger.info("=" * 60)

    node_times = get_nodes_time(ts)
    edges_parent = get_edges_parent(ts)
    edges_left = get_edges_left(ts)
    edges_right = get_edges_right(ts)

    recomb_summary = summarize_recombination_events(ts)
    recomb_node_ids = recomb_summary["recomb_node_ids"]
    n_recomb_events = recomb_summary["n_events"]
    unpaired_recomb_node_ids = recomb_summary["unpaired_recomb_node_ids"]

    logger.info(
        "  Recombination nodes found: %s; structural events: %s; unpaired nodes: %s",
        recomb_summary["n_recomb_nodes"],
        n_recomb_events,
        len(unpaired_recomb_node_ids),
    )

    # Get breakpoints (where tree topology changes)
    breakpoints = list(ts.breakpoints())
    logger.info(f"  Genomic breakpoints: {len(breakpoints) - 2} internal breakpoints")
    logger.info(f"  Breakpoint positions: {breakpoints}")

    # Extract recombination node details
    recomb_info = []
    for node_id in recomb_node_ids:
        time = node_times[node_id]

        # Find edges involving this recombination node
        parent_edges = edges_parent == node_id

        if np.any(parent_edges):
            edge_idx = np.where(parent_edges)[0][0]
            left = edges_left[edge_idx]
            right = edges_right[edge_idx]
        else:
            left, right = None, None

        recomb_info.append({
            'node_id': node_id,
            'time': time,
            'genomic_left': left,
            'genomic_right': right
        })

    # Save recombination summary
    summary_file = os.path.join(output_dir, 'recombination_summary.txt')
    with open(summary_file, 'w') as f:
        f.write("ARG Recombination Summary\n")
        f.write("=" * 60 + "\n\n")

        f.write("Genomic Segments:\n")
        for i, sf in enumerate(seq_files):
            f.write(f"  Segment {i+1}: {os.path.basename(sf)}\n")
        f.write("\n")

        f.write(f"Total recombination events: {n_recomb_events}\n")
        f.write(f"Recombinant flagged nodes: {recomb_summary['n_recomb_nodes']}\n")
        f.write(f"Unpaired recombinant nodes: {unpaired_recomb_node_ids}\n")
        f.write(f"Breakpoints: {breakpoints}\n\n")

        f.write("Structural Recombination Events:\n")
        f.write("-" * 60 + "\n")
        for event in recomb_summary["events"]:
            parent_text = ", ".join(str(parent) for parent in event["parents"])
            f.write(f"  Child {event['child']}: parents=[{parent_text}]\n")
        f.write("\n")

        f.write("Recombination Node Details:\n")
        f.write("-" * 60 + "\n")
        for info in recomb_info:
            f.write(f"  Node {info['node_id']}: time={info['time']:.4f}, ")
            f.write(f"interval=[{info['genomic_left']}, {info['genomic_right']})\n")

    logger.info(f"  Summary saved: {summary_file}")

    # Print local tree topologies
    logger.info("\n  Local trees across genome:")
    for tree in ts.trees():
        interval = tree.interval
        logger.info(f"    [{interval.left:.0f}, {interval.right:.0f}): {tree.num_roots} root(s)")

    return {
        'n_recomb_events': n_recomb_events,
        'n_recomb_nodes': recomb_summary["n_recomb_nodes"],
        'unpaired_recomb_nodes': unpaired_recomb_node_ids,
        'unpaired_recomb_node_count': len(unpaired_recomb_node_ids),
        'structural_recombination_events': recomb_summary["events"],
        'recomb_nodes': recomb_info,
        'breakpoints': breakpoints,
        'n_local_trees': ts.num_trees
    }


def map_recombinations_to_segments(recomb_info, seq_files, segment_lengths=None):
    """
    Map recombination events to segment boundaries (for reassortment analysis).

    This helps identify which segment boundaries have recombination/reassortment.
    """
    logger.info("=" * 60)
    logger.info("Step 5: Mapping recombinations to segment boundaries")
    logger.info("=" * 60)

    if segment_lengths is None:
        segment_lengths = get_segment_lengths(seq_files)
    segment_names = _segment_names_from_files(seq_files)

    # Calculate segment boundaries from precomputed lengths
    segment_boundaries = [0]
    cumulative = 0
    for seg_length in segment_lengths:
        cumulative += int(seg_length)
        segment_boundaries.append(cumulative)

    logger.info("  Segment boundaries:")
    for i, (name, start, end) in enumerate(zip(segment_names, segment_boundaries[:-1], segment_boundaries[1:])):
        logger.info(f"    {name}: [{start}, {end})")

    # Check which boundaries have topology changes
    breakpoints = recomb_info['breakpoints']
    logger.info("\n  Topology changes at boundaries:")
    for i in range(len(segment_names) - 1):
        boundary = segment_boundaries[i + 1]
        has_break = boundary in breakpoints or any(
            abs(bp - boundary) < 10 for bp in breakpoints
        )
        status = "REASSORTMENT DETECTED" if has_break else "no change"
        logger.info(f"    {segment_names[i]} <-> {segment_names[i+1]}: {status}")

    return segment_boundaries, segment_names


def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Espalier ARG Reconstruction and Recombination Rate Estimation',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Default (Hantavirus test data):
  python run_arg_analysis.py

  # Flu dataset:
  python run_arg_analysis.py --alignments TestFiles/FluTest/alignments --trees TestFiles/FluTest/trees

  # Custom parameters:
  python run_arg_analysis.py --alignments /path/to/aln --trees /path/to/trees --em-iters 10
        """
    )

    parser.add_argument('--alignments', '-a', type=str, default=None,
                        help='Directory containing alignment files (.fasta, .aln, or .fa)')
    parser.add_argument('--trees', '-t', type=str, default=None,
                        help='Directory containing pre-computed tree files (.tre, .nwk, .newick, .tree, .treefile)')
    parser.add_argument('--output', '-o', type=str, default=None,
                        help='Output directory (default: TestFiles/Outputs/arg_output_TIMESTAMP)')
    parser.add_argument('--rec-rate', type=float, default=None,
                        help='Initial rate in model-native units matching --analysis-mode and --tree-time-unit.')
    parser.add_argument('--rec-rate-lower', type=float, default=None,
                        help='Lower optimization bound in model-native units (defaults depend on analysis mode).')
    parser.add_argument('--rec-rate-upper', type=float, default=None,
                        help='Upper optimization bound in model-native units (defaults depend on analysis mode).')
    parser.add_argument('--em-iters', type=int, default=5,
                        help='Number of EM iterations (default: 5)')
    parser.add_argument('--seed', type=int, default=Utils.DEFAULT_SEED,
                        help=f'Seed for recombination node placement (default: {Utils.DEFAULT_SEED}). '
                             'Placement times order the insertions and resolve attachment edges, so '
                             'the seed affects inferred event counts. Vary it to gauge estimator variance.')
    parser.add_argument('--ne', type=float, default=1.0,
                        help='Effective population size in coalescent units (default: 1.0)')
    parser.add_argument('--raxml-path', type=str, default='raxml-ng',
                        help='Path to raxml-ng executable (default: raxml-ng)')
    parser.add_argument('--raxml-threads', type=int, default=1,
                        help='Threads for raxml-ng during ML tree search and likelihood calls (default: 1)')
    parser.add_argument('--model', type=str, default='auto',
                        help='Substitution model passed to RAxML-NG for likelihood evaluation '
                             '(default: "auto", which fits GTR+G once on the consensus reference tree '
                             'and concatenated alignment with fixed branches; pass a RAxML-NG model string '
                             'such as "JC" or "GTR{1.0/1.0/1.0/1.0/1.0/1.0}" to skip automatic model fitting)')
    parser.add_argument('--skip-tree-inference', action='store_true',
                        help='Require pre-computed trees for every alignment and fail fast if any are '
                             'missing instead of running RAxML-NG tree inference')
    parser.add_argument('--skip-em', action='store_true',
                        help='Skip EM estimation, only run basic ARG reconstruction')
    parser.add_argument('--use-modern-converter', action='store_true', default=True,
                        help='Use the modernized TreeSequence converter (default)')
    parser.add_argument('--use-legacy-converter', action='store_false', dest='use_modern_converter',
                        help='Use the legacy TreeSequence converter')
    parser.add_argument('--analysis-mode', choices=[ANALYSIS_MODE_RECOMBINATION, ANALYSIS_MODE_REASSORTMENT],
                        default=ANALYSIS_MODE_RECOMBINATION,
                        help='Choose exact-label recombination analysis or isolate-normalized reassortment mode')
    parser.add_argument('--isolate-field', type=int, default=0,
                        help='Pipe-delimited FASTA field used as the isolate key in reassortment mode (default: 0)')
    parser.add_argument('--tree-time-unit',
                        choices=[
                            TREE_TIME_UNIT_DIVERGENCE,
                            TREE_TIME_UNIT_SUBSTITUTIONS,
                            TREE_TIME_UNIT_TIME,
                            TREE_TIME_UNIT_DATED,
                            TREE_TIME_UNIT_GENERATIONS,
                        ],
                        default=TREE_TIME_UNIT_DIVERGENCE,
                        help='Units of input tree branch lengths (applies to both recombination and reassortment). '
                             'Use substitutions/divergence for ML trees in substitutions/site, '
                             'dated/time for time-calibrated trees in years (preserves heterochronous tip dates), '
                             'or generations for coalescent-generation trees.')
    parser.add_argument('--beam-width', type=int, default=256,
                        help='Max partially reconciled trees kept per MAF level (default: 256; 0 disables)')
    parser.add_argument('--beam-mode', choices=['likelihood', 'pareto'], default='likelihood',
                        help='Beam selection strategy: likelihood (top raw logL) or pareto (upper convex hull over alt_steps vs logL)')
    parser.add_argument('--min-alt-logl-gain', type=float, default=0.0,
                        help='Minimum log-likelihood gain (alt - ref) required to retain an alt regraft (default: 0.0; e.g. 2.0 collapses polytomy noise)')
    parser.add_argument('--max-search-nodes', type=int, default=25000,
                        help='Max reconciliation search nodes before greedy completion (default: 25000; 0 disables)')
    parser.add_argument('--lower-bound-ratio', type=float, default=0.1,
                        help='Likelihood ratio threshold for retaining alternative regraft branches (default: 0.1)')
    parser.add_argument('--clock-rate', type=float, default=None,
                        help='Clock rate in substitutions/site/year. Only used to annualize divergence-unit trees.')
    parser.add_argument('--generation-time-days', type=float, default=3.0,
                        help='Generation time used when annualizing generation-unit reassortment rates (default: 3.0)')
    parser.add_argument('--trellis-opt-branches', action='store_true',
                        help='Optimize branch lengths (keeping topology fixed) when scoring candidate trees '
                             'in the final Viterbi trellis. Recommended when segments evolve at different rates '
                             'or have lineage-specific rate heterogeneity.')
    parser.add_argument('--deduplicate-exact', action='store_true',
                        help='Collapse sequences that are 100%% identical across all segments before tree '
                             'inference/reconciliation (lossless topologically; writes cluster map to '
                             'deduplicated_clusters.json).')
    parser.add_argument('--preflight-only', action='store_true',
                        help='Run dataset preflight checks and print recommended settings, then exit '
                             'before reconciliation and EM.')
    parser.add_argument('--keep-temp', action='store_true',
                        help='Keep temporary working directory inside output_dir after completion (for debugging)')

    return parser.parse_args()


def _warn_alignment_order_and_overlaps(
    seq_files,
    max_scan_taxa=20,
    max_shared_taxa=5,
    min_overlap_bp=20,
    check_ascii_order=True,
):
    """Emit lightweight startup warnings for ASCII case-order inversions or overlapping/nested CDSs.

    Returns a structured list of warning dicts so preflight reporting can include actionable prep guidance.
    """
    issues = []
    basenames = [os.path.basename(sf) for sf in seq_files]
    if check_ascii_order:
        case_insensitive = sorted(basenames, key=lambda name: (name.lower(), name))
        if basenames != case_insensitive:
            msg = (
                f"Alignment filenames sort differently under ASCII vs case-insensitive order "
                f"(ASCII: {basenames}; case-insensitive: {case_insensitive}). Verify that segment "
                f"order matches the intended 5'->3' genome order."
            )
            logger.warning(msg)
            issues.append(
                {
                    "kind": "ascii_order_inversion",
                    "message": msg,
                    "recommendation": "Prefix alignment and tree filenames with 01_, 02_, ... in 5'->3' genome order.",
                }
            )

    if len(seq_files) < 2:
        return issues

    from Bio import SeqIO

    sampled = []
    for sf in seq_files:
        seqs = {}
        try:
            with open(sf, "r") as handle:
                for idx, record in enumerate(SeqIO.parse(handle, "fasta")):
                    if idx >= max_scan_taxa:
                        break
                    ungapped = str(record.seq).replace("-", "").upper()
                    seqs[record.id.strip()] = ungapped
        except OSError:
            seqs = {}
        sampled.append(seqs)

    for i in range(len(seq_files)):
        seqs_i = sampled[i]
        if not seqs_i:
            continue
        for j in range(i + 1, len(seq_files)):
            seqs_j = sampled[j]
            if not seqs_j:
                continue
            shared = [tid for tid in seqs_i if tid in seqs_j][:max_shared_taxa]
            if not shared:
                continue
            pairs = [(seqs_i[tid], seqs_j[tid]) for tid in shared]
            if any(min(len(a), len(b)) < min_overlap_bp for a, b in pairs):
                continue

            name_i, name_j = basenames[i], basenames[j]
            if all(a == b for a, b in pairs):
                msg = (
                    f"Alignments '{name_i}' and '{name_j}' have identical ungapped sequences across "
                    f"{len(shared)} sampled shared taxa; check for duplicated segments double-counting genome length."
                )
                logger.warning(msg)
                issues.append(
                    {
                        "kind": "duplicate_segment",
                        "segments": [name_i, name_j],
                        "message": msg,
                        "recommendation": f"Drop one of the duplicate segment files ('{name_i}' or '{name_j}').",
                    }
                )
            elif all(len(a) < len(b) and a in b for a, b in pairs):
                rel = "an exact prefix" if all(b.startswith(a) for a, b in pairs) else "an exact substring"
                msg = (
                    f"Alignment '{name_i}' is {rel} of '{name_j}' across {len(shared)} sampled shared taxa; "
                    f"overlapping CDS alignments double-count genome length and inject spurious recombination boundaries."
                )
                logger.warning(msg)
                issues.append(
                    {
                        "kind": "overlapping_segment",
                        "inner": name_i,
                        "outer": name_j,
                        "message": msg,
                        "recommendation": f"Remove overlapping CDS '{name_i}' (contained inside '{name_j}').",
                    }
                )
            elif all(len(b) < len(a) and b in a for a, b in pairs):
                rel = "an exact prefix" if all(a.startswith(b) for a, b in pairs) else "an exact substring"
                msg = (
                    f"Alignment '{name_j}' is {rel} of '{name_i}' across {len(shared)} sampled shared taxa; "
                    f"overlapping CDS alignments double-count genome length and inject spurious recombination boundaries."
                )
                logger.warning(msg)
                issues.append(
                    {
                        "kind": "overlapping_segment",
                        "inner": name_j,
                        "outer": name_i,
                        "message": msg,
                        "recommendation": f"Remove overlapping CDS '{name_j}' (contained inside '{name_i}').",
                    }
                )

    return issues


def _count_parsimony_informative_sites(seq_strings):
    """Count sites with >= 2 DNA states (A/C/G/T) each appearing in >= 2 taxa (vectorized)."""
    if len(seq_strings) < 4 or not seq_strings[0]:
        return 0
    aln_len = len(seq_strings[0])
    if any(len(s) != aln_len for s in seq_strings):
        return 0
    arr = np.frombuffer("".join(seq_strings).encode("ascii", errors="replace"), dtype=np.uint8)
    arr = arr.reshape(len(seq_strings), aln_len)
    ge2 = np.zeros(aln_len, dtype=np.uint8)
    for base_ord in (65, 67, 71, 84):  # A, C, G, T
        ge2 += (np.count_nonzero(arr == base_ord, axis=0) >= 2).astype(np.uint8)
    return int(np.count_nonzero(ge2 >= 2))


def deduplicate_exact_inputs(
    seq_files,
    tree_files,
    output_dir,
    temp_dir,
    tree_time_unit=TREE_TIME_UNIT_DIVERGENCE,
):
    """Collapse taxa with 100% identical sequences across all segments.

    Preserves exact topology while removing zero-length polytomy ties. When precomputed
    trees are provided, prunes the collapsed duplicate leaves cleanly into temp_dir.
    """
    from Bio import SeqIO
    import dendropy

    per_seg_records = []
    per_seg_seqs = []
    for sf in seq_files:
        with open(sf, "r") as handle:
            recs = list(SeqIO.parse(handle, "fasta"))
        per_seg_records.append(recs)
        per_seg_seqs.append({r.id.strip(): str(r.seq).upper() for r in recs})

    if not per_seg_seqs or not per_seg_seqs[0]:
        return seq_files, tree_files, {"n_input_taxa": 0, "n_kept_taxa": 0, "n_removed_taxa": 0, "clusters_path": None}

    shared_taxa = sorted(set.intersection(*(set(d.keys()) for d in per_seg_seqs)))
    clusters_by_sig = {}
    for taxon in shared_taxa:
        sig = tuple(d[taxon] for d in per_seg_seqs)
        clusters_by_sig.setdefault(sig, []).append(taxon)

    kept_set = set()
    dropped = []
    cluster_map = {}
    for members in clusters_by_sig.values():
        members_sorted = sorted(members)
        rep = members_sorted[0]
        kept_set.add(rep)
        if len(members_sorted) > 1:
            cluster_map[rep] = members_sorted
            dropped.extend(members_sorted[1:])

    n_input = len(shared_taxa)
    n_removed = len(dropped)
    if n_removed == 0:
        logger.info("Exact deduplication: all %d taxa are unique across all segments.", n_input)
        return seq_files, tree_files, {
            "n_input_taxa": n_input,
            "n_kept_taxa": n_input,
            "n_removed_taxa": 0,
            "n_duplicate_clusters": 0,
            "clusters_path": None,
        }

    if normalize_cli_tree_time_unit(tree_time_unit) == TREE_TIME_UNIT_TIME:
        logger.warning(
            "Exact deduplication in dated mode collapses %d identical sequence(s) across %d cluster(s); "
            "if duplicates carry different sampling dates, tip-date multiplicity and Ne may shift slightly.",
            n_removed,
            len(cluster_map),
        )

    dedup_aln_dir = os.path.join(temp_dir, "dedup_alignments")
    os.makedirs(dedup_aln_dir, exist_ok=True)
    new_seq_files = []
    for sf, recs in zip(seq_files, per_seg_records):
        dst = os.path.join(dedup_aln_dir, os.path.basename(sf))
        filtered = [r for r in recs if r.id.strip() in kept_set]
        with open(dst, "w") as handle:
            SeqIO.write(filtered, handle, "fasta")
        new_seq_files.append(dst)

    new_tree_files = None
    if tree_files:
        dedup_tree_dir = os.path.join(temp_dir, "dedup_trees")
        os.makedirs(dedup_tree_dir, exist_ok=True)
        new_tree_files = []
        for tf in tree_files:
            tree = dendropy.Tree.get(
                path=tf, schema="newick", rooting="default-rooted", preserve_underscores=True
            )
            present_drop = [
                lbl for lbl in dropped if tree.taxon_namespace.get_taxon(lbl) is not None
            ]
            if present_drop:
                tree.prune_taxa_with_labels(present_drop, suppress_unifurcations=True)
            dst_t = os.path.join(dedup_tree_dir, os.path.basename(tf))
            tree.write(
                path=dst_t,
                schema="newick",
                suppress_annotations=True,
                suppress_rooting=True,
                unquoted_underscores=True,
            )
            new_tree_files.append(dst_t)

    clusters_path = os.path.join(output_dir, "deduplicated_clusters.json")
    write_json(
        clusters_path,
        {
            "n_input_taxa": n_input,
            "n_kept_taxa": len(kept_set),
            "n_removed_taxa": n_removed,
            "n_duplicate_clusters": len(cluster_map),
            "clusters": cluster_map,
        },
    )
    logger.info(
        "Exact deduplication: kept %d unique genomes, collapsed %d exact duplicate(s) across %d cluster(s) (map: %s)",
        len(kept_set),
        n_removed,
        len(cluster_map),
        clusters_path,
    )
    return new_seq_files, new_tree_files, {
        "n_input_taxa": n_input,
        "n_kept_taxa": len(kept_set),
        "n_removed_taxa": n_removed,
        "n_duplicate_clusters": len(cluster_map),
        "clusters_path": clusters_path,
    }


def run_preflight_checks(
    seq_files,
    tree_files,
    args,
    analysis_mode,
    tree_time_unit,
    raxml_threads,
    order_overlap_issues=None,
):
    """Inspect phylogenetic signal, polytomies, duplicates, and rate heterogeneity and recommend CLI settings."""
    from Bio import SeqIO
    import dendropy

    seg_names = _segment_names_from_files(seq_files)
    per_seg_maps = []
    segment_metrics = []
    raw_tree_lengths = []

    for idx, (sf, name) in enumerate(zip(seq_files, seg_names)):
        with open(sf, "r") as handle:
            seqs = {r.id.strip(): str(r.seq).upper() for r in SeqIO.parse(handle, "fasta")}
        per_seg_maps.append(seqs)
        seq_vals = list(seqs.values())
        n_taxa = len(seq_vals)
        aln_len = len(seq_vals[0]) if seq_vals else 0
        uniq_seqs = len(set(seq_vals))
        pi_sites = _count_parsimony_informative_sites(seq_vals)
        pi_per_branch = pi_sites / max(n_taxa - 2, 1) if n_taxa >= 3 else 0.0

        tree_length = None
        zero_like_pct = None
        max_depth = None
        if tree_files and idx < len(tree_files) and tree_files[idx] and os.path.isfile(tree_files[idx]):
            try:
                tree = dendropy.Tree.get(
                    path=tree_files[idx],
                    schema="newick",
                    rooting="default-rooted",
                    preserve_underscores=True,
                )
                edges = [e for e in tree.preorder_edge_iter() if e.tail_node is not None]
                bls = [float(e.length) if e.length is not None else 0.0 for e in edges]
                tree_length = float(sum(bls))
                if tree_length > 0.0:
                    raw_tree_lengths.append(tree_length)
                zero_like_pct = (100.0 * sum(1 for b in bls if b <= 1e-6) / len(bls)) if bls else 0.0
                depth = 0
                stack = [(tree.seed_node, 0)]
                while stack:
                    nd, d = stack.pop()
                    if d > depth:
                        depth = d
                    for ch in nd.child_node_iter():
                        stack.append((ch, d + 1))
                max_depth = depth
            except Exception as exc:
                logger.warning("Preflight could not parse tree %s: %s", tree_files[idx], exc)

        segment_metrics.append(
            {
                "segment": name,
                "length_bp": aln_len,
                "n_taxa": n_taxa,
                "unique_seqs": uniq_seqs,
                "pi_sites": pi_sites,
                "pi_per_internal_branch": round(pi_per_branch, 3),
                "tree_length": round(tree_length, 5) if tree_length is not None else None,
                "zero_like_branch_pct": round(zero_like_pct, 1) if zero_like_pct is not None else None,
                "max_depth": max_depth,
            }
        )

    shared_taxa = sorted(set.intersection(*(set(m.keys()) for m in per_seg_maps))) if per_seg_maps else []
    n_taxa_shared = len(shared_taxa)
    concat_counts = {}
    for taxon in shared_taxa:
        sig = tuple(m[taxon] for m in per_seg_maps)
        concat_counts[sig] = concat_counts.get(sig, 0) + 1
    exact_dup_count = sum(c - 1 for c in concat_counts.values() if c > 1)
    n_dup_clusters = sum(1 for c in concat_counts.values() if c > 1)

    tree_length_ratio = (max(raw_tree_lengths) / min(raw_tree_lengths)) if len(raw_tree_lengths) >= 2 else 1.0
    total_bp = sum(m["length_bp"] for m in segment_metrics)

    logger.info("\n" + "=" * 60)
    logger.info(
        "Dataset Preflight Summary (%d taxa, %d segments, %d bp)",
        n_taxa_shared,
        len(segment_metrics),
        total_bp,
    )
    logger.info("=" * 60)
    header = f"  {'Segment':<22s} {'Length':>7s} {'Uniq':>5s} {'PI':>6s} {'PI/br':>6s} {'TreeLen':>8s} {'<=1e-6':>7s}"
    logger.info(header)
    for m in segment_metrics:
        tl_str = f"{m['tree_length']:8.3f}" if m["tree_length"] is not None else f"{'-':>8s}"
        zp_str = f"{m['zero_like_branch_pct']:6.1f}%" if m["zero_like_branch_pct"] is not None else f"{'-':>7s}"
        logger.info(
            "  %-22s %7d %5d %6d %6.2f %s %s",
            m["segment"][:22],
            m["length_bp"],
            m["unique_seqs"],
            m["pi_sites"],
            m["pi_per_internal_branch"],
            tl_str,
            zp_str,
        )

    warnings_list = []
    recommended_flags = []
    data_prep_notes = []

    for issue in order_overlap_issues or []:
        rec = issue.get("recommendation")
        if rec:
            data_prep_notes.append(rec)

    pi_threshold = 1.0 if analysis_mode == ANALYSIS_MODE_REASSORTMENT else 0.5
    zero_branch_threshold = 40.0 if analysis_mode == ANALYSIS_MODE_REASSORTMENT else 65.0
    low_signal_segs = [
        m for m in segment_metrics
        if n_taxa_shared >= 10
        and (
            m["pi_per_internal_branch"] < pi_threshold
            or (m["zero_like_branch_pct"] is not None and m["zero_like_branch_pct"] >= zero_branch_threshold)
        )
    ]
    very_low_signal_segs = [
        m for m in segment_metrics
        if n_taxa_shared >= 20
        and (
            m["pi_per_internal_branch"] < 0.3
            or (n_taxa_shared >= 30 and m["pi_sites"] < 100)
        )
    ]

    if low_signal_segs:
        seg_desc = ", ".join(
            f"{m['segment']} (PI/br={m['pi_per_internal_branch']:.2f}"
            + (f", <=1e-6={m['zero_like_branch_pct']:.0f}%" if m["zero_like_branch_pct"] is not None else "")
            + ")"
            for m in low_signal_segs
        )
        msg = f"Under-resolved segment(s) detected: {seg_desc}."
        logger.warning(msg)
        warnings_list.append(msg)

        if getattr(args, "beam_mode", "likelihood") != "pareto":
            recommended_flags.append("--beam-mode pareto")
        if getattr(args, "beam_width", 256) <= 0 or getattr(args, "beam_width", 256) > 32:
            recommended_flags.append("--beam-width 16")
        if float(getattr(args, "min_alt_logl_gain", 0.0)) < 1.5:
            recommended_flags.append("--min-alt-logl-gain 2.0")
        if (
            analysis_mode == ANALYSIS_MODE_REASSORTMENT
            and not getattr(args, "trellis_opt_branches", False)
            and "--trellis-opt-branches" not in recommended_flags
        ):
            recommended_flags.append("--trellis-opt-branches")

        if analysis_mode == ANALYSIS_MODE_RECOMBINATION and very_low_signal_segs:
            target_pi = max(150, int(0.5 * max(n_taxa_shared - 2, 1)))
            names_str = ", ".join(m["segment"] for m in very_low_signal_segs)
            data_prep_notes.append(
                f"Merge tiny/low-signal segment(s) ({names_str}) with adjacent regions or partition "
                f"the genome into windows targeting >= {target_pi} parsimony-informative sites per segment."
            )

    if (
        normalize_cli_tree_time_unit(tree_time_unit) == TREE_TIME_UNIT_DIVERGENCE
        and tree_length_ratio >= 2.0
        and not getattr(args, "trellis_opt_branches", False)
    ):
        msg = (
            f"ML tree lengths span {tree_length_ratio:.1f}x across segments in substitution units; "
            f"fixed-branch trellis scoring can penalize reconciled trees when genes have different "
            f"lineage-specific evolutionary rates."
        )
        logger.warning(msg)
        warnings_list.append(msg)
        if "--trellis-opt-branches" not in recommended_flags:
            recommended_flags.append("--trellis-opt-branches")
        data_prep_notes.append(
            "If sequences have multi-year sampling dates, consider time-calibrated trees with "
            "--tree-time-unit dated so all segments share a calendar time scale."
        )

    if exact_dup_count > 0:
        logger.info(
            "  Exact genome-wide duplicates: %d duplicate sequence(s) across %d cluster(s) (%d/%d unique).",
            exact_dup_count,
            n_dup_clusters,
            n_taxa_shared - exact_dup_count,
            n_taxa_shared,
        )
        if not getattr(args, "deduplicate_exact", False) and (
            exact_dup_count >= 5 or (n_taxa_shared >= 20 and exact_dup_count / n_taxa_shared >= 0.02)
        ):
            msg = (
                f"Found {exact_dup_count} exact genome-wide duplicate sequence(s) across "
                f"{n_dup_clusters} cluster(s). Exact deduplication removes zero-length cherry noise "
                f"(avoid whole-genome similarity clustering like MMseqs2/CD-HIT for recombination, "
                f"as it can collapse real recombinants into their major parent)."
            )
            logger.warning(msg)
            warnings_list.append(msg)
            recommended_flags.append("--deduplicate-exact")

    if n_taxa_shared >= 150 and raxml_threads == 1:
        msg = f"Dataset has {n_taxa_shared} taxa with --raxml-threads 1; multi-threading RAxML will speed up scoring."
        logger.warning(msg)
        warnings_list.append(msg)
        recommended_flags.append("--raxml-threads 4")
        if "--beam-mode pareto" not in recommended_flags and getattr(args, "beam_mode", "likelihood") != "pareto":
            recommended_flags.append("--beam-mode pareto")
        if "--beam-width 16" not in recommended_flags and (
            getattr(args, "beam_width", 256) <= 0 or getattr(args, "beam_width", 256) > 32
        ):
            recommended_flags.append("--beam-width 16")

    if data_prep_notes:
        logger.info("\n  Recommended input preparation:")
        for note in data_prep_notes:
            logger.info("    - %s", note)

    if recommended_flags:
        joined = " ".join(recommended_flags)
        logger.info("\n  Recommended flags for this dataset: %s", joined)
    elif not data_prep_notes:
        logger.info("  Preflight checks passed: no additional flag changes recommended.")

    return {
        "n_taxa": n_taxa_shared,
        "n_segments": len(segment_metrics),
        "total_bp": total_bp,
        "exact_duplicate_taxa": exact_dup_count,
        "exact_duplicate_clusters": n_dup_clusters,
        "tree_length_ratio": round(tree_length_ratio, 3),
        "segments": segment_metrics,
        "warnings": warnings_list,
        "data_prep_recommendations": data_prep_notes,
        "recommended_flags": recommended_flags,
    }


def fit_substitution_model(
    raxml,
    ref,
    seq_files,
    temp_dir,
    tree_time_unit=TREE_TIME_UNIT_DIVERGENCE,
    clock_rate=None,
):
    """Fit GTR+G once on the consensus reference tree and concatenated alignment."""
    if len(ref) < 4:
        logger.info("Skipping automatic GTR+G fitting (<4 taxa); keeping model %s", raxml.model)
        return raxml.model

    os.makedirs(temp_dir, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="model-fit-", dir=temp_dir) as workdir:
        concat_file = os.path.join(workdir, "concat_for_model_fit.fasta")
        Utils.concate_aligns(seq_files, concat_file)

        branch_scale = 1.0
        unit = normalize_cli_tree_time_unit(tree_time_unit)
        if unit != TREE_TIME_UNIT_DIVERGENCE:
            if clock_rate is not None and float(clock_rate) > 0.0:
                branch_scale = float(clock_rate)
            else:
                branch_scale = estimate_tree_clock_scale(ref, concat_file)

        ref_fit_file = os.path.join(workdir, "ref_for_model_fit.tre")
        with open(ref_fit_file, "w") as handle:
            handle.write(serialize_tree_for_raxml(ref, branch_scale=branch_scale))

        fitted_model = raxml.get_best_model(
            ref_fit_file, concat_file, opt_branches=False, model="GTR+G"
        )
        raxml.model = fitted_model
        logger.info("  Fitted substitution model (GTR+G): %s", fitted_model)
        return fitted_model


def _discover_inputs(alignment_dir, tree_dir, skip_tree_inference=False):
    raw_seq_files = sorted(
        os.path.join(alignment_dir, f)
        for f in os.listdir(alignment_dir)
        if f.endswith(('.fasta', '.aln', '.fa'))
    )
    if not raw_seq_files:
        raise ValueError(f"No alignment files (.fasta, .aln, .fa) found in {alignment_dir}")

    logger.info(f"\nInput alignments ({len(raw_seq_files)} segments):")
    for sf in raw_seq_files:
        logger.info(f"  - {os.path.basename(sf)}")

    if tree_dir is None:
        if skip_tree_inference:
            raise FileNotFoundError(
                "--skip-tree-inference was set, but no --trees directory was provided."
            )
        logger.info("\nNo --trees directory provided; will infer ML trees if needed.")
        return raw_seq_files, None

    precomputed_trees = []
    missing_trees = []
    for sf in raw_seq_files:
        tree_file = find_matching_tree(sf, tree_dir)
        if tree_file:
            precomputed_trees.append(tree_file)
        else:
            missing_trees.append(os.path.basename(sf))

    if missing_trees:
        if skip_tree_inference:
            missing_list = ", ".join(missing_trees)
            raise FileNotFoundError(
                f"--skip-tree-inference was set, but no matching pre-computed tree was found "
                f"in {tree_dir} for {len(missing_trees)} alignment(s): {missing_list}"
            )
        for missing_name in missing_trees:
            logger.warning(f"No matching tree found for: {missing_name}")
        return raw_seq_files, None

    logger.info(f"\nUsing pre-computed trees from {tree_dir}")
    for tf in precomputed_trees:
        logger.info(f"  - {os.path.basename(tf)}")
    return raw_seq_files, precomputed_trees


def _build_scar_model(
    analysis_mode,
    initial_rate,
    ne,
    genome_length,
    boundary_positions,
    rate_bounds,
    tree_time_unit,
):
    if analysis_mode == ANALYSIS_MODE_REASSORTMENT:
        scar_model = BoundarySCAR(
            rec_rate=initial_rate,
            M=[[0]],  # Single population (no migration)
            Ne=ne,
            genome_length=genome_length,
            boundary_positions=boundary_positions,
            bounds=rate_bounds,
        )
    else:
        scar_model = SCAR(
            rec_rate=initial_rate,
            M=[[0]],  # Single population (no migration)
            Ne=ne,
            genome_length=genome_length,
            bounds=rate_bounds,
        )
    apply_rate_unit_metadata(scar_model, tree_time_unit)
    return scar_model


def _finalize_and_write_diagnostics(
    output_dir,
    args,
    analysis_mode,
    initial_rate,
    rate_bounds,
    rec_rate_est,
    n_recomb,
    ts,
    seq_files,
    segment_lengths,
    boundary_positions,
    em_diagnostics,
    em_failed,
):
    genome_rate_est = None
    genome_rate_units = None
    genome_rate_display_units = None
    annual_genome_rate = None
    if analysis_mode == ANALYSIS_MODE_REASSORTMENT:
        rate_units, rate_display_units = get_reassortment_rate_units(args.tree_time_unit)
        genome_rate_units, genome_rate_display_units = get_reassortment_genome_rate_units(args.tree_time_unit)
        annual_rate = annualize_reassortment_rate(
            rec_rate_est,
            args.tree_time_unit,
            args.generation_time_days,
            args.clock_rate,
        )
        if em_diagnostics.get("estimated_genome_rate") is not None:
            genome_rate_est = float(em_diagnostics["estimated_genome_rate"])
        elif rec_rate_est is not None:
            n_boundaries = max(1, len(boundary_positions) if boundary_positions else max(1, len(seq_files) - 1))
            genome_rate_est = float(rec_rate_est) * float(n_boundaries)
        annual_genome_rate = annualize_reassortment_rate(
            genome_rate_est,
            args.tree_time_unit,
            args.generation_time_days,
            args.clock_rate,
        )
    else:
        rate_units, rate_display_units = get_recombination_rate_units(args.tree_time_unit)
        annual_rate = annualize_recombination_rate(
            rec_rate_est,
            args.tree_time_unit,
            clock_rate=args.clock_rate,
        )

    logger.info("\n" + "=" * 60)
    logger.info("ANALYSIS FAILED (EM ERROR)" if em_failed else "ANALYSIS COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Output directory: {output_dir}")
    logger.info(f"Number of segments: {len(seq_files)}")
    if analysis_mode == ANALYSIS_MODE_REASSORTMENT:
        if rec_rate_est is not None:
            logger.info(
                f"Estimated reassortment rate (whole-genome): {genome_rate_est:.6f} {genome_rate_display_units}"
            )
            logger.info(
                f"Estimated reassortment rate (per-boundary): {rec_rate_est:.6f} {rate_display_units}"
            )
            if annual_genome_rate is not None:
                logger.info(
                    f"Estimated reassortment rate (annualized whole-genome): {annual_genome_rate:.6f} per lineage per year"
                )
                logger.info(
                    f"Estimated reassortment rate (annualized per-boundary): {annual_rate:.6f} per boundary per year"
                )
            else:
                logger.info("Estimated reassortment rate was not annualized; provide --clock-rate for divergence trees")
        else:
            logger.info("Estimated reassortment rate: unavailable (EM failed)")
    else:
        if rec_rate_est is not None:
            logger.info(f"Estimated recombination rate: {rec_rate_est:.6f} {rate_display_units}")
            if annual_rate is not None and args.tree_time_unit != TREE_TIME_UNIT_TIME:
                logger.info(f"Estimated recombination rate (annualized): {annual_rate:.6f} per site per year")
        else:
            logger.info("Estimated recombination rate: unavailable (EM failed)")
    if ts is not None:
        if (
            analysis_mode == ANALYSIS_MODE_REASSORTMENT
            and em_diagnostics.get("segment_set_event_count") is not None
        ):
            logger.info(
                "Reassortment events detected (segment-set): %d (ordered structural events: %d)",
                int(em_diagnostics["segment_set_event_count"]),
                int(n_recomb),
            )
        else:
            logger.info(f"Recombination events detected: {int(n_recomb)}")
        logger.info(f"TreeSequence file: {os.path.join(output_dir, 'arg_treesequence.trees')}")

    estimate_status = em_diagnostics.get("estimate_status")
    if estimate_status == "hit_upper_bound" and rate_bounds and rate_bounds[1] > 0:
        like_diag = em_diagnostics.get("likelihood_diagnostics") or {}
        if (
            analysis_mode == ANALYSIS_MODE_REASSORTMENT
            and em_diagnostics.get("rate_event_count") is not None
            and em_diagnostics.get("recomb_exposure") is not None
        ):
            obs_ev = em_diagnostics.get("rate_event_count")
            exposure = em_diagnostics.get("recomb_exposure")
        else:
            obs_ev = like_diag.get("observed_recombination_events")
            exposure = like_diag.get("recomb_exposure")
        suggested_upper = float(rate_bounds[1]) * 10.0
        mle_note = ""
        if obs_ev is not None and exposure is not None and float(exposure) > 0:
            unconstrained = float(obs_ev) / float(exposure)
            mle_note = f" (unconstrained MLE ~ {unconstrained:.6g})"
            suggested_upper = max(suggested_upper, unconstrained * 5.0)
        logger.warning(
            "Rate estimate clipped at upper bound %.6g%s. Re-run with --rec-rate-upper %.3g "
            "(and check any under-resolved segments or branch-length warnings flagged in preflight).",
            float(rate_bounds[1]),
            mle_note,
            suggested_upper,
        )
    elif estimate_status == "hit_lower_bound" and rate_bounds and rate_bounds[0] > 0:
        logger.warning(
            "Rate estimate clipped at positive lower bound %.6g. Consider lowering --rec-rate-lower.",
            float(rate_bounds[0]),
        )

    em_diagnostics.update(
        {
            "analysis_mode": analysis_mode,
            "seed": args.seed,
            "generation_time_days": (
                args.generation_time_days if analysis_mode == ANALYSIS_MODE_REASSORTMENT else None
            ),
            "tree_time_unit": args.tree_time_unit,
            "clock_rate_subs_per_site_per_year": args.clock_rate,
            "initial_rate": initial_rate,
            "rate_bounds": list(rate_bounds),
            "estimated_rate": rec_rate_est,
            "estimated_rate_units": rate_units,
            "estimated_rate_display_units": rate_display_units,
            "estimated_rate_per_year": annual_rate,
            "segment_lengths": segment_lengths,
            "boundary_positions": boundary_positions,
            "n_recomb_events": int(n_recomb),
            "has_treesequence": ts is not None,
            "substitution_model_setting": args.model,
        }
    )
    if analysis_mode == ANALYSIS_MODE_REASSORTMENT:
        em_diagnostics.update(
            {
                "estimated_genome_rate": genome_rate_est,
                "estimated_genome_rate_units": genome_rate_units,
                "estimated_genome_rate_display_units": genome_rate_display_units,
                "estimated_genome_rate_per_year": annual_genome_rate,
                "estimated_per_boundary_rate": rec_rate_est,
                "estimated_per_boundary_rate_per_year": annual_rate,
            }
        )
    diagnostics_path = write_inference_diagnostics(output_dir, em_diagnostics)
    logger.info(f"Inference diagnostics: {diagnostics_path}")
    return diagnostics_path


def _resolve_input_dir(path_arg, base_dir, default_subpath):
    """Resolve an input directory relative to CWD first, falling back to repo base_dir."""
    if not path_arg:
        return os.path.join(base_dir, *default_subpath)
    if os.path.isabs(path_arg):
        return path_arg
    cwd_candidate = os.path.abspath(path_arg)
    if os.path.exists(cwd_candidate):
        return cwd_candidate
    base_candidate = os.path.join(base_dir, path_arg)
    if os.path.exists(base_candidate):
        return base_candidate
    return cwd_candidate


def _supports_kwarg(callable_obj, name):
    """Return True if ``callable_obj`` accepts keyword argument ``name`` (or **kwargs)."""
    try:
        sig = inspect.signature(callable_obj)
    except (TypeError, ValueError):
        return False
    for param in sig.parameters.values():
        if param.kind == inspect.Parameter.VAR_KEYWORD or param.name == name:
            return True
    return False


def main():
    """Main analysis pipeline."""

    args = parse_args()

    # Configuration
    BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    # Set alignment and tree directories (prefer CWD-relative paths before repo-relative fallback).
    # When custom --alignments is supplied without --trees, do not fall back to repo TestFiles/trees.
    ALIGNMENT_DIR = _resolve_input_dir(args.alignments, BASE_DIR, ('TestFiles', 'alignments'))
    if args.trees is not None:
        TREE_DIR = _resolve_input_dir(args.trees, BASE_DIR, ('TestFiles', 'trees'))
    elif args.alignments is None:
        TREE_DIR = _resolve_input_dir(None, BASE_DIR, ('TestFiles', 'trees'))
    else:
        TREE_DIR = None

    # Analysis parameters
    TREE_TIME_UNIT = normalize_cli_tree_time_unit(args.tree_time_unit)
    args.tree_time_unit = TREE_TIME_UNIT
    INITIAL_REC_RATE, RATE_BOUNDS = resolve_rate_configuration(args)
    EM_ITERATIONS = args.em_iters
    NE = args.ne
    RAXML_PATH = args.raxml_path
    RAXML_THREADS = max(1, int(args.raxml_threads))
    ANALYSIS_MODE = args.analysis_mode
    BEAM_WIDTH = None if args.beam_width <= 0 else int(args.beam_width)
    BEAM_MODE = args.beam_mode
    MIN_ALT_LOGL_GAIN = max(0.0, float(args.min_alt_logl_gain))
    MAX_SEARCH_NODES = None if args.max_search_nodes <= 0 else int(args.max_search_nodes)
    LOWER_BOUND_RATIO = float(args.lower_bound_ratio)

    logger.info("=" * 60)
    logger.info("Espalier ARG Analysis Pipeline")
    logger.info("=" * 60)
    logger.info(f"Analysis mode: {ANALYSIS_MODE}")
    logger.info(f"Tree time unit: {TREE_TIME_UNIT}")
    logger.info(f"Initial rate: {INITIAL_REC_RATE:.6g}")
    logger.info(f"Rate bounds: ({RATE_BOUNDS[0]:.6g}, {RATE_BOUNDS[1]:.6g})")
    logger.info(f"RAxML threads: {RAXML_THREADS}")
    if TREE_TIME_UNIT == TREE_TIME_UNIT_DIVERGENCE and args.clock_rate is not None:
        logger.info(f"Clock rate for annualization: {args.clock_rate:.6g} substitutions/site/year")

    # Setup directories
    output_dir, temp_dir = setup_directories(BASE_DIR, args.output)
    logger.info(f"Output directory: {output_dir}")
    logger.info(f"Alignment directory: {ALIGNMENT_DIR}")
    logger.info(f"Tree directory: {TREE_DIR if TREE_DIR is not None else 'none (will infer ML trees)'}")

    try:
        raw_seq_files, raw_tree_files = _discover_inputs(
            ALIGNMENT_DIR, TREE_DIR, skip_tree_inference=args.skip_tree_inference
        )
        if ANALYSIS_MODE == ANALYSIS_MODE_RECOMBINATION:
            order_overlap_issues = _warn_alignment_order_and_overlaps(raw_seq_files)
        else:
            order_overlap_issues = []

        prepared_inputs = prepare_analysis_inputs(
            raw_seq_files,
            raw_tree_files,
            output_dir,
            analysis_mode=ANALYSIS_MODE,
            isolate_field=args.isolate_field,
        )
        seq_files = prepared_inputs.seq_files
        prepared_tree_files = prepared_inputs.tree_files
        if ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT:
            order_overlap_issues = _warn_alignment_order_and_overlaps(
                seq_files, check_ascii_order=False
            )
        if prepared_inputs.label_map_path:
            logger.info(f"Derived label map: {prepared_inputs.label_map_path}")
            logger.info(f"Normalized alignments: {prepared_inputs.normalized_alignments_dir}")
            if prepared_tree_files:
                logger.info(f"Normalized trees: {prepared_inputs.normalized_trees_dir}")

        dedup_summary = None
        if args.deduplicate_exact:
            seq_files, prepared_tree_files, dedup_summary = deduplicate_exact_inputs(
                seq_files,
                prepared_tree_files,
                output_dir,
                temp_dir,
                tree_time_unit=TREE_TIME_UNIT,
            )

        # Calculate total genome length after any reassortment normalization / deduplication.
        segment_lengths = get_segment_lengths(seq_files)
        genome_length = sum(segment_lengths)
        boundary_positions = get_boundary_positions(segment_lengths)
        logger.info(f"\nTotal genome length: {genome_length} bp")
        if ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT:
            logger.info(f"Segment boundary positions: {boundary_positions}")

        if prepared_tree_files:
            ml_tree_files = prepared_tree_files
        elif args.preflight_only:
            ml_tree_files = None
        else:
            if TREE_TIME_UNIT in (TREE_TIME_UNIT_TIME, TREE_TIME_UNIT_GENERATIONS):
                raise ValueError(
                    f"--tree-time-unit {TREE_TIME_UNIT} requires pre-computed time-calibrated "
                    "trees via --trees; cannot infer uncalibrated substitution-unit ML trees "
                    "with RAxML-NG and treat them as dated/generations."
                )
            infer_tree_dir = (
                prepared_inputs.normalized_trees_dir
                if ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT
                else output_dir
            )
            try:
                ml_tree_files = infer_ml_trees(
                    seq_files, infer_tree_dir, temp_dir, RAXML_PATH, raxml_threads=RAXML_THREADS
                )
            except Exception as e:
                logger.error(f"RAxML-NG failed: {e}")
                raise RuntimeError(f"Could not find or infer trees for all segments: {e}") from e

        preflight_report = run_preflight_checks(
            seq_files,
            ml_tree_files,
            args,
            analysis_mode=ANALYSIS_MODE,
            tree_time_unit=TREE_TIME_UNIT,
            raxml_threads=RAXML_THREADS,
            order_overlap_issues=order_overlap_issues,
        )
        if dedup_summary is not None:
            preflight_report["deduplication"] = dedup_summary

        if args.preflight_only:
            preflight_path = os.path.join(output_dir, "preflight_report.json")
            write_json(preflight_path, preflight_report)
            logger.info("Preflight report saved: %s (--preflight-only set; exiting).", preflight_path)
            return output_dir

        # Build consensus reference tree
        ref = get_reference_tree(ml_tree_files, output_dir)

        # Initialize Espalier components
        logger.info("\nInitializing Espalier components...")
        raxml_kwargs = {"raxml_path": RAXML_PATH, "temp_dir": temp_dir, "threads": RAXML_THREADS}
        if args.model.strip().lower() != "auto":
            raxml_kwargs["model"] = args.model.strip()
        raxml = RAxMLRunner(**raxml_kwargs)
        raxml_clock_rate = None
        if (
            ANALYSIS_MODE != ANALYSIS_MODE_REASSORTMENT
            and TREE_TIME_UNIT == TREE_TIME_UNIT_TIME
            and args.clock_rate is not None
        ):
            raxml_clock_rate = float(args.clock_rate)
        elif (
            ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT
            and TREE_TIME_UNIT == TREE_TIME_UNIT_GENERATIONS
            and args.clock_rate is not None
        ):
            raxml_clock_rate = annual_rate_to_generation_rate(args.clock_rate, args.generation_time_days)
        elif (
            ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT
            and TREE_TIME_UNIT == TREE_TIME_UNIT_TIME
            and args.clock_rate is not None
        ):
            logger.info(
                "  Ignoring scalar --clock-rate %.6g for RAxML scaling in dated reassortment mode; "
                "using per-segment clock-scale estimation so fast/slow segments are scaled independently.",
                float(args.clock_rate),
            )
        if args.model.strip().lower() == "auto":
            fit_substitution_model(
                raxml,
                ref,
                seq_files,
                temp_dir,
                tree_time_unit=TREE_TIME_UNIT,
                clock_rate=raxml_clock_rate,
            )
        else:
            logger.info("  Using explicit substitution model: %s", raxml.model)
        reconciler_kwargs = {
            "lower_bound_ratio": LOWER_BOUND_RATIO,
            "prior_gamma": INITIAL_REC_RATE,
            "temp_dir": temp_dir,
            "beam_width": BEAM_WIDTH,
            "beam_mode": BEAM_MODE,
            "min_alt_logl_gain": MIN_ALT_LOGL_GAIN,
            "max_search_nodes": MAX_SEARCH_NODES,
            "tree_units": TREE_TIME_UNIT,
            "clock_rate": raxml_clock_rate,
        }
        if ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT and _supports_kwarg(
            Reconciler.__init__, "independent_segments"
        ):
            reconciler_kwargs["independent_segments"] = True
        reconciler = Reconciler(raxml, **reconciler_kwargs)

        argb_kwargs = {
            "temp_dir": temp_dir,
            "seed": args.seed,
            "tree_units": TREE_TIME_UNIT,
            "clock_rate": raxml_clock_rate,
            "trellis_opt_branches": args.trellis_opt_branches,
        }
        if ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT:
            argb_kwargs["max_sample_size"] = max(10, BEAM_WIDTH or 10)
            if _supports_kwarg(ARGBuilder.__init__, "independent_segments"):
                argb_kwargs["independent_segments"] = True
        argb = ARGBuilder(reconciler, raxml, **argb_kwargs)

        # Basic ARG reconstruction (caches candidate trellis for run_EM)
        reconstruct_arg_basic(
            argb,
            ml_tree_files,
            seq_files,
            ref,
            INITIAL_REC_RATE,
            output_dir,
            boundary_mode=(ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT),
        )

        # EM-based rate estimation (optional)
        ts = None
        rec_rate_est = INITIAL_REC_RATE if args.skip_em else None
        n_recomb = 0
        em_diagnostics = None
        em_failed = False
        em_error = None

        if args.skip_em:
            logger.info("\nSkipping EM estimation (--skip-em flag set)")
            em_diagnostics = {
                "estimate_source": "skip_em",
                "estimate_status": "skipped",
                "rate_model_name": "unestimated",
                "rate_units": "unestimated",
                "rate_display_units": "unestimated",
                "opt_bounds": list(RATE_BOUNDS),
            }
        else:
            logger.info("\nInitializing SCAR coalescent model...")
            scar_model = _build_scar_model(
                ANALYSIS_MODE,
                INITIAL_REC_RATE,
                NE,
                genome_length,
                boundary_positions,
                RATE_BOUNDS,
                args.tree_time_unit,
            )

            try:
                ts, rec_rate_est, n_recomb, em_diagnostics = run_em_estimation(
                    argb,
                    ml_tree_files,
                    seq_files,
                    ref,
                    scar_model,
                    output_dir,
                    EM_ITERATIONS,
                    use_modern_converter=args.use_modern_converter,
                    generation_time_days=args.generation_time_days,
                )

                if ts is not None:
                    recomb_info = extract_recombination_info(ts, seq_files, output_dir)

                    if ANALYSIS_MODE == ANALYSIS_MODE_REASSORTMENT:
                        map_recombinations_to_segments(
                            recomb_info, seq_files, segment_lengths=segment_lengths
                        )
                        cluster_summary = summarize_reassortment_event_clusters(
                            argb,
                            seq_files,
                            output_dir,
                            n_recomb=n_recomb,
                        )
                        if cluster_summary is not None:
                            add_reassortment_cluster_diagnostics(
                                em_diagnostics,
                                cluster_summary,
                                ordered_structural_recombination_events=n_recomb,
                            )
                            invariant_rate = apply_order_invariant_rate_estimate(
                                scar_model,
                                ts,
                                cluster_summary,
                                em_diagnostics,
                                rec_rate_est,
                                argb=argb,
                                tree_intervals=[(s.start, s.end) for s in argb.segments],
                            )
                            if invariant_rate is not None:
                                rec_rate_est = invariant_rate
                else:
                    em_failed = True
                    em_error = "EM estimation did not produce a valid TreeSequence"
                    logger.error("%s; skipping TreeSequence-dependent extraction.", em_error)
                    em_diagnostics = dict(em_diagnostics or {})
                    em_diagnostics.setdefault("estimate_source", "em_failure")
                    em_diagnostics.setdefault("estimate_status", "failed")
                    em_diagnostics["em_error"] = em_error

            except Exception as e:
                em_failed = True
                em_error = f"{type(e).__name__}: {e}"
                logger.exception("EM estimation failed: %s", e)
                if em_diagnostics is None:
                    em_diagnostics = {
                        "estimate_source": "em_failure",
                        "estimate_status": "failed",
                        "rate_model_name": getattr(scar_model, "rate_model_name", "unknown"),
                        "rate_units": getattr(scar_model, "rate_units", "unknown"),
                        "rate_display_units": getattr(scar_model, "rate_display_units", "unknown"),
                        "opt_bounds": list(RATE_BOUNDS),
                    }
                    rec_rate_est = None
                else:
                    em_diagnostics = dict(em_diagnostics)
                em_diagnostics["em_error"] = em_error

        em_diagnostics["substitution_model"] = raxml.model
        em_diagnostics["trellis_opt_branches"] = bool(args.trellis_opt_branches)
        em_diagnostics["deduplicate_exact"] = bool(args.deduplicate_exact)
        em_diagnostics["preflight"] = preflight_report
        _finalize_and_write_diagnostics(
            output_dir=output_dir,
            args=args,
            analysis_mode=ANALYSIS_MODE,
            initial_rate=INITIAL_REC_RATE,
            rate_bounds=RATE_BOUNDS,
            rec_rate_est=rec_rate_est,
            n_recomb=n_recomb,
            ts=ts,
            seq_files=seq_files,
            segment_lengths=segment_lengths,
            boundary_positions=boundary_positions,
            em_diagnostics=em_diagnostics,
            em_failed=em_failed,
        )

        if em_failed:
            raise EMAnalysisError(em_error or "EM estimation failed")

        return output_dir
    finally:
        if not args.keep_temp and os.path.isdir(temp_dir):
            shutil.rmtree(temp_dir, ignore_errors=True)


if __name__ == '__main__':
    try:
        output_dir = main()
    except EMAnalysisError:
        sys.exit(1)
