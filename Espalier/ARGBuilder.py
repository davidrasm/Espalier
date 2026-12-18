##########################
##
## Espalier: A Python package for tree reconciliation and reconstructing ARGs using maximum agreement forests.
##
## Copyright 2021-2022 David A. Rasmussen (drasmus@ncsu.edu)
##
## If using Espalier or this code, please cite:
##
##      Rasmussen, D.A. and Guo, F. Espalier: Efficient tree reconciliation and ARG reconstruction using maximum agreement forests. 2022.
##
##########################

from collections import namedtuple
import logging
import math
from operator import attrgetter
import os
import tempfile

from Bio import SeqIO
import dendropy
import numpy as np
from scipy.stats import poisson

from Espalier import Dendro2TSConverter
from Espalier import MAF
from Espalier import Reconciler
from Espalier import TreeOps
from Espalier import Utils
from Espalier.ARGNodeTypes import summarize_recombination_events
from Espalier.Reconciler import ReconciledTree, tree_state_key
from Espalier.TreeTime import (
    TREE_UNITS_DATED,
    TREE_UNITS_SUBSTITUTIONS,
    calc_consistent_node_ages,
    default_jitter_dt,
    estimate_tree_clock_scale,
    normalize_tree_units,
)
from Espalier.Viterbi import viterbi


_ORIG_RECONCILE_LINKED_HEIGHTS = Reconciler.reconcile_linked_heights
_ORIG_VITERBI = viterbi


class ARGBuilder(object):

    """
        ARGBuilder reconstructs ARGs from reconciled trees
    """

    def __init__(self, reconciler, raxml, max_sample_size=10, **kwargs):
        '''
            Parameters:
                reconciler (Reconciler): instance of Reconciler class used to reconcile local trees
                raxml (RAxML): instance of RAxML runner used to compute seq likelihoods
                max_sample_size (int): maximum number of reconciled trees to sample per genomic region

            Optional keyword arguments:
                temp_dir (str): directory to store temp output
                seed (int or numpy.random.Generator): seed for recombination node placement.
                    Defaults to Utils.DEFAULT_SEED so repeat runs on identical input are reproducible.
                tree_units (str): 'substitutions'/'divergence' or 'dated'/'time'/'generations'.
                    Defaults to reconciler.tree_units if available, else 'substitutions'.
        '''

        self.reconciler = reconciler
        self.raxml = raxml
        self.max_sample_size = max_sample_size
        self.temp_dir = kwargs.get('temp_dir', './')
        self.seed = kwargs.get('seed', Utils.DEFAULT_SEED)
        self.rng = Utils.resolve_rng(self.seed)
        default_units = getattr(reconciler, 'tree_units', TREE_UNITS_SUBSTITUTIONS)
        default_raw_units = getattr(reconciler, '_raw_tree_units', default_units)
        raw_tree_units = kwargs.get('tree_units', default_raw_units)
        self.tree_units = normalize_tree_units(raw_tree_units)
        self.raw_tree_units = raw_tree_units if raw_tree_units is not None else TREE_UNITS_SUBSTITUTIONS
        self.clock_rate = kwargs.get('clock_rate', getattr(reconciler, 'clock_rate', None))
        self.trellis_opt_branches = bool(kwargs.get('trellis_opt_branches', False))
        self.last_clean_tree_path = None
        self._trellis_cache = None

    def _trellis_cache_key(self, local_tree_files, seq_files, ref):
        try:
            ref_key = tree_state_key(ref)
        except Exception:
            ref_key = id(ref)
        return (
            tuple(os.path.abspath(str(p)) for p in local_tree_files),
            tuple(os.path.abspath(str(p)) for p in seq_files),
            ref_key,
            int(self.max_sample_size),
            getattr(self.reconciler, 'lower_bound_ratio', None),
            getattr(self.reconciler, 'prior_gamma', None),
            getattr(self.reconciler, 'beam_width', None),
            getattr(self.reconciler, 'beam_mode', None),
            getattr(self.reconciler, 'min_alt_logl_gain', None),
            getattr(self.reconciler, 'max_search_nodes', None),
            getattr(self.reconciler, 'canonicalize', None),
            getattr(self.reconciler, 'deduplicate', None),
            getattr(self.reconciler, 'tree_units', None),
            getattr(self.reconciler, 'clock_rate', None),
            self.tree_units,
            self.clock_rate,
            self.trellis_opt_branches,
            getattr(self.raxml, 'model', None),
            getattr(self.raxml, 'precision', None),
        )

    @staticmethod
    def _clone_trellis(tree_trellis, sources_array):
        cloned_trellis = []
        for trees in tree_trellis:
            tl = dendropy.TreeList(taxon_namespace=getattr(trees, 'taxon_namespace', None))
            for tr in trees:
                tl.append(TreeOps.clone_tree(tr))
            cloned_trellis.append(tl)
        cloned_sources = [list(src) for src in sources_array]
        return cloned_trellis, cloned_sources

    def _get_or_build_trellis_bundle(self, local_tree_files, seq_files, ref, reuse_trellis=True):
        """Build or reuse the candidate trellis, likelihood array, and rSPR matrix."""
        self._get_genome_segments(seq_files)
        n_segments = len(self.segments)

        unpatched = (
            type(self)._build_trellis is _ORIG_BUILD_TRELLIS
            and type(self)._get_like_array is _ORIG_GET_LIKE_ARRAY
            and _get_rSPR_array is _ORIG_GET_RSPR_ARRAY
        )
        cache_key = self._trellis_cache_key(local_tree_files, seq_files, ref) if (reuse_trellis and unpatched) else None

        if (
            cache_key is not None
            and self._trellis_cache is not None
            and self._trellis_cache["key"] == cache_key
        ):
            logging.info("Reusing cached candidate tree trellis and segment likelihoods")
            tree_trellis, sources_array = self._clone_trellis(
                self._trellis_cache["tree_trellis"],
                self._trellis_cache["sources_array"],
            )
            like_array = [list(row) for row in self._trellis_cache["like_array"]]
            rSPR_array = self._trellis_cache["rSPR_array"]
            return tree_trellis, sources_array, like_array, rSPR_array

        tree_trellis, sources_array = self._build_trellis(local_tree_files, seq_files, ref)
        for loc in range(n_segments):
            tree_trellis[loc].append(TreeOps.clone_tree(ref))
            sources_array[loc].append('Consensus')

        like_array = self._get_like_array(seq_files, tree_trellis)
        rSPR_array = _get_rSPR_array(tree_trellis)

        if cache_key is not None:
            cached_trellis, cached_sources = self._clone_trellis(tree_trellis, sources_array)
            self._trellis_cache = {
                "key": cache_key,
                "tree_trellis": cached_trellis,
                "sources_array": cached_sources,
                "like_array": [list(row) for row in like_array],
                "rSPR_array": rSPR_array,
            }

        return tree_trellis, sources_array, like_array, rSPR_array

    def reconstruct_ARG(self, local_tree_files, seq_files, ref, rec_rate, **kwargs):
        """
            Reconstruct an approximate ARG from a set of local tree files.
            Local trees are first reconciled against a reference using iterative-regrafting,
            creating a trellis of candidate trees for each genomic region.
            A Viterbi algorithm is then run to select a path of local trees in the ARG.

            Parameters:
               local_tree_files (list): list of newick tree files containing initial local trees for each genomic region
               seq_files (list): list of fasta sequence files containing alignment for each genomic region
               ref (dendropy.Tree): reference tree to reconcile local trees against
               rec_rate (float): assumed recombination rate (per site or per boundary if boundary_mode=True)

            Optional keyword arguments:
                boundary_mode (bool): treat rec_rate as per-boundary (reassortment) rather than per-site
                reuse_trellis (bool): cache/reuse candidate trellis across reconstruct_ARG and run_EM (default True)

            Returns:
               tree_path (list): Tree path containing local trees in ARG
        """

        boundary_mode = bool(kwargs.get('boundary_mode', False))
        reuse_trellis = bool(kwargs.get('reuse_trellis', True))

        tree_trellis, sources_array, like_array, rSPR_array = self._get_or_build_trellis_bundle(
            local_tree_files, seq_files, ref, reuse_trellis=reuse_trellis
        )
        n_segments = len(self.segments)

        # Get recombination transition probs between trees based on SPR distances
        use_log_trans = (
            type(self)._get_recomb_trans_probs is _ORIG_GET_RECOMB_TRANS_PROBS
            and viterbi is _ORIG_VITERBI
        )
        if use_log_trans:
            trans_probs = self._get_recomb_trans_probs(
                tree_trellis,
                rec_rate,
                rSPR_array=rSPR_array,
                boundary_mode=boundary_mode,
                return_log=True,
            )
            tree_path, opt = viterbi(tree_trellis, trans_probs, like_array, log_trans=True)
        elif type(self)._get_recomb_trans_probs is _ORIG_GET_RECOMB_TRANS_PROBS:
            trans_probs = self._get_recomb_trans_probs(
                tree_trellis,
                rec_rate,
                rSPR_array=rSPR_array,
                boundary_mode=boundary_mode,
            )
            tree_path, opt = viterbi(tree_trellis, trans_probs, like_array)
        else:
            trans_probs = self._get_recomb_trans_probs(tree_trellis, rec_rate)
            tree_path, opt = viterbi(tree_trellis, trans_probs, like_array)

        # Clone selected path to keep trellis pristine
        tree_path = [TreeOps.clone_tree(tr) for tr in tree_path]

        # Get source of trees in tree_path
        self.tree_source_path = [sources_array[loc][opt[loc]] for loc in range(n_segments)]
        logging.debug("Tree source path: " + ' '.join(self.tree_source_path))

        return tree_path

    class EMError(Exception):
        pass

    def run_EM(self, local_tree_files, seq_files, ref, coal_model, iters=10, max_attempts=5, min_rec_rate=1e-06, **kwargs):
        """
            EM (Expectation-Maximization) algorithm returns maximum likelihood estimates
            of demographic params while jointly reconstructing an approximate ARG.
        """

        return_tree_path = kwargs.get('return_tree_path', False)
        return_diagnostics = kwargs.get('return_diagnostics', False)
        reuse_trellis = bool(kwargs.get('reuse_trellis', True))
        raw_tree_units = kwargs.get('tree_units', None)
        if raw_tree_units is None:
            raw_attr = getattr(self, 'raw_tree_units', self.tree_units)
            if normalize_tree_units(raw_attr) == normalize_tree_units(self.tree_units):
                raw_tree_units = raw_attr
            else:
                raw_tree_units = self.tree_units
        tree_units = normalize_tree_units(raw_tree_units)
        converter_tree_units = raw_tree_units if raw_tree_units is not None else tree_units
        ts_converter = kwargs.get('ts_converter', None)
        ts_converter_name = kwargs.get('ts_converter_name', None)
        _default_modern = False
        if ts_converter is None:
            try:
                from Espalier.ModernDendro2TSConverter import convert as ts_converter
                ts_converter_name = ts_converter_name or "modern"
                _default_modern = True
            except ImportError:
                ts_converter = Dendro2TSConverter.convert
                ts_converter_name = ts_converter_name or "legacy"
        else:
            ts_converter_name = ts_converter_name or getattr(ts_converter, "__name__", "custom")

        boundary_mode = getattr(coal_model, "rate_model_name", None) == "boundary_hotspot"

        # Get initial rec_rate from coal_model
        rec_rate = coal_model.rec_rate

        ts = None
        inferred_recomb_events = 0
        last_successful_ts = None
        last_successful_recomb_events = 0
        last_tree_path = None
        rate_estimate_source = "unestimated"
        rate_estimate_status = None
        ts_conversion_failures_total = 0
        used_last_successful_ts = False

        # Build or reuse candidate trellis, likelihoods, and rSPR distances
        tree_trellis, sources_array, like_array, rSPR_array = self._get_or_build_trellis_bundle(
            local_tree_files, seq_files, ref, reuse_trellis=reuse_trellis
        )
        tree_intervals = [(s.start, s.end) for s in self.segments]
        n_segments = len(self.segments)

        rec_rate_samples = []
        for i in range(iters):

            logging.info("-" * 20)
            logging.info("EM step: " + str(i + 1))
            logging.info("-" * 20)

            ts = None
            step_completed = False
            failed_attempts = 0
            total_recs_added = 0
            tree_path = []

            # Avoid absorbing zero-rate collapse in the E-step transition matrix
            # while still keeping the M-step MLE exact (including exact 0.0).
            trans_rate = max(float(rec_rate), float(min_rec_rate))

            while not step_completed:

                try:
                    logging.info("Expectation step: Sampling new tree path")
                    use_log_trans = (
                        type(self)._get_recomb_trans_probs is _ORIG_GET_RECOMB_TRANS_PROBS
                        and viterbi is _ORIG_VITERBI
                    )
                    if use_log_trans:
                        trans_probs = self._get_recomb_trans_probs(
                            tree_trellis,
                            trans_rate,
                            rSPR_array=rSPR_array,
                            boundary_mode=boundary_mode,
                            return_log=True,
                        )
                        selected_path, opt = viterbi(
                            tree_trellis, trans_probs, like_array, log_trans=True
                        )
                    elif type(self)._get_recomb_trans_probs is _ORIG_GET_RECOMB_TRANS_PROBS:
                        trans_probs = self._get_recomb_trans_probs(
                            tree_trellis,
                            trans_rate,
                            rSPR_array=rSPR_array,
                            boundary_mode=boundary_mode,
                        )
                        selected_path, opt = viterbi(tree_trellis, trans_probs, like_array)
                    else:
                        trans_probs = self._get_recomb_trans_probs(
                            tree_trellis, trans_rate, rSPR_array=rSPR_array
                        )
                        selected_path, opt = viterbi(tree_trellis, trans_probs, like_array)

                    # Always clone selected trees so EM mutations never corrupt tree_trellis.
                    tree_path = [TreeOps.clone_tree(tr) for tr in selected_path]

                    tree_source_path = [sources_array[loc][opt[loc]] for loc in range(n_segments)]
                    logging.info("Tree source path: " + ' '.join(tree_source_path))

                    logging.info("Reconciling linked heights")
                    if Reconciler.reconcile_linked_heights is _ORIG_RECONCILE_LINKED_HEIGHTS:
                        tree_path = Reconciler.reconcile_linked_heights(
                            tree_path, tree_units=tree_units
                        )
                    else:
                        tree_path = Reconciler.reconcile_linked_heights(tree_path)

                    # Jitter internal node times so no two coalescent events occur simultaneously
                    if _jitter_coal_times is _ORIG_JITTER_COAL_TIMES:
                        tree_path = _jitter_coal_times(
                            tree_path, displace_dt=None, tree_units=tree_units
                        )
                    else:
                        tree_path = _jitter_coal_times(tree_path, displace_dt=0.0001)

                    self.last_clean_tree_path = [TreeOps.clone_tree(t) for t in tree_path]

                    logging.info("Adding recombination events to trees in path")
                    if add_path_rec_nodes is _ORIG_ADD_PATH_REC_NODES:
                        tree_path, total_recs_added = add_path_rec_nodes(
                            tree_path, rng=self.rng, tree_units=tree_units
                        )
                    else:
                        tree_path, total_recs_added = add_path_rec_nodes(tree_path, rng=self.rng)

                    last_tree_path = [TreeOps.clone_tree(t) for t in tree_path]

                    # Convert tree path with recombination nodes to tskit TreeSequence
                    if _default_modern or ts_converter is Dendro2TSConverter.convert:
                        converter_result = ts_converter(
                            tree_path, tree_intervals, tree_units=converter_tree_units
                        )
                    else:
                        try:
                            converter_result = ts_converter(
                                tree_path, tree_intervals, tree_units=converter_tree_units
                            )
                        except TypeError:
                            converter_result = ts_converter(tree_path, tree_intervals)

                    ts = converter_result[0] if isinstance(converter_result, tuple) else converter_result
                    recomb_summary = summarize_recombination_events(ts)
                    inferred_recomb_events = recomb_summary["n_events"]

                    logging.info("Maximization step: Optimizing model params")
                    rec_rate = coal_model.opt_MLE(ts)
                    rec_rate_samples.append(rec_rate)
                    rate_estimate_source = "opt_mle"
                    rate_estimate_status = getattr(coal_model, "last_rate_estimate_status", "interior")
                    logging.info("Recombination rate estimate: %s", f'{rec_rate:.6f}')

                except Exception as e:
                    print(e)
                    failed_attempts += 1

                else:
                    step_completed = True
                    last_successful_ts = ts
                    last_successful_recomb_events = inferred_recomb_events

                finally:
                    if failed_attempts == max_attempts:
                        step_completed = True
                        logging.warning(
                            "Could not find valid tree path. Crudely estimating recombination rate as # events over tree length"
                        )

                        inferred_recomb_events = total_recs_added / 2
                        tree_lengths = [tr.length() for tr in tree_path]
                        mean_tree_length = float(np.mean(tree_lengths)) if tree_lengths else 0.0
                        if mean_tree_length <= 0.0:
                            rec_rate = float(min_rec_rate)
                        elif getattr(coal_model, "rate_model_name", None) == "boundary_hotspot" or getattr(coal_model, "rate_units", None) == "per_boundary_per_generation":
                            total_opportunities = max(getattr(coal_model, "n_boundaries", 0), 1)
                            rec_rate = inferred_recomb_events / (mean_tree_length * total_opportunities)
                        else:
                            rec_rate_per_genome = inferred_recomb_events / mean_tree_length
                            rec_rate = rec_rate_per_genome / coal_model.genome_length
                        rec_rate = max(min_rec_rate, rec_rate)
                        rate_estimate_source = "fallback_tree_length"
                        rate_estimate_status = "fallback"
                        logging.info("Recombination rate estimate: %s", f'{rec_rate:.6f}')

            ts_conversion_failures_total += failed_attempts

        if ts is None and last_successful_ts is not None:
            logging.info("Using last successful TreeSequence from earlier EM iteration")
            ts = last_successful_ts
            inferred_recomb_events = last_successful_recomb_events
            used_last_successful_ts = True

        diagnostics = {
            "estimate_source": rate_estimate_source,
            "estimate_status": rate_estimate_status,
            "ts_conversion_failures": ts_conversion_failures_total,
            "used_last_successful_ts": used_last_successful_ts,
            "rate_model_name": getattr(coal_model, "rate_model_name", "unknown"),
            "rate_units": getattr(coal_model, "rate_units", "unknown"),
            "rate_display_units": getattr(coal_model, "rate_display_units", "unknown"),
            "opt_bounds": list(getattr(coal_model, "bounds", ())),
            "ts_converter": ts_converter_name,
            "tree_units": tree_units,
        }
        if ts is not None:
            recomb_summary = summarize_recombination_events(ts)
            diagnostics["structural_recombination_events"] = recomb_summary["n_events"]
            diagnostics["recombinant_nodes"] = recomb_summary["n_recomb_nodes"]
            diagnostics["unpaired_recombinant_nodes"] = recomb_summary["unpaired_recomb_node_ids"]
            diagnostics["unpaired_recombinant_node_count"] = len(
                recomb_summary["unpaired_recomb_node_ids"]
            )
        if getattr(coal_model, "last_opt_result", None) is not None:
            diagnostics["opt_success"] = bool(coal_model.last_opt_result.success)
            diagnostics["opt_nfev"] = int(coal_model.last_opt_result.nfev)
            opt_fun = float(coal_model.last_opt_result.fun)
            diagnostics["opt_fun"] = opt_fun if np.isfinite(opt_fun) else None
        if getattr(coal_model, "last_likelihood_diagnostics", None) is not None:
            diagnostics["likelihood_diagnostics"] = coal_model.last_likelihood_diagnostics

        if return_tree_path:
            if return_diagnostics:
                return ts, rec_rate, inferred_recomb_events, last_tree_path, diagnostics
            return ts, rec_rate, inferred_recomb_events, last_tree_path
        if return_diagnostics:
            return ts, rec_rate, inferred_recomb_events, diagnostics
        return ts, rec_rate, inferred_recomb_events

    def _build_trellis(self, local_tree_files, seq_files, ref):
        """
            Build trellis of candidate trees by reconciling local trees against reference
        """

        logging.info("Building tree trellis")

        taxa = ref.taxon_namespace
        ref_topo_key = _rooted_topology_key(ref)

        os.makedirs(self.temp_dir, exist_ok=True)
        with tempfile.TemporaryDirectory(
            prefix="espalier_trellis_", dir=self.temp_dir
        ) as run_temp_dir:
            temp_concat_file = os.path.join(run_temp_dir, 'temp_concat_seqs.fasta')
            Utils.concate_aligns(seq_files, temp_concat_file)

            tree_trellis = []
            previous_trees = dendropy.TreeList()
            previous_alt_steps = []
            sampled_trees = dendropy.TreeList()
            sources_array = []

            total_length = self.segments[-1].end
            n_segments = len(self.segments)
            prior_gamma = getattr(self.reconciler, 'prior_gamma', 0.0)

            for loc in range(n_segments):
                logging.info("Segment = " + str(loc))
                seg = self.segments[loc]

                alt_file = local_tree_files[loc]
                with open(alt_file, 'r') as fh:
                    local_tree = dendropy.Tree.get(
                        file=fh,
                        schema="newick",
                        rooting="default-rooted",
                        taxon_namespace=taxa,
                        preserve_underscores=True,
                    )

                maf = MAF.get_maf_4cut(ref, local_tree)
                ml_alt_steps = max(0, len(maf) - 1)
                sampled_rec_trees = list(
                    self.reconciler(
                        ref,
                        local_tree,
                        TreeOps.clone_tree_list(maf),
                        temp_concat_file,
                        seg.start,
                        seg.end,
                    )
                )

                left_dists = np.abs(np.arange(0, seg.start) - seg.start)
                right_dists = np.abs(np.arange(seg.end, total_length) - seg.end)
                if prior_gamma == 0.0:
                    site_weights = None
                else:
                    site_weights = np.ones(total_length, dtype=float)
                    if seg.start > 0:
                        site_weights[:seg.start] = np.exp(-prior_gamma * left_dists)
                    if seg.end < total_length:
                        site_weights[seg.end:] = np.exp(-prior_gamma * right_dists)

                # Score all trees carried from the previous segment in one batched RAxML call
                new_sample_count = len(sampled_rec_trees)
                prev_list = list(previous_trees)
                if prev_list:
                    seg_branch_scale = 1.0
                    if self.tree_units == TREE_UNITS_DATED:
                        if self.clock_rate is not None and float(self.clock_rate) > 0.0:
                            seg_branch_scale = float(self.clock_rate)
                        else:
                            seg_branch_scale = estimate_tree_clock_scale(local_tree, seq_files[loc])
                    if hasattr(self.raxml, "get_site_likelihoods_batch"):
                        prev_site_batches = self.raxml.get_site_likelihoods_batch(
                            prev_list, temp_concat_file, branch_scale=seg_branch_scale
                        )
                    else:
                        prev_site_batches = []
                        for prev_idx, tr in enumerate(prev_list):
                            tree_file = os.path.join(
                                run_temp_dir, f'temp_ref_seg{loc}_{prev_idx}.tre'
                            )
                            tr.write(
                                path=tree_file,
                                schema='newick',
                                suppress_annotations=True,
                                suppress_rooting=True,
                            )
                            prev_site_batches.append(
                                self.raxml.get_site_likelihoods(tree_file, temp_concat_file)
                            )
                    for tr, prev_k, site_likes in zip(
                        prev_list, previous_alt_steps, prev_site_batches
                    ):
                        tr_like = (
                            float(np.sum(site_likes))
                            if site_weights is None
                            else float(np.dot(site_likes, site_weights))
                        )
                        if prev_k > 0:
                            tr_alt_steps = int(prev_k)
                        elif _rooted_topology_key(tr) == ref_topo_key:
                            tr_alt_steps = 0
                        else:
                            tr_alt_steps = max(1, int(MAF.get_spr_dist(ref, tr)))
                        sampled_rec_trees.append(
                            ReconciledTree(
                                parent=None,
                                tree=tr,
                                index='Previous',
                                like=tr_like,
                                source='Previous',
                                alt_steps=tr_alt_steps,
                            )
                        )

                if len(sampled_rec_trees) > self.max_sample_size:
                    if getattr(self.reconciler, "beam_mode", "likelihood") == "pareto":
                        sampled_rec_trees = Reconciler.select_pareto_beam(
                            sampled_rec_trees, self.max_sample_size
                        )
                    else:
                        sampled_rec_trees.sort(key=lambda x: x.like)
                        sampled_rec_trees = sampled_rec_trees[-self.max_sample_size:]
                sampled_sources = [s.source for s in sampled_rec_trees]

                previous_count = sum(1 for n in sampled_rec_trees if n.index == 'Previous')

                sampled_trees = dendropy.TreeList()
                sampled_trees.taxon_namespace = ref.taxon_namespace
                next_previous_alt_steps = []
                for nd in sampled_rec_trees:
                    sampled_trees.append(TreeOps.clone_tree(nd.tree))
                    next_previous_alt_steps.append(int(getattr(nd, "alt_steps", 0)))

                sampled_trees.append(local_tree)
                sampled_sources.append('ML')
                next_previous_alt_steps.append(ml_alt_steps)

                logging.info(f"Newly sampled trees : {new_sample_count}" + "; Previously sampled: " + f"{previous_count}")

                tree_trellis.append(sampled_trees)
                previous_trees = sampled_trees
                previous_alt_steps = next_previous_alt_steps
                sources_array.append(sampled_sources)

            return tree_trellis, sources_array

    def _get_genome_segments(self, seq_files):
        """
            Get genomic coordinates and length of each genome segment (i.e. region/interval)
        """

        Segment = namedtuple('Segment', 'start end length')
        self.segments = []
        seg_lengths = []
        n_segments = len(seq_files)
        for loc in range(n_segments):
            seq_file = seq_files[loc]
            with open(seq_file) as handle:
                seg_length = len(next(SeqIO.parse(handle, "fasta")))
            seg_start = int(np.sum(seg_lengths))
            seg_end = seg_start + seg_length
            seg_lengths.append(seg_length)
            self.segments.append(Segment(start=seg_start, end=seg_end, length=seg_length))

    @staticmethod
    def _scale_tree_for_scoring(tree, target_length):
        """Return a scoring clone scaled to target_length when both totals > 0, never mutating tree."""
        if target_length is None or target_length <= 0.0:
            return tree
        tr_length = float(tree.length())
        if tr_length <= 0.0 or math.isclose(tr_length, target_length, rel_tol=1e-6, abs_tol=0.0):
            return tree
        scale = target_length / tr_length
        scaled = TreeOps.clone_tree(tree)
        for edge in scaled.postorder_edge_iter():
            if edge.length is not None and edge.length > 0.0:
                edge.length = float(edge.length) * scale
        return scaled

    def _get_like_array(self, seq_files, tree_array):
        """
            Compute likelihood for all trees in tree_array using batched RAxML scoring
        """

        like_array = []
        segments = len(seq_files)
        use_batch = hasattr(self.raxml, "get_tree_likelihoods_batch")
        for loc in range(segments):
            seq_file = seq_files[loc]
            trees = list(tree_array[loc])
            seg_branch_scale = 1.0
            scoring_trees = trees
            if self.tree_units == TREE_UNITS_DATED and trees:
                if self.clock_rate is not None and float(self.clock_rate) > 0.0:
                    seg_branch_scale = float(self.clock_rate)
                else:
                    # Prefer the segment ML tree (penultimate before Consensus) as reference scale.
                    ref_tree = trees[-2] if len(trees) >= 2 else trees[0]
                    seg_branch_scale = estimate_tree_clock_scale(ref_tree, seq_file)
            elif (
                not self.trellis_opt_branches
                and self.tree_units == TREE_UNITS_SUBSTITUTIONS
                and len(trees) >= 2
            ):
                # Match candidate total divergence to the segment ML tree (penultimate before
                # Consensus) strictly on temporary scoring clones so gene-rate heterogeneity
                # does not penalize Consensus/Reconciled/Previous topologies under --opt-branches off.
                target_length = float(trees[-2].length())
                if target_length > 0.0:
                    scoring_trees = [
                        self._scale_tree_for_scoring(tr, target_length) for tr in trees
                    ]
            if use_batch and scoring_trees:
                batch_kwargs = {"branch_scale": seg_branch_scale}
                if self.trellis_opt_branches:
                    batch_kwargs["opt_branches"] = True
                tree_likes = self.raxml.get_tree_likelihoods_batch(
                    scoring_trees, seq_file, **batch_kwargs
                )
            else:
                tree_likes = []
                os.makedirs(self.temp_dir, exist_ok=True)
                with tempfile.TemporaryDirectory(
                    prefix="espalier_like_", dir=self.temp_dir
                ) as run_temp_dir:
                    for idx, tr in enumerate(scoring_trees):
                        temp_tree_file = os.path.join(
                            run_temp_dir, f"temp_ref_{loc}_{idx}.tre"
                        )
                        tr.write(
                            path=temp_tree_file,
                            schema='newick',
                            suppress_annotations=True,
                            suppress_rooting=True,
                        )
                        if self.trellis_opt_branches:
                            logL = self.raxml.get_tree_likelihood(
                                temp_tree_file, seq_file, opt_branches=True
                            )
                        else:
                            logL = self.raxml.get_tree_likelihood(temp_tree_file, seq_file)
                        tree_likes.append(logL)
            like_array.append(tree_likes)

        return like_array

    def _get_recomb_trans_probs(
        self,
        tree_trellis,
        rec_rate,
        poisson_density=False,
        rSPR_array=None,
        boundary_mode=False,
        return_log=False,
    ):
        """
            Compute transition probabilities (or log transition probabilities when return_log=True)
            between adjacent local trees in tree_trellis based on minimum rSPR distance.

            Uses segment-length scaling for uniform-site recombination (boundary_mode=False)
            and single-boundary scaling for reassortment (boundary_mode=True). The per-SPR
            transition probability is smoothly bounded strictly below 0.5 so deep trees or
            high rates never reward spurious extra SPR moves, and strictly positive so
            zero-rate iterations cannot trap Viterbi in an absorbing consensus collapse.
            Computing log probabilities directly avoids float64 underflow (which previously
            capped transition penalties at log(1e-300) = -690.78 for large rSPR distances).
        """

        trans_probs = [None]
        n_segments = len(tree_trellis)
        seg_lengths = [s.length for s in self.segments]

        for loc in range(1, n_segments):
            trees = tree_trellis[loc]
            prev_trees = tree_trellis[loc - 1]
            probs = np.zeros((len(prev_trees), len(trees)), dtype=float)
            opportunity_scale = 1.0 if boundary_mode else float(seg_lengths[loc - 1])

            for i, tree_i in enumerate(prev_trees):
                tree_length = max(float(tree_i.length()), 1e-12)
                lambda_rec = max(float(rec_rate) * opportunity_scale * tree_length, 1e-12)
                # Smoothly map lambda_rec -> per-SPR probability p in (0, 0.5):
                # equals lambda_rec in the small-rate limit, stays < 0.5 when lambda_rec >> 1.
                p_spr = min(max(lambda_rec / (1.0 + 2.0 * lambda_rec), 1e-300), 1.0 - 1e-15)
                log_p_spr = math.log(p_spr)
                log_one_minus_p = math.log1p(-p_spr)

                for j, tree_j in enumerate(trees):
                    if rSPR_array is not None:
                        rSPR = rSPR_array[loc][i][j]
                    else:
                        rSPR = MAF.get_spr_dist(tree_i, tree_j)

                    if poisson_density:
                        log_prob = float(poisson.logpmf(rSPR, lambda_rec))
                        if not math.isfinite(log_prob):
                            log_prob = log_one_minus_p + float(rSPR) * log_p_spr
                    else:
                        log_prob = log_one_minus_p + float(rSPR) * log_p_spr

                    if return_log:
                        probs[i][j] = log_prob
                    else:
                        probs[i][j] = (
                            max(math.exp(log_prob), 1e-300) if log_prob > -745.0 else 1e-300
                        )

            trans_probs.append(probs)

        return trans_probs


_ORIG_BUILD_TRELLIS = ARGBuilder._build_trellis
_ORIG_GET_LIKE_ARRAY = ARGBuilder._get_like_array
_ORIG_GET_RECOMB_TRANS_PROBS = ARGBuilder._get_recomb_trans_probs


_ORIG_GET_SPR_DIST = MAF.get_spr_dist


def _rooted_topology_key(tree):
    """Canonical rooted topology key invariant to branch lengths and sibling order."""
    keys = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            keys[node] = str(node.taxon.label) if node.taxon is not None else ""
        else:
            child_keys = sorted(keys[ch] for ch in node.child_node_iter())
            keys[node] = "(" + ",".join(child_keys) + ")"
    return keys.get(tree.seed_node, "")


def _get_rSPR_array(tree_trellis):
    """
        Compute rooted subtree-prune-regraft distance between all pairs of adjacent local trees in tree_trellis.
        Deduplicates identical rooted topology pairs when using the default MAF.get_spr_dist.
    """

    rSPR_array = [None]
    segments = len(tree_trellis)
    use_cache = MAF.get_spr_dist is _ORIG_GET_SPR_DIST
    topo_cache = {}
    for loc in range(1, segments):
        trees = tree_trellis[loc]
        prev_trees = tree_trellis[loc - 1]
        rSPRs = np.zeros((len(prev_trees), len(trees)))
        if use_cache:
            prev_keys = [_rooted_topology_key(tr) for tr in prev_trees]
            curr_keys = [_rooted_topology_key(tr) for tr in trees]
            for i, tree_i in enumerate(prev_trees):
                ki = prev_keys[i]
                for j, tree_j in enumerate(trees):
                    kj = curr_keys[j]
                    if ki == kj:
                        rSPRs[i][j] = 0.0
                        continue
                    pair_key = (ki, kj)
                    cached = topo_cache.get(pair_key)
                    if cached is None:
                        cached = float(MAF.get_spr_dist(tree_i, tree_j))
                        topo_cache[pair_key] = cached
                    rSPRs[i][j] = cached
        else:
            for i, tree_i in enumerate(prev_trees):
                for j, tree_j in enumerate(trees):
                    rSPRs[i][j] = MAF.get_spr_dist(tree_i, tree_j)
        rSPR_array.append(rSPRs)

    return rSPR_array


_ORIG_GET_RSPR_ARRAY = _get_rSPR_array


def _jitter_coal_times(tree_path, displace_dt=None, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """
        Jitter internal node heights (coalescent times) in the same tree that occur at the
        exact same time while preserving strict parent.age > child.age chronology and
        keeping equivalent linked clades synchronized across adjacent trees.
    """

    if not tree_path:
        return tree_path

    mode = normalize_tree_units(tree_units)
    dt = default_jitter_dt(tree_path) if displace_dt is None else float(displace_dt)
    if dt <= 0.0:
        dt = 1e-9

    path_length = len(tree_path)
    bipartition_maps = []
    for tree in tree_path:
        calc_consistent_node_ages(tree, tree_units=mode, embed=True)
        tree.encode_bipartitions(suppress_unifurcations=False)
        bipartition_maps.append(tree.split_bitmask_edge_map)

    # Group contiguous linked internal clades that currently share the same age so
    # jittering resolves within-tree ties without splitting linked clades apart.
    visited = set()
    chains = []
    for tree_idx, tree in enumerate(tree_path):
        for post_idx, node in enumerate(tree.postorder_internal_node_iter()):
            key = (tree_idx, node)
            if key in visited:
                continue
            bitmask = node.edge.split_bitmask
            base_age = float(node.age)
            clade_size = sum(1 for _ in node.leaf_iter())
            linked = [(tree_idx, node)]
            visited.add(key)
            for next_idx in range(tree_idx + 1, path_length):
                next_edge = bipartition_maps[next_idx].get(bitmask, None)
                if next_edge is None or next_edge.head_node is None:
                    break
                next_node = next_edge.head_node
                if next_node.is_leaf() or float(next_node.age) != base_age:
                    break
                next_key = (next_idx, next_node)
                if next_key in visited:
                    break
                linked.append((next_idx, next_node))
                visited.add(next_key)
            chains.append((clade_size, post_idx, tree_idx, linked))

    chains.sort(key=lambda item: (item[0], item[1], item[2]))
    used_times_by_tree = [set() for _ in range(path_length)]

    for _clade_size, _post_idx, _start_idx, linked in chains:
        max_child_age = max(
            (float(ch.age) for _, nd in linked for ch in nd.child_node_iter()),
            default=0.0,
        )
        age = float(linked[0][1].age)
        if age <= max_child_age:
            age = max_child_age + dt

        while any(age in used_times_by_tree[t_idx] for t_idx, _ in linked):
            parent_ages = [
                float(nd.parent_node.age)
                for _, nd in linked
                if nd.parent_node is not None and float(nd.parent_node.age) > age
            ]
            if parent_ages:
                headroom = min(parent_ages) - age
                step = min(dt, 0.25 * headroom)
                candidate = age + step
                if candidate == age or candidate >= min(parent_ages):
                    candidate = math.nextafter(age, min(parent_ages))
                if age < candidate < min(parent_ages):
                    age = candidate
                else:
                    age = age + dt
            else:
                age = age + dt

        for t_idx, nd in linked:
            nd.age = age
            used_times_by_tree[t_idx].add(age)

    # Re-sync all branch lengths cleanly from exact finalized node ages.
    for tree in tree_path:
        for node in tree.postorder_node_iter():
            if node.parent_node is not None:
                node.edge.length = max(float(node.parent_node.age) - float(node.age), 0.0)
            elif node.edge is not None:
                node.edge.length = 0.0

    return tree_path


_ORIG_JITTER_COAL_TIMES = _jitter_coal_times


def add_rec_node(tree, attachment_edge, recomb_time, midpoint=False, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """
        Add a recombination node to tree.
        Only used by add_path_rec_nodes().
    """

    attachment_parent_node = attachment_edge.tail_node
    attachment_child_node = attachment_edge.head_node
    if not attachment_parent_node:
        logging.debug('Grafting recombinant node above root')
        new_tree = dendropy.Tree(taxon_namespace=tree.taxon_namespace)
        new_tree.is_rooted = True
        if midpoint:
            root_len = attachment_child_node.edge_length or 0.0
            new_tree.seed_node.edge.length = root_len / 2.0
            child_root = tree.seed_node
            child_root.edge.length = root_len / 2.0
            new_tree.seed_node.add_child(child_root)
        else:
            new_tree.seed_node.edge.length = 0.0
            TreeOps.regraft_subtree(
                tree, new_tree.seed_node, recomb_time, tree_units=tree_units
            )
        return new_tree

    attachment_edge_length = attachment_child_node.edge_length or 0.0
    attachment_parent_age = None
    if not midpoint:
        # Compute parent age BEFORE inserting graft_node / pruning attachment_child_node,
        # otherwise pruning a unifurcating recombinant parent's sole child resets its age to 0.0
        # (and pruning the deeper child of a non-ultrametric bifurcating parent shifts its age).
        calc_consistent_node_ages(tree, tree_units=tree_units)
        attachment_parent_age = float(attachment_parent_node.age)

    graft_node = attachment_parent_node.new_child()

    child_subtree = TreeOps.extract_subtree(tree, attachment_child_node)
    if normalize_tree_units(tree_units) == "dated":
        tip_age_map = {
            lf.taxon.label: float(getattr(lf, "_tip_age", lf.age))
            for lf in tree.leaf_node_iter()
            if lf.taxon is not None and getattr(lf, "age", None) is not None
        }
        for lf in child_subtree.leaf_node_iter():
            if lf.taxon is not None and lf.taxon.label in tip_age_map:
                lf._tip_age = tip_age_map[lf.taxon.label]

    tree.prune_subtree(
        attachment_child_node, update_bipartitions=False, suppress_unifurcations=False
    )

    if midpoint:
        graft_node.edge.length = attachment_edge_length / 2.0
    else:
        graft_node_edge_length = attachment_parent_age - float(recomb_time)
        if graft_node_edge_length >= 0.0:
            graft_node.edge.length = graft_node_edge_length
        else:
            logging.debug('Graft edge length is less than zero (segment scale mismatch); clamping')
            graft_node.edge.length = 0.0

    if midpoint:
        child_subtree_root = child_subtree.seed_node
        child_subtree_root.edge.length = attachment_edge_length / 2.0
        graft_node.add_child(child_subtree_root)
    else:
        TreeOps.regraft_subtree(
            child_subtree, graft_node, recomb_time, tree_units=tree_units
        )

    return tree


def find_recombinant_edge(tree, subtree_taxa, recomb_time=None, tree_units=TREE_UNITS_SUBSTITUTIONS):
    """
        Find edge where subtree attaches in tree.
        Only used by find_recombination_events() and add_path_rec_nodes().
    """

    calc_consistent_node_ages(tree, tree_units=tree_units)

    target_taxa = set(subtree_taxa)
    target_size = len(target_taxa)

    # Single O(N) postorder pass for descendant leaf counts and target-taxon matches.
    # Falls back to set-union only if duplicate leaf taxon labels appear in tree.
    total_leaves = {}
    matched_leaves = {}
    seen_labels = set()
    has_duplicate_labels = False
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            label = node.taxon.label if node.taxon is not None else None
            if label in seen_labels:
                has_duplicate_labels = True
            else:
                seen_labels.add(label)
            total_leaves[node] = 1
            matched_leaves[node] = 1 if label in target_taxa else 0
        else:
            tot = 0
            mat = 0
            for ch in node.child_node_iter():
                tot += total_leaves[ch]
                mat += matched_leaves[ch]
            total_leaves[node] = tot
            matched_leaves[node] = mat

    leaf_sets = None
    if has_duplicate_labels:
        leaf_sets = {}
        for node in tree.postorder_node_iter():
            if node.is_leaf():
                leaf_sets[node] = (
                    frozenset((node.taxon.label,))
                    if node.taxon is not None
                    else frozenset()
                )
            else:
                merged = set()
                for ch in node.child_node_iter():
                    merged.update(leaf_sets[ch])
                leaf_sets[node] = frozenset(merged)

    candidates = []
    for order_idx, edge in enumerate(tree.postorder_edge_iter()):
        child_node = edge.head_node
        if child_node is None:
            continue
        if has_duplicate_labels:
            edge_taxa = leaf_sets[child_node]
            if not target_taxa.issubset(edge_taxa):
                continue
            extra_taxa = len(edge_taxa) - len(subtree_taxa)
        else:
            if matched_leaves[child_node] != target_size:
                continue
            extra_taxa = total_leaves[child_node] - len(subtree_taxa)

        parent_node = edge.tail_node
        child_time = float(child_node.age)
        if parent_node is None:
            parent_time = child_time + float(edge.length or 0.0)
        else:
            parent_time = float(parent_node.age)
        if recomb_time is None:
            return edge, parent_time, child_time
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

    _, _, _, _, attachment_edge, parent_time, child_time = min(candidates)

    return attachment_edge, parent_time, child_time


def find_recombination_events(
    ref,
    alt,
    maf,
    ref_rec_nodes,
    alt_rec_nodes,
    rng=None,
    time_placement="random",
    tree_units=TREE_UNITS_SUBSTITUTIONS,
):
    """
        Find necessary recombination events to reconcile two discordant trees based on their MAF.
    """

    if time_placement not in {"random", "midpoint"}:
        raise ValueError(f"Unknown time_placement: {time_placement!r}")
    rng = None if time_placement == "midpoint" else Utils.resolve_rng(rng)
    RecNode = namedtuple('RecNode', 'edge_bitmask recomb_time subtree_taxa')

    maf.pop()  # remove last/largest connected component
    for sub_tree in reversed(maf):
        subtree_taxa = {lf.taxon.label for lf in sub_tree.leaf_node_iter()}

        attachment_edge_alt, parent_time_alt, child_time_alt = find_recombinant_edge(
            alt, subtree_taxa, tree_units=tree_units
        )
        attachment_edge_ref, parent_time_ref, child_time_ref = find_recombinant_edge(
            ref, subtree_taxa, tree_units=tree_units
        )

        max_recomb_time = min(parent_time_alt, parent_time_ref)
        min_recomb_time = max(child_time_alt, child_time_ref)

        if max_recomb_time < min_recomb_time:
            logging.warning(
                f"Time constraint violation: max={max_recomb_time:.6f} < min={min_recomb_time:.6f}. "
                f"Using relaxed placement at midpoint."
            )
            recomb_time = (min_recomb_time + max_recomb_time) / 2.0
        elif time_placement == "midpoint":
            recomb_time = (min_recomb_time + max_recomb_time) / 2.0
        else:
            recomb_time = float(rng.uniform(low=min_recomb_time, high=max_recomb_time))

        ref_rec_nodes.append(
            RecNode(
                edge_bitmask=attachment_edge_ref.split_bitmask,
                recomb_time=recomb_time,
                subtree_taxa=frozenset(subtree_taxa),
            )
        )
        alt_rec_nodes.append(
            RecNode(
                edge_bitmask=attachment_edge_alt.split_bitmask,
                recomb_time=recomb_time,
                subtree_taxa=frozenset(subtree_taxa),
            )
        )

    return ref_rec_nodes, alt_rec_nodes


def add_path_rec_nodes(tree_path, rng=None, time_placement="random", tree_units=TREE_UNITS_SUBSTITUTIONS):
    """
        Add recombination events required to reconcile discordances between local trees in tree_path.
    """

    if time_placement == "random":
        rng = Utils.resolve_rng(rng)
    segments = len(tree_path)

    rec_nodes = [[] for _ in range(segments)]

    for loc in range(segments - 1):
        ref = tree_path[loc]
        alt = tree_path[loc + 1]
        ref_rec_nodes = rec_nodes[loc]
        alt_rec_nodes = rec_nodes[loc + 1]
        maf = MAF.get_maf_4cut(ref, alt)
        logging.debug(
            "Adding " + str(len(maf) - 1) + " recombination events between segments "
            + str(loc) + " and " + str(loc + 1)
        )
        ref_rec_nodes, alt_rec_nodes = find_recombination_events(
            ref,
            alt,
            maf,
            ref_rec_nodes,
            alt_rec_nodes,
            rng=rng,
            time_placement=time_placement,
            tree_units=tree_units,
        )

    total_recs_added = 0
    for tree_idx in range(segments):
        tree = tree_path[tree_idx]
        tree_rec_nodes = sorted(
            rec_nodes[tree_idx], key=attrgetter('recomb_time'), reverse=True
        )
        total_recs_added += len(tree_rec_nodes)
        for rn in tree_rec_nodes:
            rec_edge, _, _ = find_recombinant_edge(
                tree,
                set(rn.subtree_taxa),
                recomb_time=rn.recomb_time,
                tree_units=tree_units,
            )
            tree = add_rec_node(
                tree, rec_edge, rn.recomb_time, tree_units=tree_units
            )
        # Write back in case add_rec_node deep-rooted and returned a new Tree instance.
        tree_path[tree_idx] = tree

    logging.info("Added " + str(total_recs_added) + " recombination nodes to tree path")

    return tree_path, total_recs_added


_ORIG_ADD_PATH_REC_NODES = add_path_rec_nodes
