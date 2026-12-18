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

from collections import OrderedDict
import gc
import hashlib
import logging
import math
import os
import tempfile

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import dendropy
import numpy as np

from Espalier import TreeOps
from Espalier.TreeTime import (
    TREE_UNITS_DATED,
    TREE_UNITS_SUBSTITUTIONS,
    calc_consistent_node_ages,
    default_min_branch_length,
    estimate_tree_clock_scale,
    normalize_tree_units,
)


# Build an exact-id lookup and tolerate DendroPy's underscore/space conversions.
def _build_seq_lookup(records, seq_file):
    seq_dict = {}
    for record in records:
        key = record.id.strip()
        normalized_record = SeqRecord(record.seq, id=key, name=key, description=key)
        aliases = {
            key,
            key.replace("_", " "),
        }
        for alias in aliases:
            existing = seq_dict.get(alias)
            if existing is not None and existing.id != normalized_record.id:
                raise ValueError(
                    f"Duplicate sequence key '{alias}' while loading {seq_file}"
                )
            seq_dict[alias] = normalized_record
    return seq_dict


def _length_key(value):
    if value is None:
        return "none"
    val = float(value)
    if not math.isfinite(val):
        return "nan"
    # Normalize -0.0 to 0.0 so identical zero edges match.
    if val == 0.0:
        val = 0.0
    return val.hex()


def canonicalize_tree(tree):
    """Reorder child nodes in place by ascending clade size then sorted descendant labels."""
    labels = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            labels[node] = (str(node.taxon.label),)
        else:
            children = sorted(
                node.child_nodes(),
                key=lambda ch: (len(labels[ch]), labels[ch]),
            )
            node.set_child_nodes(children)
            labels[node] = tuple(sorted(lbl for ch in children for lbl in labels[ch]))
    return tree


def tree_state_key(tree):
    """Exact rooted tree state key invariant to sibling display order."""
    keys = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            body = ("leaf", str(node.taxon.label))
        else:
            body = ("node", tuple(sorted(keys[ch] for ch in node.child_node_iter())))
        keys[node] = (body, _length_key(node.edge_length))
    return (bool(tree.is_rooted), keys[tree.seed_node])


def _tree_state_digest(tree):
    """Compact 16-byte blake2b digest of a tree's exact rooted state (invariant to sibling order)."""
    node_digests = {}
    for node in tree.postorder_node_iter():
        h = hashlib.blake2b(digest_size=16)
        if node.is_leaf():
            label = str(node.taxon.label) if node.taxon is not None else ""
            h.update(b"L:")
            h.update(label.encode("utf-8"))
        else:
            h.update(b"N:")
            for ch_digest in sorted(node_digests[ch] for ch in node.child_node_iter()):
                h.update(ch_digest)
        h.update(b":")
        h.update(_length_key(node.edge_length).encode("ascii"))
        node_digests[node] = h.digest()
    root_h = hashlib.blake2b(digest_size=16)
    root_h.update(b"1" if tree.is_rooted else b"0")
    if tree.seed_node is not None:
        root_h.update(node_digests[tree.seed_node])
    return root_h.digest()


def _has_polytomy(tree):
    """Return True if any internal node in ``tree`` has more than 2 children."""
    if tree is None or tree.seed_node is None:
        return False
    return any(len(nd.child_nodes()) > 2 for nd in tree.postorder_internal_node_iter())


def _resolve_polytomies_clone(tree):
    """Return a deterministically binarized clone when ``tree`` has polytomies, else ``tree``."""
    if not _has_polytomy(tree):
        return tree
    cloned = TreeOps.clone_tree(tree)
    canonicalize_tree(cloned)
    cloned.resolve_polytomies(limit=2, update_bipartitions=False)
    return cloned


class Reconciler(object):

    """
        A callable class used to reconcile topological differences between pairs of trees
    """

    def __init__(
        self,
        raxml,
        lower_bound_ratio=0.1,
        prior_gamma=0.0,
        independent_segments=False,
        **kwargs,
    ):
        '''
            Parameters:
                raxml (RAxML): instance of RAxML runner used to compute seq likelihoods
                lower_bound_ratio (float): lower bound ratio used by branch-and-bound algorithm
                prior_gamma (float): rate at which likelihood contribution from external sites decays exponentially
                independent_segments (bool): when True (reassortment mode), isolate scoring strictly
                    to each segment's own sites (no cross-segment prior_gamma leakage) and normalize
                    working ref branch lengths to alt.length() in substitution mode (default False).

            Optional keyword arguments:
                temp_dir (str): directory to store temp output
                beam_width (int): max partially reconciled trees carried forward per MAF subtree.
                    Set None to disable.
                beam_mode (str): 'likelihood' (default, top raw logL) or 'pareto' (upper convex
                    hull / Pareto frontier over (alt_steps, logL) so parsimonious paths are not
                    evicted by small noisy alt gains).
                min_alt_logl_gain (float): minimum log-likelihood gain (alt_like - ref_like)
                    required before retaining an alt regraft (default 0.0; e.g. 2.0 collapses
                    unsupported polytomy splits matching ~p<0.05 LRT).
                max_search_nodes (int): hard cap on search nodes evaluated. Set None to disable.
                canonicalize (bool): canonicalize child ordering on candidate trees (default True)
                deduplicate (bool): merge identical candidate states within a level (default True)
                batch_scoring (bool): score each frontier level in batched RAxML-NG calls (default True)
                cache_max_entries (int): max cached candidate tree likelihoods per reconciliation call
                max_batch_trees (int): max candidate trees per RAxML-NG batch invocation
                tree_units (str): 'substitutions'/'divergence' or 'dated'/'time'/'generations'
        '''

        self.raxml = raxml
        self.lower_bound_ratio = lower_bound_ratio
        self.prior_gamma = prior_gamma
        self.independent_segments = bool(independent_segments)
        self.temp_dir = kwargs.get('temp_dir', './')
        self.beam_width = kwargs.get('beam_width', 256)
        beam_mode = str(kwargs.get('beam_mode', 'likelihood')).strip().lower()
        if beam_mode not in ('likelihood', 'pareto'):
            raise ValueError(f"Unsupported beam_mode '{beam_mode}'; expected 'likelihood' or 'pareto'")
        self.beam_mode = beam_mode
        self.min_alt_logl_gain = max(0.0, float(kwargs.get('min_alt_logl_gain', 0.0)))
        self.max_search_nodes = kwargs.get('max_search_nodes', 25000)
        self.canonicalize = bool(kwargs.get('canonicalize', True))
        self._deduplicate_explicit = 'deduplicate' in kwargs
        self.deduplicate = bool(kwargs.get('deduplicate', True))
        self.batch_scoring = bool(kwargs.get('batch_scoring', True))
        self.cache_max_entries = max(0, int(kwargs.get('cache_max_entries', 4096)))
        self.max_batch_trees = kwargs.get('max_batch_trees', None)
        raw_tree_units = kwargs.get('tree_units', TREE_UNITS_SUBSTITUTIONS)
        self.tree_units = normalize_tree_units(raw_tree_units)
        self._raw_tree_units = raw_tree_units if raw_tree_units is not None else TREE_UNITS_SUBSTITUTIONS
        self.clock_rate = kwargs.get('clock_rate', None)
        self._active_branch_scale = 1.0
        self._sequence_file_cache = {}
        self._active_temp_dir = None
        self._active_subset_seq_key = None
        self._active_subset_seq_file = None
        self._guide_ref = None
        self._ref_leaf_sets = None
        self._guide_alt = None
        self._alt_leaf_sets = None
        self._active_site_slice = None
        self._untrimmed_seq_length = None
        self._score_cache = OrderedDict()

    def _get_subset_seq_file(self, tree, seq_dict):
        run_temp_dir = self._active_temp_dir or self.temp_dir
        os.makedirs(run_temp_dir, exist_ok=True)
        sequence_key = tuple(sorted(nd.taxon.label for nd in tree.leaf_node_iter()))
        if (
            self._active_subset_seq_key == sequence_key
            and self._active_subset_seq_file is not None
            and os.path.exists(self._active_subset_seq_file)
        ):
            return self._active_subset_seq_file

        # Unlink any prior level's subset alignment if writing to a different path,
        # and reuse a single active path so disk usage stays bounded to one alignment.
        temp_seq_file = os.path.join(run_temp_dir, 'temp_seqs_active.fasta')
        if (
            self._active_subset_seq_file is not None
            and self._active_subset_seq_file != temp_seq_file
            and os.path.exists(self._active_subset_seq_file)
        ):
            try:
                os.remove(self._active_subset_seq_file)
            except OSError:
                pass
        temp_records = [seq_dict[label] for label in sequence_key]
        SeqIO.write(temp_records, temp_seq_file, "fasta")
        self._active_subset_seq_key = sequence_key
        self._active_subset_seq_file = temp_seq_file
        self._sequence_file_cache = {sequence_key: temp_seq_file}
        return temp_seq_file

    def _cache_get(self, key):
        if self.cache_max_entries <= 0:
            return None
        val = self._score_cache.get(key)
        if val is not None:
            self._score_cache.move_to_end(key)
        return val

    def _cache_put(self, key, value):
        if self.cache_max_entries <= 0:
            return
        self._score_cache[key] = float(value)
        self._score_cache.move_to_end(key)
        while len(self._score_cache) > self.cache_max_entries:
            self._score_cache.popitem(last=False)

    def _reduce_site_likelihoods(self, site_likes, site_weights):
        arr = np.asarray(site_likes, dtype=float)
        if (
            self._active_site_slice is not None
            and self._untrimmed_seq_length is not None
            and arr.size == self._untrimmed_seq_length
            and arr.size != (self._active_site_slice[1] - self._active_site_slice[0])
        ):
            s0, s1 = self._active_site_slice
            arr = arr[s0:s1]
        if site_weights is None:
            return float(np.sum(arr))
        return float(np.dot(arr, site_weights))

    def _select_pair_branches(
        self, rec_tree_ref, ref_like, ref_key, rec_tree_alt, alt_like, alt_key
    ):
        """Select which of (ref, alt) candidates to retain at a MAF step."""
        if self.min_alt_logl_gain > 0.0:
            gain = alt_like - ref_like
            if gain < self.min_alt_logl_gain:
                return [(rec_tree_ref, ref_like, ref_key, "ref")]
            candidates = [(rec_tree_alt, alt_like, alt_key, "alt")]
            if math.exp(self.min_alt_logl_gain - gain) > self.lower_bound_ratio:
                candidates.append((rec_tree_ref, ref_like, ref_key, "ref"))
            return candidates

        if ref_like > alt_like:
            candidates = [(rec_tree_ref, ref_like, ref_key, "ref")]
            if math.exp(alt_like - ref_like) > self.lower_bound_ratio:
                candidates.append((rec_tree_alt, alt_like, alt_key, "alt"))
            return candidates
        candidates = [(rec_tree_alt, alt_like, alt_key, "alt")]
        if math.exp(ref_like - alt_like) > self.lower_bound_ratio:
            candidates.append((rec_tree_ref, ref_like, ref_key, "ref"))
        return candidates

    def _build_candidate_pair(self, parent, sub_tree, ref, alt):
        rec_tree = parent.tree

        logging.debug("Finding attachment edges")
        alt_leaf_sets = self._alt_leaf_sets if self._guide_alt is alt else None
        ref_leaf_sets = self._ref_leaf_sets if self._guide_ref is ref else None
        attachment_edge_alt = find_attachment_edge(
            rec_tree, alt, sub_tree, guide_leaf_sets=alt_leaf_sets
        )
        rec_tree_clone = TreeOps.clone_tree(rec_tree)
        attachment_edge_ref = find_attachment_edge(
            rec_tree_clone, ref, sub_tree, guide_leaf_sets=ref_leaf_sets
        )

        logging.debug("Attaching subtrees")
        sub_tree_clone = TreeOps.clone_tree(sub_tree)
        sub_tree_2 = TreeOps.clone_tree(sub_tree)
        rec_tree_ref = attach_subtree(
            rec_tree_clone, sub_tree_clone, ref, attachment_edge_ref, tree_units=self.tree_units
        )
        rec_tree_alt = attach_subtree(
            rec_tree, sub_tree_2, alt, attachment_edge_alt, tree_units=self.tree_units
        )
        if self.canonicalize:
            canonicalize_tree(rec_tree_ref)
            canonicalize_tree(rec_tree_alt)
        return rec_tree_ref, rec_tree_alt

    def _score_tree_batch(self, trees, seq_dict, site_weights):
        if not trees:
            return []
        if len(trees[0]) <= 3:
            return [0.0] * len(trees)

        temp_seq_file = self._get_subset_seq_file(trees[0], seq_dict)
        chunk_size = self.max_batch_trees or getattr(self.raxml, "max_batch_trees", 32)
        chunk_size = max(1, int(chunk_size))
        scores = []
        for start in range(0, len(trees), chunk_size):
            chunk = trees[start:start + chunk_size]
            batch_site_likes = self.raxml.get_site_likelihoods_batch(
                chunk,
                temp_seq_file,
                max_batch_trees=chunk_size,
                branch_scale=self._active_branch_scale,
            )
            for site_likes in batch_site_likes:
                scores.append(self._reduce_site_likelihoods(site_likes, site_weights))
        return scores

    def __call__(self, ref, alt, maf, seq_file, start_pos=None, end_pos=None):
        """
            Reconcile a pair of trees (ref and alt) through their MAF using iterative branch and bound regrafting
            Produces a set of reconciled trees with high likelihood given the sequence data
            If reconciling a local tree for a given genome region, can specify start and end position of region

            Parameters:
               ref (dendropy.Tree): input ref tree (T1)
               alt (dendropy.Tree): input alt tree (T2)
               maf (dendropy.TreeList): maximum agreement forest between ref and alt
               seq_file (str): fasta sequence file containing alignment

            Optional keyword arguments:
                start_pos (int): start position in seq alignment
                end_pos (int): end position in seq alignment

            Returns:
               sampled_trees (list(ReconciledTree)): List of reconciled trees
        """

        my_records = list(SeqIO.parse(seq_file, "fasta"))

        seq_dict = _build_seq_lookup(my_records, seq_file)
        total_length = len(seq_dict[next(iter(seq_dict))].seq)

        # Assume entire align in seq_file is genomic region if start/end positions not given
        if not start_pos:
            start_pos = 0
        if not end_pos:
            end_pos = total_length

        # Precompute site discount weights once per reconciliation call and trim
        # zero-weight flanking sites (weight <= 1e-12) when prior_gamma > 0 so
        # dead flanking segments are not written or scored in RAxML.
        # In independent_segments mode (reassortment), strictly isolate the active
        # segment [start_pos, end_pos) with zero flanking-site leakage.
        self._active_site_slice = (0, total_length)
        self._untrimmed_seq_length = total_length
        if self.independent_segments:
            site_weights = None
            if start_pos > 0 or end_pos < total_length:
                self._active_site_slice = (start_pos, end_pos)
                trimmed_records = {}
                for alias, rec in seq_dict.items():
                    rec_id = rec.id
                    if rec_id not in trimmed_records:
                        trimmed_records[rec_id] = SeqRecord(
                            rec.seq[start_pos:end_pos],
                            id=rec.id,
                            name=rec.name,
                            description=rec.description,
                        )
                    seq_dict[alias] = trimmed_records[rec_id]
                end_pos = end_pos - start_pos
                start_pos = 0
            left_dists = np.array([], dtype=float)
            right_dists = np.array([], dtype=float)
        else:
            left_dists = np.abs(np.arange(0, start_pos) - start_pos)
            right_dists = np.abs(np.arange(end_pos, total_length) - end_pos)
            if self.prior_gamma == 0.0:
                site_weights = None
            else:
                site_weights = np.ones(total_length, dtype=float)
                if start_pos > 0:
                    site_weights[:start_pos] = np.exp(-self.prior_gamma * left_dists)
                if end_pos < total_length:
                    site_weights[end_pos:] = np.exp(-self.prior_gamma * right_dists)
                if self.prior_gamma > 0.0:
                    active_idx = np.flatnonzero(site_weights > 1e-12)
                    if active_idx.size > 0:
                        active_start = int(active_idx[0])
                        active_end = int(active_idx[-1]) + 1
                        if active_start > 0 or active_end < total_length:
                            self._active_site_slice = (active_start, active_end)
                            trimmed_records = {}
                            for alias, rec in seq_dict.items():
                                rec_id = rec.id
                                if rec_id not in trimmed_records:
                                    trimmed_records[rec_id] = SeqRecord(
                                        rec.seq[active_start:active_end],
                                        id=rec.id,
                                        name=rec.name,
                                        description=rec.description,
                                    )
                                seq_dict[alias] = trimmed_records[rec_id]
                            site_weights = site_weights[active_start:active_end]
                            start_pos = start_pos - active_start
                            end_pos = end_pos - active_start
                            trimmed_len = active_end - active_start
                            left_dists = np.abs(np.arange(0, start_pos) - start_pos)
                            right_dists = np.abs(np.arange(end_pos, trimmed_len) - end_pos)

        # Resolve any polytomies on working clones so regrafting and RAxML stay strictly binary.
        ref = _resolve_polytomies_clone(ref)
        alt = _resolve_polytomies_clone(alt)
        if any(_has_polytomy(st) for st in maf):
            maf = dendropy.TreeList(
                [_resolve_polytomies_clone(st) for st in maf],
                taxon_namespace=getattr(maf, "taxon_namespace", ref.taxon_namespace),
            )

        # In independent-segment substitution mode (reassortment), rescale a working
        # copy of ref to match alt's total divergence so slower/faster segments (e.g.
        # flu MP vs HA) do not suffer systematic branch-scale logL bias during regrafting.
        if self.independent_segments and self.tree_units == TREE_UNITS_SUBSTITUTIONS:
            ref_len = float(ref.length())
            alt_len = float(alt.length())
            if (
                math.isfinite(ref_len)
                and math.isfinite(alt_len)
                and ref_len > 0.0
                and alt_len > 0.0
                and not math.isclose(ref_len, alt_len, rel_tol=1e-6, abs_tol=0.0)
            ):
                scale = alt_len / ref_len
                ref = TreeOps.clone_tree(ref)
                for edge in ref.postorder_edge_iter():
                    if edge.length is not None and edge.length > 0.0:
                        edge.length = float(edge.length) * scale

        self._sequence_file_cache = {}
        self._active_subset_seq_key = None
        self._active_subset_seq_file = None
        self._score_cache = OrderedDict()

        # For dated trees (years/generations), scale branches into substitutions/site
        # strictly inside RAxML-NG scoring so long time-unit branches do not saturate.
        if self.tree_units == TREE_UNITS_DATED:
            if self.clock_rate is not None and float(self.clock_rate) > 0.0:
                self._active_branch_scale = float(self.clock_rate)
            else:
                self._active_branch_scale = estimate_tree_clock_scale(
                    alt, seq_dict, start_pos=start_pos, end_pos=end_pos
                )
        else:
            self._active_branch_scale = 1.0

        # Precompute consistent ages on guide trees (preserving dated tip ages if dated).
        calc_consistent_node_ages(ref, tree_units=self.tree_units)
        calc_consistent_node_ages(alt, tree_units=self.tree_units)
        if self.tree_units == "dated":
            ref_tip_ages = {
                lf.taxon.label: float(getattr(lf, "_tip_age", lf.age))
                for lf in ref.leaf_node_iter()
                if lf.taxon is not None
            }
            for subtree in maf:
                for lf in subtree.leaf_node_iter():
                    if lf.taxon is not None and lf.taxon.label in ref_tip_ages:
                        lf._tip_age = ref_tip_ages[lf.taxon.label]

        # Reverse order MAF subtrees so we start with largest connected component
        maf = list(reversed(maf))

        logging.info("Starting regrafting")
        logging.info("Subtrees in MAF: %s", str(len(maf)))

        root_tree = TreeOps.clone_tree(maf[0])
        if self.canonicalize:
            canonicalize_tree(root_tree)
        root = ReconciledTree(parent=None, tree=root_tree, index=0)

        sampled_trees = []
        frontier = [root]

        nodes_visited = 0
        ref_count = 0
        alt_count = 0
        truncated_levels = 0
        dedup_merged = 0
        budget_exhausted = False

        custom_scorer = type(self)._score_candidates is not _ORIG_SCORE_CANDIDATES
        use_batched = (
            self.batch_scoring
            and not custom_scorer
            and hasattr(self.raxml, "get_site_likelihoods_batch")
        )
        deduplicate_active = self.deduplicate and (self._deduplicate_explicit or not custom_scorer)

        # Precompute guide tree leaf sets once per reconciliation call instead of
        # re-traversing ref and alt for every candidate edge search.
        self._guide_ref = ref
        self._ref_leaf_sets = _postorder_leaf_sets(ref)
        self._guide_alt = alt
        self._alt_leaf_sets = _postorder_leaf_sets(alt)
        os.makedirs(self.temp_dir, exist_ok=True)
        try:
            with tempfile.TemporaryDirectory(
                prefix="espalier_rec_", dir=self.temp_dir
            ) as run_temp_dir:
                self._active_temp_dir = run_temp_dir
                while frontier:

                    if frontier[0].index + 1 == len(maf):
                        for parent in frontier:
                            nodes_visited += 1
                            if len(parent.tree) != len(ref):
                                logging.warning("Trees of unequal size found!!")
                            parent.source = 'Reconciled'
                            sampled_trees.append(parent)
                            logging.debug("Reached tip node in search tree. Output tree #: %s", str(len(sampled_trees)))
                        break

                    next_frontier = []
                    maf_index = frontier[0].index + 1
                    sub_tree = maf[maf_index]

                    if self.max_search_nodes:
                        remaining_budget = max(0, int(self.max_search_nodes) - nodes_visited)
                        if remaining_budget == 0:
                            budget_exhausted = True
                            break
                        to_expand = frontier[:remaining_budget]
                        unexpanded = frontier[remaining_budget:]
                    else:
                        to_expand = frontier
                        unexpanded = []

                    if use_batched:
                        pairs = []
                        unique_to_score = OrderedDict()
                        for parent in to_expand:
                            nodes_visited += 1
                            if nodes_visited % 10 == 0:
                                logging.info("Processing next search node : %s", str(nodes_visited))
                            rec_tree_ref, rec_tree_alt = self._build_candidate_pair(parent, sub_tree, ref, alt)
                            ref_key = _tree_state_digest(rec_tree_ref)
                            alt_key = _tree_state_digest(rec_tree_alt)
                            pairs.append((parent, rec_tree_ref, ref_key, rec_tree_alt, alt_key))
                            if self._cache_get(ref_key) is None and ref_key not in unique_to_score:
                                unique_to_score[ref_key] = rec_tree_ref
                            if (
                                (not deduplicate_active or alt_key != ref_key)
                                and self._cache_get(alt_key) is None
                                and alt_key not in unique_to_score
                            ):
                                unique_to_score[alt_key] = rec_tree_alt

                        if unique_to_score:
                            keys_list = list(unique_to_score.keys())
                            trees_list = list(unique_to_score.values())
                            scores = self._score_tree_batch(trees_list, seq_dict, site_weights)
                            for key, score in zip(keys_list, scores):
                                self._cache_put(key, score)

                        seen_states = {}
                        for parent, rec_tree_ref, ref_key, rec_tree_alt, alt_key in pairs:
                            ref_like = self._cache_get(ref_key)
                            if deduplicate_active and alt_key == ref_key:
                                alt_like = ref_like
                                candidates = [(rec_tree_ref, ref_like, ref_key, "ref")]
                            else:
                                alt_like = self._cache_get(alt_key)
                                candidates = self._select_pair_branches(
                                    rec_tree_ref, ref_like, ref_key, rec_tree_alt, alt_like, alt_key
                                )

                            parent_alt_steps = int(getattr(parent, "alt_steps", 0))
                            for cand_tree, cand_like, cand_key, branch_kind in candidates:
                                if branch_kind == "ref":
                                    ref_count += 1
                                    child_alt_steps = parent_alt_steps
                                else:
                                    alt_count += 1
                                    child_alt_steps = parent_alt_steps + 1
                                child = ReconciledTree(
                                    parent=None,
                                    tree=cand_tree,
                                    index=maf_index,
                                    like=cand_like,
                                    alt_steps=child_alt_steps,
                                )
                                if deduplicate_active:
                                    existing = seen_states.get(cand_key)
                                    if existing is not None:
                                        dedup_merged += 1
                                        if (cand_like, -child_alt_steps) > (
                                            existing.like,
                                            -int(getattr(existing, "alt_steps", 0)),
                                        ):
                                            seen_states[cand_key] = child
                                    else:
                                        seen_states[cand_key] = child
                                else:
                                    next_frontier.append(child)

                        if deduplicate_active:
                            next_frontier = list(seen_states.values())

                        if unexpanded:
                            next_frontier.extend(unexpanded)
                            budget_exhausted = True
                            frontier = next_frontier
                            break

                    else:
                        seen_states = {}
                        for position, parent in enumerate(frontier):
                            maf_index = parent.index + 1

                            if maf_index == len(maf):
                                nodes_visited += 1
                                if len(parent.tree) != len(ref):
                                    logging.warning("Trees of unequal size found!!")
                                parent.source = 'Reconciled'
                                sampled_trees.append(parent)
                                logging.debug("Reached tip node in search tree. Output tree #: %s", str(len(sampled_trees)))
                                continue

                            if self.max_search_nodes and nodes_visited >= self.max_search_nodes:
                                next_frontier.extend(frontier[position:])
                                budget_exhausted = True
                                break

                            nodes_visited += 1
                            if nodes_visited % 10 == 0:
                                logging.info("Processing next search node : %s", str(nodes_visited))

                            rec_tree_ref, ref_like, rec_tree_alt, alt_like = self._score_candidates(
                                parent, maf[maf_index], ref, alt, seq_dict, start_pos, end_pos, left_dists, right_dists
                            )

                            logging.debug("Updating search tree")

                            chosen = self._select_pair_branches(
                                rec_tree_ref, ref_like, None, rec_tree_alt, alt_like, None
                            )

                            parent_alt_steps = int(getattr(parent, "alt_steps", 0))
                            for cand_tree, cand_like, _cand_key, branch_kind in chosen:
                                if branch_kind == "ref":
                                    ref_count += 1
                                    child_alt_steps = parent_alt_steps
                                else:
                                    alt_count += 1
                                    child_alt_steps = parent_alt_steps + 1
                                child = ReconciledTree(
                                    parent=None,
                                    tree=cand_tree,
                                    index=maf_index,
                                    like=cand_like,
                                    alt_steps=child_alt_steps,
                                )
                                if deduplicate_active:
                                    cand_key = _tree_state_digest(cand_tree)
                                    existing = seen_states.get(cand_key)
                                    if existing is not None:
                                        dedup_merged += 1
                                        if (cand_like, -child_alt_steps) > (
                                            existing.like,
                                            -int(getattr(existing, "alt_steps", 0)),
                                        ):
                                            seen_states[cand_key] = child
                                    else:
                                        seen_states[cand_key] = child
                                else:
                                    next_frontier.append(child)

                        if deduplicate_active and not budget_exhausted:
                            next_frontier = list(seen_states.values())

                        if budget_exhausted:
                            if deduplicate_active:
                                next_frontier = list(seen_states.values()) + next_frontier
                            frontier = next_frontier
                            break

                    if self.beam_width and len(next_frontier) > self.beam_width:
                        if self.beam_mode == "pareto":
                            next_frontier = select_pareto_beam(next_frontier, self.beam_width)
                        else:
                            next_frontier.sort(key=lambda nd: nd.like, reverse=True)
                            next_frontier = next_frontier[:self.beam_width]
                        truncated_levels += 1

                    prev_frontier_len = len(frontier)
                    frontier = next_frontier
                    if prev_frontier_len >= 16:
                        gc.collect()

                if budget_exhausted:
                    max_index = max(nd.index for nd in frontier)
                    deepest = [nd for nd in frontier if nd.index == max_index]
                    best_partial = max(deepest, key=lambda nd: nd.like)
                    logging.warning(
                        "Reconciler hit its search budget of %s nodes after regrafting %s of %s MAF subtrees. "
                        "Completing the best partial tree greedily. Raise max_search_nodes or lower "
                        "lower_bound_ratio if this happens routinely.",
                        str(self.max_search_nodes), str(max_index), str(len(maf) - 1))
                    completed, greedy_alt, greedy_ref = self._complete_greedily(
                        best_partial, maf, ref, alt, seq_dict, start_pos, end_pos, left_dists, right_dists
                    )
                    alt_count += greedy_alt
                    ref_count += greedy_ref
                    nodes_visited += greedy_alt + greedy_ref
                    sampled_trees.append(completed)
        finally:
            self._active_temp_dir = None
            self._active_subset_seq_key = None
            self._active_subset_seq_file = None
            self._sequence_file_cache = {}
            self._guide_ref = None
            self._ref_leaf_sets = None
            self._guide_alt = None
            self._alt_leaf_sets = None
            self._active_site_slice = None
            self._untrimmed_seq_length = None

        if truncated_levels:
            logging.warning(
                "Reconciler beam width of %s truncated %s of %s MAF levels",
                str(self.beam_width), str(truncated_levels), str(len(maf) - 1))

        logging.info("Search nodes evaluated = " + f'{nodes_visited}')
        logging.info("Alt / ref reattachments = " + f'{alt_count}' + ' / ' + f'{ref_count}')
        if dedup_merged:
            logging.info("Duplicate intermediate states merged = %s", str(dedup_merged))

        return sampled_trees

    def _score_candidates(self, parent, sub_tree, ref, alt, seq_dict, start_pos, end_pos, left_dists, right_dists):
        """
            Regraft sub_tree onto a partially reconciled tree twice, once at the position
            implied by REF and once at the position implied by ALT, and score both against
            the sequence data.

            Building the ALT candidate consumes parent.tree in place, so a given search
            node must only ever be expanded once.
        """

        rec_tree_ref, rec_tree_alt = self._build_candidate_pair(parent, sub_tree, ref, alt)

        if len(rec_tree_alt) > 3:  # min tree size for RAxML is 4
            logging.debug("Computing site likelihoods")
            temp_seq_file = self._get_subset_seq_file(rec_tree_alt, seq_dict)

            if self.batch_scoring and hasattr(self.raxml, "get_site_likelihoods_batch"):
                alt_site_likes, ref_site_likes = self.raxml.get_site_likelihoods_batch(
                    [rec_tree_alt, rec_tree_ref],
                    temp_seq_file,
                    branch_scale=self._active_branch_scale,
                )
            else:
                run_temp_dir = self._active_temp_dir or self.temp_dir
                os.makedirs(run_temp_dir, exist_ok=True)
                alt_tree_file = os.path.join(run_temp_dir, 'temp_alt.tre')
                rec_tree_alt.write(path=alt_tree_file, schema='newick', suppress_annotations=True, suppress_rooting=True)
                ref_tree_file = os.path.join(run_temp_dir, 'temp_ref.tre')
                rec_tree_ref.write(path=ref_tree_file, schema='newick', suppress_annotations=True, suppress_rooting=True)
                alt_site_likes = self.raxml.get_site_likelihoods(alt_tree_file, temp_seq_file)
                ref_site_likes = self.raxml.get_site_likelihoods(ref_tree_file, temp_seq_file)

            if (
                self._active_site_slice is not None
                and self._untrimmed_seq_length is not None
                and len(alt_site_likes) == self._untrimmed_seq_length
                and len(alt_site_likes) != (self._active_site_slice[1] - self._active_site_slice[0])
            ):
                s0, s1 = self._active_site_slice
                alt_site_likes = alt_site_likes[s0:s1]
                ref_site_likes = ref_site_likes[s0:s1]

            alt_local_like = float(np.sum(alt_site_likes[start_pos:end_pos]))
            ref_local_like = float(np.sum(ref_site_likes[start_pos:end_pos]))

            left_discount = np.exp(-self.prior_gamma * left_dists)
            right_discount = np.exp(-self.prior_gamma * right_dists)

            alt_global_like = float(np.dot(alt_site_likes[:start_pos], left_discount))
            alt_global_like += float(np.dot(alt_site_likes[end_pos:], right_discount))
            ref_global_like = float(np.dot(ref_site_likes[:start_pos], left_discount))
            ref_global_like += float(np.dot(ref_site_likes[end_pos:], right_discount))
        else:
            alt_local_like = 0.0
            ref_local_like = 0.0
            alt_global_like = 0.0
            ref_global_like = 0.0

        alt_like = alt_local_like + alt_global_like
        ref_like = ref_local_like + ref_global_like
        logging.debug('Alt / ref likelihood = ' + f'{alt_like:.2f}' + ' / ' + f'{ref_like:.2f}')

        return rec_tree_ref, ref_like, rec_tree_alt, alt_like

    def _complete_greedily(self, node, maf, ref, alt, seq_dict, start_pos, end_pos, left_dists, right_dists):
        """
            Extend a partially reconciled tree into a full tree without ever branching,
            always taking the higher likelihood regraft.
        """

        alt_count = 0
        ref_count = 0

        while node.index + 1 < len(maf):
            maf_index = node.index + 1
            rec_tree_ref, ref_like, rec_tree_alt, alt_like = self._score_candidates(
                node, maf[maf_index], ref, alt, seq_dict, start_pos, end_pos, left_dists, right_dists
            )

            parent_alt_steps = int(getattr(node, "alt_steps", 0))
            if (alt_like - ref_like) < self.min_alt_logl_gain or (
                self.min_alt_logl_gain == 0.0 and ref_like > alt_like
            ):
                node = ReconciledTree(
                    parent=None,
                    tree=rec_tree_ref,
                    index=maf_index,
                    like=ref_like,
                    alt_steps=parent_alt_steps,
                )
                ref_count += 1
            else:
                node = ReconciledTree(
                    parent=None,
                    tree=rec_tree_alt,
                    index=maf_index,
                    like=alt_like,
                    alt_steps=parent_alt_steps + 1,
                )
                alt_count += 1

        node.source = 'Reconciled'

        return node, alt_count, ref_count


_ORIG_SCORE_CANDIDATES = Reconciler._score_candidates


def select_pareto_beam(candidates, beam_width):
    """Select up to beam_width candidates spanning the (alt_steps, like) Pareto frontier.

    Any candidate with more alt_steps and <= likelihood than another candidate is
    strictly dominated under every positive Viterbi SPR transition penalty. We
    prioritize the upper convex hull of (alt_steps, like) — the exact set of
    states that can win Viterbi for some recombination rate > 0 — then fill
    remaining slots across undominated Pareto points and top raw likelihoods.
    """
    if len(candidates) <= beam_width:
        return list(candidates)

    by_k = {}
    for nd in candidates:
        k = int(getattr(nd, "alt_steps", 0))
        prev = by_k.get(k)
        if prev is None or nd.like > prev.like:
            by_k[k] = nd

    pareto = []
    best_like = -math.inf
    for k in sorted(by_k):
        nd = by_k[k]
        if nd.like > best_like:
            pareto.append(nd)
            best_like = nd.like

    hull = []
    for nd in pareto:
        k_new = int(getattr(nd, "alt_steps", 0))
        while len(hull) >= 2:
            a, b = hull[-2], hull[-1]
            ka, kb = int(getattr(a, "alt_steps", 0)), int(getattr(b, "alt_steps", 0))
            if (b.like - a.like) * (k_new - kb) <= (nd.like - b.like) * (kb - ka):
                hull.pop()
            else:
                break
        hull.append(nd)

    selected = []
    selected_ids = set()

    def _add(nd):
        oid = id(nd)
        if oid not in selected_ids:
            selected_ids.add(oid)
            selected.append(nd)

    if len(hull) <= beam_width:
        for nd in hull:
            _add(nd)
    else:
        _add(hull[0])
        _add(hull[-1])
        slots = beam_width - len(selected)
        if slots > 0:
            inner = hull[1:-1]
            for idx in np.linspace(0, len(inner) - 1, slots, dtype=int):
                _add(inner[int(idx)])

    if len(selected) < beam_width:
        rem_pareto = [nd for nd in pareto if id(nd) not in selected_ids]
        slots = beam_width - len(selected)
        if len(rem_pareto) <= slots:
            for nd in rem_pareto:
                _add(nd)
        elif slots > 0:
            for idx in np.linspace(0, len(rem_pareto) - 1, slots, dtype=int):
                _add(rem_pareto[int(idx)])

    if len(selected) < beam_width:
        rest = [nd for nd in candidates if id(nd) not in selected_ids]
        rest.sort(key=lambda nd: (nd.like, -int(getattr(nd, "alt_steps", 0))), reverse=True)
        for nd in rest[: beam_width - len(selected)]:
            _add(nd)

    selected.sort(key=lambda nd: (nd.like, -int(getattr(nd, "alt_steps", 0))), reverse=True)
    return selected[:beam_width]


class ReconciledTree:
    """
        Simple class for storing reconciled trees along with their metadata used for post-processing
    """
    def __init__(self, parent=None, tree=None, index=-1, like=0.0, source=None, alt_steps=0):
        self.parent = parent
        self.tree = tree
        self.index = index
        self.like = like
        self.source = source
        self.alt_steps = int(alt_steps)


def _postorder_leaf_sets(tree):
    """Compute descendant taxon-label frozensets for all nodes in one O(N) pass."""
    leaf_sets = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            leaf_sets[node] = frozenset((node.taxon.label,))
        else:
            merged = set()
            for ch in node.child_node_iter():
                merged.update(leaf_sets[ch])
            leaf_sets[node] = frozenset(merged)
    return leaf_sets


def find_attachment_edge(rec_tree, guide_tree, subtree, guide_leaf_sets=None):
    """
        Find edge in (reconciled) rec_tree where subtree attaches.
        Equivalent to the subtree's position in guide_tree.
    """

    subtree_taxa = {lf.taxon.label for lf in subtree.leaf_node_iter()}
    if guide_leaf_sets is None:
        guide_leaf_sets = _postorder_leaf_sets(guide_tree)
    rec_leaf_sets = _postorder_leaf_sets(rec_tree)
    rectree_taxa = rec_leaf_sets[rec_tree.seed_node]

    # Step 1: Find attachment edge in guide_tree
    found_edge = None
    for edge in guide_tree.postorder_edge_iter():
        if edge.head_node is None:
            continue
        if subtree_taxa.issubset(guide_leaf_sets[edge.head_node]):
            found_edge = edge
            break

    if found_edge is None or found_edge.tail_node is None:
        logging.debug("Attachment edge reached guide root; attaching above rec_tree root")
        return rec_tree.seed_node.edge

    # Step 2: Find equivalent edge in rec_tree to attach subtree
    edge = found_edge
    taxa_set_intersection = guide_leaf_sets[edge.tail_node] & rectree_taxa
    while not taxa_set_intersection:
        parent_edge = edge.tail_node.edge if edge.tail_node is not None else None
        if parent_edge is None or parent_edge.tail_node is None:
            return rec_tree.seed_node.edge
        edge = parent_edge
        taxa_set_intersection = guide_leaf_sets[edge.tail_node] & rectree_taxa

    attachment_edge = rec_tree.seed_node.edge
    for candidate_edge in rec_tree.postorder_edge_iter():
        if candidate_edge.head_node is None:
            continue
        if taxa_set_intersection.issubset(rec_leaf_sets[candidate_edge.head_node]):
            attachment_edge = candidate_edge
            break

    return attachment_edge


def _path_length_between(ancestor, descendant):
    """Sum branch lengths along the path from descendant up to ancestor, or None if unreachable."""
    if ancestor is None or descendant is None:
        return None
    total = 0.0
    curr = descendant
    while curr is not None and curr is not ancestor:
        total += float(curr.edge_length or 0.0)
        curr = curr.parent_node
    if curr is not ancestor:
        return None
    return total


def attach_subtree(
    rec_tree,
    sub_tree,
    attachment_tree,
    attachment_edge,
    midpoint=False,
    tree_units=TREE_UNITS_SUBSTITUTIONS,
):
    """
        Attach sub_tree to rec_tree along attachment_edge by regrafting.
        Attachment tree (guide tree) is used to determine the graft node height
        (dated trees) or evolutionary path branch lengths (substitution trees).
    """

    min_edge_length = 0.0
    normalized_units = normalize_tree_units(tree_units)

    attachment_parent_node = attachment_edge.tail_node
    attachment_sister_node = attachment_edge.head_node
    orig_root_edge_length = attachment_sister_node.edge_length
    deep_rooted = False
    if not attachment_parent_node:
        logging.debug("Deep rooting tree")
        calc_consistent_node_ages(sub_tree, tree_units=tree_units)
        subtree_height = float(sub_tree.seed_node.age)
        rec_tree = TreeOps.add_deep_root(
            rec_tree, min_root_height=subtree_height, tree_units=tree_units
        )
        deep_rooted = True
        attachment_parent_node = attachment_edge.tail_node
        attachment_sister_node = attachment_edge.head_node

    attachment_edge_length = attachment_sister_node.edge_length or 0.0

    if not midpoint and normalized_units == TREE_UNITS_DATED:
        calc_consistent_node_ages(sub_tree, tree_units=tree_units)
        subtree_height = float(sub_tree.seed_node.age)
        # Get chronologically consistent temporal constraints on graft node height
        calc_consistent_node_ages(rec_tree, tree_units=tree_units)
        attachment_parent_height = float(attachment_parent_node.age)
        max_height = attachment_parent_height
        sister_subtree_height = float(attachment_sister_node.age)
        min_height = max(sister_subtree_height, subtree_height)

        if attachment_parent_height < sister_subtree_height:
            logging.warning("Parent height is below sister subtree height")
        if attachment_parent_height < subtree_height:
            logging.debug("Parent height is below subtree height (different segment clock scale)")

    # Snapshot dated tip ages on attachment_sister_node BEFORE pruning it from rec_tree,
    # otherwise pruning deletes those leaves from rec_tree and resets historical tips to age 0.0.
    sister_tip_age_map = None
    if normalized_units == TREE_UNITS_DATED:
        if midpoint:
            calc_consistent_node_ages(rec_tree, tree_units=tree_units)
        sister_tip_age_map = {
            lf.taxon.label: float(getattr(lf, "_tip_age", lf.age))
            for lf in attachment_sister_node.leaf_iter()
            if lf.taxon is not None
        }

    graft_node = attachment_parent_node.new_child()

    sister_subtree = TreeOps.extract_subtree(rec_tree, attachment_sister_node)
    rec_tree.prune_subtree(
        attachment_sister_node, update_bipartitions=False, suppress_unifurcations=True
    )

    # Restore dated tip ages onto the extracted sister subtree.
    if sister_tip_age_map:
        for lf in sister_subtree.leaf_node_iter():
            if lf.taxon is not None and lf.taxon.label in sister_tip_age_map:
                lf._tip_age = sister_tip_age_map[lf.taxon.label]

    if midpoint:
        graft_node.edge.length = attachment_edge_length / 2.0
        sister_subtree_root = sister_subtree.seed_node
        sister_subtree_root.edge.length = attachment_edge_length / 2.0
        graft_node.add_child(sister_subtree_root)
        subtree_root = sub_tree.seed_node
        subtree_root.edge.length = attachment_edge_length / 2.0
        graft_node.add_child(subtree_root)
    elif normalized_units == TREE_UNITS_SUBSTITUTIONS:
        # On substitution-unit (often non-ultrametric) trees, derive regraft branch
        # lengths directly from evolutionary path lengths along the guide tree so
        # non-ultrametric clade depth differences do not collapse real branches to 0.
        sub_taxa = sorted(
            lf.taxon.label for lf in sub_tree.leaf_node_iter() if lf.taxon is not None
        )
        sis_taxa = sorted(
            lf.taxon.label for lf in sister_subtree.leaf_node_iter() if lf.taxon is not None
        )
        mrca_taxa = sorted(set(sub_taxa) | set(sis_taxa))
        mrca = attachment_tree.mrca(taxon_labels=mrca_taxa) if mrca_taxa else None
        sub_mrca = attachment_tree.mrca(taxon_labels=sub_taxa) if sub_taxa else None
        sis_mrca = attachment_tree.mrca(taxon_labels=sis_taxa) if sis_taxa else None

        d_sub = (
            _path_length_between(mrca, sub_mrca)
            if (mrca is not None and sub_mrca is not None and mrca is not sub_mrca)
            else None
        )
        d_sis = (
            _path_length_between(mrca, sis_mrca)
            if (mrca is not None and sis_mrca is not None and mrca is not sis_mrca)
            else None
        )

        if d_sub is None:
            existing_sub_len = sub_tree.seed_node.edge.length
            d_sub = (
                float(existing_sub_len)
                if existing_sub_len is not None and float(existing_sub_len) > 0.0
                else (min_edge_length if deep_rooted else attachment_edge_length / 2.0)
            )

        if deep_rooted:
            upper_len = min_edge_length
            if d_sis is not None:
                lower_len = max(d_sis, min_edge_length)
            else:
                # Do not inherit the synthetic ~1.0 stem length injected by add_deep_root.
                lower_len = (
                    float(orig_root_edge_length)
                    if orig_root_edge_length is not None and float(orig_root_edge_length) > 0.0
                    else min_edge_length
                )
        else:
            if d_sis is not None and 0.0 <= d_sis <= attachment_edge_length:
                lower_len = d_sis
                upper_len = attachment_edge_length - d_sis
            elif d_sis is not None and attachment_edge_length > 0.0:
                other_taxa = [
                    lf.taxon.label
                    for lf in attachment_parent_node.leaf_iter()
                    if lf.taxon is not None and lf.taxon.label != "dummy"
                ]
                parent_taxa = sorted(set(mrca_taxa) | set(other_taxa))
                parent_mrca = (
                    attachment_tree.mrca(taxon_labels=parent_taxa) if parent_taxa else None
                )
                d_up = (
                    _path_length_between(parent_mrca, mrca)
                    if (parent_mrca is not None and mrca is not None and parent_mrca is not mrca)
                    else None
                )
                if d_up is not None and (d_up + d_sis) > 0.0:
                    lower_len = attachment_edge_length * (d_sis / (d_up + d_sis))
                    upper_len = attachment_edge_length - lower_len
                else:
                    lower_len = attachment_edge_length / 2.0
                    upper_len = attachment_edge_length / 2.0
            else:
                lower_len = attachment_edge_length / 2.0
                upper_len = attachment_edge_length / 2.0

        graft_node.edge.length = max(upper_len, min_edge_length)
        sister_subtree_root = sister_subtree.seed_node
        sister_subtree_root.edge.length = max(lower_len, min_edge_length)
        graft_node.add_child(sister_subtree_root)
        subtree_root = sub_tree.seed_node
        subtree_root.edge.length = max(d_sub, min_edge_length)
        graft_node.add_child(subtree_root)
    else:
        # Use deterministic full-clade MRCA rather than leaf_nodes()[0], which
        # previously made graft heights sensitive to sibling child order.
        mrca_taxa = sorted(
            {lf.taxon.label for lf in sub_tree.leaf_node_iter()}
            | {lf.taxon.label for lf in sister_subtree.leaf_node_iter()}
        )
        if getattr(attachment_tree.seed_node, "age", None) is None:
            calc_consistent_node_ages(attachment_tree, tree_units=tree_units)
        mrca = attachment_tree.mrca(taxon_labels=mrca_taxa)
        graft_node_age = float(mrca.age) if mrca is not None else (min_height + max_height) / 2.0

        if max_height < min_height:
            graft_node_age = max_height
        elif graft_node_age < min_height or graft_node_age > max_height:
            graft_node_age = min_height + (max_height - min_height) / 2.0
        graft_node.edge.length = max(attachment_parent_height - graft_node_age, min_edge_length)

        TreeOps.regraft_subtree(
            sister_subtree,
            graft_node,
            graft_node_age,
            min_edge_length=min_edge_length,
            tree_units=tree_units,
        )
        TreeOps.regraft_subtree(
            sub_tree,
            graft_node,
            graft_node_age,
            min_edge_length=min_edge_length,
            tree_units=tree_units,
        )

    if deep_rooted:
        rec_tree = TreeOps.remove_deep_root(rec_tree)

    if not midpoint and normalized_units == TREE_UNITS_DATED:
        # Keep branch lengths clock-consistent with preserved dated _tip_age values
        # even when max_height < min_height clamped a regraft edge to 0.0.
        calc_consistent_node_ages(rec_tree, tree_units=tree_units, embed=True)

    for edge in rec_tree.postorder_edge_iter():
        if edge.length is not None and edge.length < 0.0:
            edge.length = min_edge_length
            logging.debug("Negative branch length in reconciled tree")

    if not rec_tree.is_rooted:
        logging.warning("Reconciled tree has lost rooting")

    return rec_tree


def reconcile_linked_heights(
    tree_path,
    min_branch_length=None,
    tree_units=TREE_UNITS_SUBSTITUTIONS,
    link_all_segments=False,
):
    """
        Reconcile node heights for equivalent clades across trees in ``tree_path``.

        Processes linked clade chains in globally bottom-up clade-size order so every
        descendant clade in every tree is finalized before any ancestor clade. Because
        descendant clades strictly contain fewer leaves than ancestors, this guarantees
        strict ``parent.age >= child.age + min_branch_length`` across all trees with
        zero negative branch lengths and no locked-parent inversions.

        When ``link_all_segments=False`` (default, recombination mode), only contiguous
        adjacent trees sharing a clade are linked along the linear genome.
        When ``link_all_segments=True`` (reassortment mode), equivalent clades are linked
        across ALL segments regardless of segment ordering, making reconciled node heights
        and total branch lengths bit-for-bit invariant to segment permutation.

        Parameters:
            tree_path (TreeList or list(dendropy.Tree)): local trees along the genome

        Optional keyword arguments:
            min_branch_length (float or None): minimum parent-above-child separation.
                When ``None`` (default), uses a tiny scale-aware separation derived
                from the trees' branch-length scale so substitution-unit trees are not
                inflated by the legacy 0.01 floor.
            tree_units (str): 'substitutions'/'divergence' or 'dated'/'time'/'generations'.
            link_all_segments (bool): link equivalent clades across all segments (default False).
    """

    if not tree_path:
        return tree_path

    mode = normalize_tree_units(tree_units)
    if min_branch_length is None:
        min_branch_length = default_min_branch_length(tree_path, tree_units=mode)
    else:
        min_branch_length = max(0.0, float(min_branch_length))

    path_length = len(tree_path)
    harmonized_tip_ages = None
    if mode == TREE_UNITS_DATED:
        # Harmonize heterochronous tip ages across all segments via segment-order-invariant
        # per-taxon medians before reconciling internal heights, preventing segment-order
        # drift and child >= parent mismatches in downstream TreeSequence conversion.
        tip_age_samples = {}
        for tree in tree_path:
            calc_consistent_node_ages(tree, tree_units=mode)
            for lf in tree.leaf_node_iter():
                if lf.taxon is not None:
                    label = lf.taxon.label
                    age = float(getattr(lf, "_tip_age", lf.age))
                    tip_age_samples.setdefault(label, []).append(age)
        raw_medians = {
            label: max(0.0, float(np.median(vals)))
            for label, vals in tip_age_samples.items()
        }
        if raw_medians:
            min_tip_age = min(raw_medians.values())
            harmonized_tip_ages = {
                label: max(0.0, age - min_tip_age)
                for label, age in raw_medians.items()
            }

    bipartition_maps = []
    for tree in tree_path:
        calc_consistent_node_ages(
            tree,
            tree_units=mode,
            tip_ages=harmonized_tip_ages,
            embed=True,
        )
        tree.encode_bipartitions(suppress_unifurcations=False)
        bipartition_maps.append(tree.split_bitmask_edge_map)

    if link_all_segments:
        # Group equivalent internal clades across ALL segments regardless of segment
        # order, sorted strictly bottom-up by (clade_size, canonical_leaf_labels).
        clade_groups = {}
        for tree_idx, tree in enumerate(tree_path):
            node_labels = {}
            for node in tree.postorder_node_iter():
                if node.is_leaf():
                    lbl = str(node.taxon.label) if node.taxon is not None else ""
                    node_labels[node] = (lbl,)
                else:
                    clade_key = tuple(
                        sorted(lbl for ch in node.child_node_iter() for lbl in node_labels[ch])
                    )
                    node_labels[node] = clade_key
                    clade_groups.setdefault(clade_key, []).append((tree_idx, node))
        chains = [
            (len(clade_key), clade_key, 0, linked_nodes)
            for clade_key, linked_nodes in clade_groups.items()
        ]
        chains.sort(key=lambda item: (item[0], item[1]))
    else:
        # Identify all contiguous chains of equivalent internal clades across adjacent trees.
        visited = set()
        chains = []
        for tree_idx, tree in enumerate(tree_path):
            for post_order_idx, node in enumerate(tree.postorder_internal_node_iter()):
                node_key = (tree_idx, node)
                if node_key in visited:
                    continue
                bitmask = node.edge.split_bitmask
                clade_size = sum(1 for _ in node.leaf_iter())
                linked_nodes = [(tree_idx, node)]
                visited.add(node_key)
                for next_idx in range(tree_idx + 1, path_length):
                    next_edge = bipartition_maps[next_idx].get(bitmask, None)
                    if next_edge is None or next_edge.head_node is None:
                        break
                    next_node = next_edge.head_node
                    if next_node.is_leaf():
                        break
                    next_key = (next_idx, next_node)
                    if next_key in visited:
                        break
                    linked_nodes.append((next_idx, next_node))
                    visited.add(next_key)
                chains.append((clade_size, post_order_idx, tree_idx, linked_nodes))

        # Process chains strictly bottom-up by clade size (smallest clades first).
        # For any chain, every proper descendant clade in every tree has strictly
        # smaller clade_size and already holds its finalized node.age.
        chains.sort(key=lambda item: (item[0], item[1], item[2]))

    for _clade_size, _order_key, _start_idx, linked_nodes in chains:
        initial_heights = sorted(float(nd.age) for _, nd in linked_nodes)
        max_child_age = max(
            float(child.age)
            for _, nd in linked_nodes
            for child in nd.child_node_iter()
        )
        new_height = float(np.median(initial_heights))
        min_constraint = max_child_age + min_branch_length
        if new_height < min_constraint:
            new_height = min_constraint
        if min_branch_length > 0.0 and new_height <= max_child_age:
            new_height = math.nextafter(max_child_age, math.inf)

        for _, nd in linked_nodes:
            nd.age = new_height
            nd.locked = True

    # Write exact parent.age - child.age branch lengths across all trees.
    for tree in tree_path:
        for node in tree.postorder_node_iter():
            if node.parent_node is not None:
                length = float(node.parent_node.age) - float(node.age)
                if length < 0.0:
                    logging.warning("Child edge length negative after height reconciliation!!")
                    length = 0.0
                node.edge.length = length
            else:
                if node.edge is not None:
                    node.edge.length = 0.0

    return tree_path
