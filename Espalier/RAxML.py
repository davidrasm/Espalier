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
############################

import numpy as np
import subprocess
import os
import re
import shutil
import tempfile
from pathlib import Path
import dendropy
import logging
from Espalier import TreeOps
from Espalier.RAxMLConfig import resolve_raxml_path
from Espalier.TreeTime import reroot_at_midpoint_preserving_taxa


_RAXML_FORCE_FLAGS = "msa_allgaps,perf_threads"


def _sort_children_canonically(tree):
    """Sort children of multifurcating nodes canonically by descendant tip labels (iterative)."""
    tip_labels = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            label = node.taxon.label if node.taxon is not None else (node.label or "")
            tip_labels[node] = (str(label),)
        else:
            children = node.child_nodes()
            if len(children) > 2:
                children.sort(key=lambda ch: (len(tip_labels[ch]), tip_labels[ch]))
                node.set_child_nodes(children)
            tip_labels[node] = tuple(sorted(lbl for ch in children for lbl in tip_labels[ch]))


def serialize_tree_for_raxml(tree, min_branch_length=1e-9, branch_scale=1.0):
    """Serialize a DendroPy tree to RAxML-safe Newick without mutating it.

    Optionally scales branch lengths by ``branch_scale`` (used for dated trees so
    RAxML-NG evaluates them in substitutions/site rather than raw years/generations),
    suppresses any singleton internal nodes and deterministically resolves any
    multifurcations on a lightweight clone if present, clamps negative/sub-threshold
    edges, and writes unquoted underscores.
    """
    scale = float(branch_scale)
    has_unifurcation = any(
        len(node.child_nodes()) == 1 for node in tree.postorder_internal_node_iter()
    )
    has_multifurcation = any(
        len(node.child_nodes()) > 2 for node in tree.postorder_internal_node_iter()
    )
    needs_clone = has_unifurcation or has_multifurcation
    target = TreeOps.clone_tree(tree) if needs_clone else tree
    if has_unifurcation:
        target.suppress_unifurcations(update_bipartitions=False)
    if has_multifurcation or any(
        len(node.child_nodes()) > 2 for node in target.postorder_internal_node_iter()
    ):
        _sort_children_canonically(target)
        target.resolve_polytomies(limit=2, update_bipartitions=False)

    adjusted = []
    try:
        for edge in target.postorder_edge_iter():
            if edge.length is not None:
                scaled = float(edge.length) * scale
                clamped = min_branch_length if scaled < min_branch_length else scaled
                if clamped != edge.length:
                    adjusted.append((edge, edge.length))
                    edge.length = clamped
        return (
            target.as_string(
                schema="newick",
                suppress_annotations=True,
                suppress_rooting=True,
                unquoted_underscores=True,
            ).strip()
            + "\n"
        )
    finally:
        if not needs_clone:
            for edge, original_length in adjusted:
                edge.length = original_length

class RAxMLRunner(object):
    
    """
        Wrappers for reconstructing trees and computing likelhoods using RAxML
    """
    
    def __init__(self, **kwargs):
        
        '''             
            Parameters:
               
            Optional keyword arguments:
                temp_dir (str): directory to store temp output
                threads (int): number of threads RAxML can use
                model (str): substitution model with specified rates e.g. GTR{1.0/2.0/1.0/1.0/2.0/1.0}+FU{0.25/0.25/0.25/0.25}+G4m{4.0}
                seed (int): random number seed
                raxml_path (str): path to RAxML application
                lsd_path (str): path to LSD application
        '''
        
        self.temp_dir = kwargs.get('temp_dir', './')
        self.threads = kwargs.get('threads', 1)
        self.model = kwargs.get('model', 'GTR{1.0/1.0/1.0/1.0/1.0/1.0}')
        self.seed = kwargs.get('seed', 12345)
        self.raxml_path = resolve_raxml_path(kwargs.get('raxml_path'))
        self.lsd_path = kwargs.get('lsd_path', 'lsd')
        self.max_batch_trees = int(kwargs.get('max_batch_trees', 32))
        self.precision = int(kwargs.get('precision', 6))


    @staticmethod
    def _run_subprocess(cmd_args, label="RAxML-NG"):
        cmd = [str(arg) for arg in cmd_args]
        try:
            return subprocess.run(
                cmd,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                errors="replace",
            )
        except subprocess.CalledProcessError as exc:
            logging.error("%s", exc.stdout)
            logging.error("Execution of %r failed!", cmd)
            raise RuntimeError(
                f"{label} failed (exit code {exc.returncode}): {exc.stdout}"
            ) from exc
        except OSError as exc:
            logging.error("Execution of %r failed: %s", cmd, exc)
            raise RuntimeError(f"{label} failed to start: {exc}") from exc

    def get_best_model(self,tree_file,seq_file,opt_branches=True,model='GTR+G'):

        '''
            Get best fitting substitution model for sequence alignment in seq_file given tree in tree_file
            by optimizing model parameters in RAxML-NG.

            Parameters:
               tree_file (str): input newick tree file
               seq_file (str): input fasta file containing seq alignment
               
            Optional keyword arguments:
                opt_branches (boolean): RAxML will optimize branch lengths if True
                model (str): substitution model specification to optimize (default: 'GTR+G')

            Returns:
                model (str): best fitting model in RAxML string format
        '''

        os.makedirs(self.temp_dir, exist_ok=True)
        opt_branches_arg = 'on' if opt_branches else 'off'

        with tempfile.TemporaryDirectory(prefix="raxml-model-", dir=self.temp_dir) as workdir:
            # Sanitize tree to fix any negative branch lengths or unifurcations before passing to RAxML
            sanitized_tree = self._sanitize_tree_file(tree_file, workdir=workdir)
            temp_prefix = os.path.join(workdir, 'model')

            # Optimize substitution model parameters for seq data given tree in RAxML
            cmd_args = [
                self.raxml_path,
                '--evaluate',
                '--msa', seq_file,
                '--threads', str(self.threads),
                '--model', str(model),
                '--tree', sanitized_tree,
                '--prefix', temp_prefix,
                '--opt-model', 'on',
                '--opt-branches', opt_branches_arg,
                '--force', _RAXML_FORCE_FLAGS,
                '--redo',
            ]
            self._run_subprocess(cmd_args, label="RAxML-NG model optimization")

            # Parse best model from output
            best_model_file = temp_prefix + '.raxml.bestModel'
            return self._parse_best_model(best_model_file)

    def get_tree_likelihood(self,tree_file,seq_file,opt_model=False,opt_branches=False):

        '''
            Compute log likelihood of sequnece alignment in seq_file given tree in tree_file

            Parameters:
               tree_file (str): input newick tree file
               seq_file (str): input fasta file containing seq alignment
               
            Optional keyword arguments:
                opt_model (boolean): RAxML will optimize substitution model if True
                opt_branches (boolean): RAxML will optimize branch lengths if True

            Returns:
                logL (float): log likelihood of seq data given tree
        '''

        os.makedirs(self.temp_dir, exist_ok=True)
        opt_model_arg = 'on' if opt_model else 'off'
        opt_branches_arg = 'on' if opt_branches else 'off'

        with tempfile.TemporaryDirectory(prefix="raxml-eval-", dir=self.temp_dir) as workdir:
            # Sanitize tree to fix any negative branch lengths before passing to RAxML
            sanitized_tree = self._sanitize_tree_file(tree_file, workdir=workdir)
            temp_prefix = os.path.join(workdir, 'eval')

            # Evaluate likelihood of seq data given tree in RAxML
            cmd_args = [
                self.raxml_path,
                '--evaluate',
                '--msa', seq_file,
                '--threads', str(self.threads),
                '--model', self.model,
                '--tree', sanitized_tree,
                '--prefix', temp_prefix,
                '--opt-model', opt_model_arg,
                '--opt-branches', opt_branches_arg,
                '--force', _RAXML_FORCE_FLAGS,
                '--redo',
            ]
            self._run_subprocess(cmd_args, label="RAxML-NG likelihood evaluation")

            # Parse log likelihood from raxml log file
            log_file = temp_prefix + '.raxml.log'
            logL = None
            with open(log_file, 'r') as f:
                for line in f:
                    if "Final LogLikelihood:" in line:
                        logL = float(line.split()[2])
            if logL is None:
                raise RuntimeError(f"Could not parse Final LogLikelihood from {log_file}")
            return logL
    
    @staticmethod
    def _parse_site_likelihoods_file(path, expected_trees):
        result = []
        with open(path) as handle:
            header = handle.readline().split()
            if len(header) != 2:
                raise ValueError("Unrecognized RAxML site-likelihood header")
            number_trees, number_sites = map(int, header)
            if number_trees != expected_trees:
                raise ValueError(
                    f"RAxML returned {number_trees} tree rows, expected {expected_trees}"
                )
            for line in handle:
                if not line.strip():
                    continue
                parts = line.split(maxsplit=1)
                if len(parts) != 2:
                    raise ValueError("Malformed RAxML site-likelihood row")
                values = np.fromstring(parts[1], dtype=float, sep=" ")
                if values.size != number_sites or not np.isfinite(values).all():
                    raise ValueError("RAxML returned incomplete or non-finite site likelihoods")
                result.append(values)
        if len(result) != expected_trees:
            raise ValueError(
                f"RAxML returned {len(result)} tree rows, expected {expected_trees}"
            )
        return result

    def _run_sitelh_newick_batch(self, newicks, seq_file, precision=None):
        if not newicks:
            return []
        os.makedirs(self.temp_dir, exist_ok=True)
        prec = self.precision if precision is None else int(precision)
        with tempfile.TemporaryDirectory(prefix="raxml-batch-", dir=self.temp_dir) as workdir:
            tree_path = Path(workdir) / "candidates.tre"
            tree_path.write_text("".join(newicks))
            prefix = Path(workdir) / "evaluation"
            cmd = [
                str(self.raxml_path),
                "--sitelh",
                "--msa",
                str(Path(seq_file).resolve()),
                "--threads",
                str(self.threads),
                "--model",
                str(self.model),
                "--tree",
                str(tree_path.resolve()),
                "--prefix",
                str(prefix.resolve()),
                "--opt-model",
                "off",
                "--opt-branches",
                "off",
                "--force",
                _RAXML_FORCE_FLAGS,
                "--precision",
                str(prec),
                "--redo",
            ]
            self._run_subprocess(cmd, label="RAxML-NG site likelihood evaluation")
            return self._parse_site_likelihoods_file(
                str(prefix) + ".raxml.siteLH", len(newicks)
            )

    def _iter_sanitized_newicks(self, trees_or_files, min_branch_length=1e-9, branch_scale=1.0):
        for item in trees_or_files:
            if isinstance(item, dendropy.Tree):
                yield serialize_tree_for_raxml(
                    item, min_branch_length=min_branch_length, branch_scale=branch_scale
                )
            else:
                trees = dendropy.TreeList.get(
                    path=str(item),
                    schema="newick",
                    rooting="default-rooted",
                    preserve_underscores=True,
                )
                for tree in trees:
                    yield serialize_tree_for_raxml(
                        tree, min_branch_length=min_branch_length, branch_scale=branch_scale
                    )

    def get_site_likelihoods_batch(
        self, trees_or_files, seq_file, max_batch_trees=None, precision=None, branch_scale=1.0
    ):
        """Evaluate per-site log likelihoods for many trees in batched RAxML-NG calls.

        Accepts either ``dendropy.Tree`` objects (serialized directly in memory
        without re-parsing) or Newick file paths. Falls back to calling
        ``get_site_likelihoods`` if a caller/test has monkeypatched that method.
        """
        items = list(trees_or_files)
        if not items:
            return []

        if type(self).get_site_likelihoods is not _ORIG_GET_SITE_LIKELIHOODS:
            results = []
            os.makedirs(self.temp_dir, exist_ok=True)
            with tempfile.TemporaryDirectory(prefix="raxml-fallback-", dir=self.temp_dir) as workdir:
                for idx, item in enumerate(items):
                    if isinstance(item, dendropy.Tree):
                        path = str(Path(workdir) / f"tree_{idx}.tre")
                        Path(path).write_text(serialize_tree_for_raxml(item, branch_scale=branch_scale))
                        results.append(self.get_site_likelihoods(path, seq_file))
                    else:
                        results.append(self.get_site_likelihoods(str(item), seq_file))
            return results

        chunk_size = max(1, int(max_batch_trees or self.max_batch_trees))
        results = []
        pending = []
        for newick in self._iter_sanitized_newicks(items, branch_scale=branch_scale):
            pending.append(newick)
            if len(pending) == chunk_size:
                results.extend(self._run_sitelh_newick_batch(pending, seq_file, precision=precision))
                pending = []
        if pending:
            results.extend(self._run_sitelh_newick_batch(pending, seq_file, precision=precision))
        return results

    @staticmethod
    def _topology_dedup_key(tree):
        """Canonical rooted topology key ignoring branch lengths (iterative, recursion-safe)."""
        order = []
        stack = [tree.seed_node]
        while stack:
            node = stack.pop()
            order.append(node)
            for child in node.child_node_iter():
                stack.append(child)
        node_keys = {}
        for node in reversed(order):
            if node.is_leaf():
                node_keys[node] = node.taxon.label if node.taxon is not None else (node.label or "")
            else:
                children = [node_keys[ch] for ch in node.child_node_iter()]
                if len(children) == 1:
                    node_keys[node] = children[0]
                else:
                    children.sort()
                    node_keys[node] = "(" + ",".join(children) + ")"
        return node_keys[tree.seed_node]

    def get_tree_likelihoods_batch(
        self,
        trees_or_files,
        seq_file,
        max_batch_trees=None,
        precision=None,
        branch_scale=1.0,
        opt_branches=False,
    ):
        """Evaluate total log likelihoods for many trees (fixed branches by default).

        When ``opt_branches=False``, processes trees in bounded ``--sitelh`` chunks
        and sums site likelihoods per chunk so peak memory stays low.
        When ``opt_branches=True``, deduplicates candidate topologies and evaluates
        each unique topology with single-tree ``raxml-ng --evaluate --opt-branches on``
        (avoiding RAxML-NG v2 multi-tree ``--evaluate`` bugs).
        """
        items = list(trees_or_files)
        if not items:
            return []

        if opt_branches or type(self).get_tree_likelihood is not _ORIG_GET_TREE_LIKELIHOOD:
            results = []
            topo_cache = {}
            os.makedirs(self.temp_dir, exist_ok=True)
            with tempfile.TemporaryDirectory(prefix="raxml-eval-", dir=self.temp_dir) as workdir:
                for idx, item in enumerate(items):
                    cache_key = None
                    if opt_branches:
                        if isinstance(item, dendropy.Tree):
                            cache_key = self._topology_dedup_key(item)
                        else:
                            cache_key = ("file", os.path.abspath(str(item)))
                        if cache_key in topo_cache:
                            results.append(topo_cache[cache_key])
                            continue

                    if isinstance(item, dendropy.Tree):
                        path = str(Path(workdir) / f"tree_{idx}.tre")
                        Path(path).write_text(
                            serialize_tree_for_raxml(item, branch_scale=branch_scale)
                        )
                    else:
                        path = str(item)

                    if opt_branches:
                        logL = float(
                            self.get_tree_likelihood(
                                path, seq_file, opt_model=False, opt_branches=True
                            )
                        )
                        topo_cache[cache_key] = logL
                    else:
                        logL = float(self.get_tree_likelihood(path, seq_file))
                    results.append(logL)
            return results

        chunk_size = max(1, int(max_batch_trees or self.max_batch_trees))
        totals = []
        for start in range(0, len(items), chunk_size):
            batch_sites = self.get_site_likelihoods_batch(
                items[start:start + chunk_size],
                seq_file,
                max_batch_trees=chunk_size,
                precision=precision,
                branch_scale=branch_scale,
            )
            totals.extend(float(np.sum(arr)) for arr in batch_sites)
        return totals

    def get_site_likelihoods(self,tree_file,seq_file):

        """
            Compute per site log likelihoods of seq data given tree using raxml
            This allows site likes to be computed without optimization of model params or branch lengths

            Parameters:
               tree_file (str or dendropy.Tree): input newick tree file or DendroPy tree
               seq_file (str): input fasta file containing seq alignment

            Returns:
                site_likes (numpy.array): site-specific log likelihood of seq data given tree

        """

        if isinstance(tree_file, dendropy.Tree):
            newicks = [serialize_tree_for_raxml(tree_file)]
        else:
            newicks = list(self._iter_sanitized_newicks([tree_file]))
            if len(newicks) != 1:
                raise ValueError(f"Expected 1 tree in {tree_file}, found {len(newicks)}")

        return self._run_sitelh_newick_batch(newicks, seq_file)[0]
       
    
    def _parse_best_model(self,best_model_file):

        """
            Parse model from *.raxml.bestModel output
        """

        with open(best_model_file, 'r') as f:
            line = f.readline()
        model = line.split(',')[0]

        return model

    def _sanitize_tree_file(self, tree_file, min_branch_length=1e-9, workdir=None):
        """
            Sanitize tree file to fix negative or zero branch lengths.
            RAxML-NG will fail if the tree contains negative branch lengths.

            Parameters:
                tree_file (str): input newick tree file
                min_branch_length (float): minimum allowed branch length
                workdir (str, optional): caller-managed temp directory for sanitized output

            Returns:
                tree_file (str): path to sanitized tree file (may be same or new temp file)
        """
        try:
            tree = dendropy.Tree.get(path=str(tree_file), schema="newick", rooting="default-rooted",
                                    preserve_underscores=True)

            needs_fix = False
            for edge in tree.postorder_edge_iter():
                if edge.length is not None and edge.length < min_branch_length:
                    needs_fix = True
                    break

            has_unifurcation = any(
                len(node.child_nodes()) == 1 for node in tree.postorder_internal_node_iter()
            )
            has_multifurcation = any(
                len(node.child_nodes()) > 2 for node in tree.postorder_internal_node_iter()
            )
            # RAxML's Newick parser treats quotes around underscore labels as
            # literal characters. Serialize exact labels without those quotes.
            needs_label_serialization = any('_' in node.taxon.label for node in tree.leaf_node_iter())
            if needs_fix or has_unifurcation or has_multifurcation or needs_label_serialization:
                logging.debug(f"Sanitizing RAxML tree serialization in {tree_file}")
                sanitized_newick = serialize_tree_for_raxml(
                    tree, min_branch_length=min_branch_length
                )

                # Write sanitized tree to an isolated temp file
                if workdir is not None:
                    sanitized_file = os.path.join(workdir, 'sanitized.tre')
                else:
                    os.makedirs(self.temp_dir, exist_ok=True)
                    fd, sanitized_file = tempfile.mkstemp(
                        prefix='raxml-sanitized-', suffix='.tre', dir=self.temp_dir
                    )
                    os.close(fd)
                with open(sanitized_file, 'w') as fh:
                    fh.write(sanitized_newick)
                return sanitized_file

        except Exception as e:
            logging.warning(f"Could not sanitize tree file {tree_file}: {e}")

        return tree_file

    def get_raxml_tree(self, seq_file, tree_file, dirty=True, parse_model=True, root=True, outgroup_taxon=None):

        """
            Reconstruct an ML tree from an input alignment using RAxML-NG.

            Parameters:
               seq_file (str): Input alignment file
               tree_file (str): Output newick tree file

            Optional keyword arguments:
               dirty (boolean): Perform quick and dirty tree search from a single starting tree?
               parse_model (boolean): Parse best model from tree reconstruction output and set as current model
               root (boolean): Root unrooted ML tree before writing to output file?
               outgroup_taxon: taxon label used for rooting if provided

            Returns:
               None (writes ML tree to tree_file)
        """

        os.makedirs(self.temp_dir, exist_ok=True)

        with tempfile.TemporaryDirectory(prefix="raxml-search-", dir=self.temp_dir) as workdir:
            temp_prefix = os.path.join(workdir, 'search')

            cmd_args = [self.raxml_path]
            if dirty:
                cmd_args.append('--search1')
            cmd_args.extend([
                '--msa', seq_file,
                '--model', 'GTR+G',
                '--prefix', temp_prefix,
                '--threads', str(self.threads),
                '--seed', str(self.seed),
                '--force', _RAXML_FORCE_FLAGS,
                '--redo',
            ])
            self._run_subprocess(cmd_args, label="RAxML-NG tree search")

            if parse_model:
                best_model_file = temp_prefix + '.raxml.bestModel'
                self.model = self._parse_best_model(best_model_file)

            best_tree_file = temp_prefix + '.raxml.bestTree'
            out_parent = os.path.dirname(str(tree_file))
            if out_parent:
                os.makedirs(out_parent, exist_ok=True)
            shutil.move(best_tree_file, str(tree_file))

        if root:
            taxa = dendropy.TaxonNamespace()
            with open(tree_file, 'r') as fh:
                tree = dendropy.Tree.get(
                    file=fh,
                    schema="newick",
                    taxon_namespace=taxa,
                    preserve_underscores=True,
                )
            if outgroup_taxon:
                outgroup_node = tree.find_node_with_taxon_label(outgroup_taxon)
                if outgroup_node is None:
                    raise ValueError(f"Outgroup taxon '{outgroup_taxon}' not found in {tree_file}")
                new_root_node = outgroup_node.parent_node
                tree.reroot_at_node(new_root_node, collapse_unrooted_basal_bifurcation=False)
                tree.prune_taxa_with_labels([outgroup_taxon])
            else:
                reroot_at_midpoint_preserving_taxa(tree)
            tree.write(
                path=str(tree_file),
                schema='newick',
                suppress_annotations=True,
                suppress_rooting=True,
                unquoted_underscores=True,
            )

    def get_dated_raxml_tree(self,seq_file,tree_file,tip_date_file,rate_file,dirty=True,parse_model=True,root=True,outgroup_taxon=None):
        
        """
            Reconstruct ML phylogeny from input alignment file and date tree using LSD
            If root is True, tree is rooted on midpoint unless outgroup_taxon is specified
            Substition model is assumed to be GTR+G for tree reconstruction
            
            Parameters:     
               seq_file (str): Input alignment file
               tree_file (str): Output newick tree file
               tip_date_file (str): Input file with tip sampling dates/times
               rate_file (str): Input file with molecular clock rate (subst per site per unit time)             
               
            Optional keyword arguements:  
               dirty (boolean): Perform quick and dirty tree search from a single starting tree?
               parse_model (boolean): Parse best model from tree reconstruction output and set as current model
               root (boolean): Root unrooted ML tree before writing to output file?
               outgroup_taxon: taxon name label for taxa to root tree on
            
            Returns:     
               None (writes dated ML tree to tree_file)
        """  
        
        # Reconstruct and root ML tree via get_raxml_tree
        self.get_raxml_tree(
            seq_file,
            tree_file,
            dirty=dirty,
            parse_model=parse_model,
            root=root,
            outgroup_taxon=outgroup_taxon,
        )

        # Run least-squares dating in LSD inside an isolated temp directory
        os.makedirs(self.temp_dir, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="lsd-", dir=self.temp_dir) as workdir:
            temp_lsd_prefix = os.path.join(workdir, 'lsd')
            cmd_args = [
                self.lsd_path,
                '-i', tree_file,
                '-d', tip_date_file,
                '-c',  # constrain internal node times by tip times
                '-w', rate_file,
                '-o', temp_lsd_prefix,
            ]
            self._run_subprocess(cmd_args, label="LSD")

            # Move dated ML tree to output tree_file
            # This may be in a newick or nexus file depending on the LSD version
            dated_newick_file = temp_lsd_prefix + '.date.newick'
            dated_nexus_file = temp_lsd_prefix + '.date.nexus'
            if os.path.isfile(dated_newick_file):
                shutil.move(dated_newick_file, str(tree_file))
            elif os.path.isfile(dated_nexus_file):
                tree_str = None
                with open(dated_nexus_file, 'r') as f:
                    for line in f:
                        if "tree 1 =" in line:
                            tree_str = line.split()[3]
                if tree_str is None:
                    raise RuntimeError(
                        f"Could not extract dated tree from LSD nexus output {dated_nexus_file}"
                    )
                tree_str = re.sub(r"\[.*?\]", "", tree_str)  # remove metadata in brackets
                with open(tree_file, "w") as nwk:
                    nwk.write(tree_str + '\n')
            else:
                raise RuntimeError(
                    f"Cannot find dated newick ({dated_newick_file}) or nexus ({dated_nexus_file}) file from LSD"
                )


_ORIG_GET_SITE_LIKELIHOODS = RAxMLRunner.get_site_likelihoods
_ORIG_GET_TREE_LIKELIHOOD = RAxMLRunner.get_tree_likelihood


if __name__ == '__main__':
    
    raxml = RAxMLRunner(raxml_path='raxml-ng',temp_dir='./')
    
    # Test tree reconstruction using raxml-ng
    seq_file = 'temp_seqs.fasta'
    tree_file = 'temp_ML.tre'
    tip_date_file = 'dates-lsd.txt'
    rate_file = 'rate.txt'
    raxml.get_dated_raxml_tree(seq_file,tree_file,tip_date_file,rate_file)
    
    # Test tree likelihood calculation
    tree_file = 'temp_ML.tre'
    seq_file = 'temp_seqs.fasta'
    L = raxml.get_tree_likelihood(tree_file,seq_file)
    print("Log likelihood: " + f'{L:.2f}')
    
    # Test site-specific likelihoods"
    site_L = raxml.get_site_likelihoods(tree_file,seq_file)
    print("Site-specific log likelihoods: ") 
    #print(site_L)
    
    
