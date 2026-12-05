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
import sys
import os
import re
import tempfile
from pathlib import Path
import dendropy
import logging
from Espalier.RAxMLConfig import resolve_raxml_path
from Espalier.TreeTime import reroot_at_midpoint_preserving_taxa


def serialize_tree_for_raxml(tree, min_branch_length=1e-9, branch_scale=1.0):
    """Serialize a DendroPy tree to RAxML-safe Newick without mutating it.

    Optionally scales branch lengths by ``branch_scale`` (used for dated trees so
    RAxML-NG evaluates them in substitutions/site rather than raw years/generations),
    suppresses any singleton internal nodes on a lightweight clone if present,
    clamps negative/sub-threshold edges, and writes unquoted underscores.
    """
    scale = float(branch_scale)
    has_unifurcation = any(
        len(node.child_nodes()) == 1 for node in tree.postorder_internal_node_iter()
    )
    target = tree.clone(depth=2) if has_unifurcation else tree
    if has_unifurcation:
        target.suppress_unifurcations(update_bipartitions=False)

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
        if not has_unifurcation:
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


    def get_best_model(self,tree_file,seq_file,opt_branches=True):

        '''
            Get best fitting substitution model for sequnece alignment in seq_file given tree in tree_file
            by optimizing model.

            Parameters:
               tree_file (str): input newick tree file
               seq_file (str): input fasta file containing seq alignment
               
            Optional keyword arguments:
                opt_branches (boolean): RAxML will optimize branch lengths if True

            Returns:
                model (str): best fitting model in RAxML string format
        '''

        os.makedirs(self.temp_dir, exist_ok=True)
        temp_prefix = os.path.join(self.temp_dir, 'temp')

        # Sanitize tree to fix any negative branch lengths before passing to RAxML
        tree_file = self._sanitize_tree_file(tree_file)

        if opt_branches:
            opt_branches = 'on'
        else:
            opt_branches = 'off'

        # Evaluatae likelihood of seq data given tree in RAxML
        cmd_args = [self.raxml_path,
                    '--evaluate --msa', seq_file,
                    '--threads', str(self.threads),
                    '--model', 'GTR', #self.model,
                    '--tree', tree_file,
                    '--prefix', temp_prefix,
                    '--opt-model', 'on',
                    '--opt-branches', opt_branches, 
                    '--redo']
        cmd = ' '.join(cmd_args)

        try:
            output = subprocess.check_output(cmd, shell=True,stderr=subprocess.STDOUT)
            #sys.stdout.write(output)
        except subprocess.CalledProcessError as exc:
            logging.error(exc.output)
            logging.error('Execution of "%s" failed!\n' % cmd)
            sys.exit(1)
        
        # Parse best model from output
        best_model_file = temp_prefix + '.raxml.bestModel'
        model = self._parse_best_model(best_model_file)
        
        # Clean up
        try:
            os.remove(temp_prefix + '.raxml.bestModel')
            os.remove(temp_prefix + '.raxml.bestTree')
            os.remove(temp_prefix + '.raxml.bestTreeCollapsed')
            os.remove(temp_prefix + '.raxml.log')
            os.remove(temp_prefix + '.raxml.rba')
            os.remove(temp_prefix + '.raxml.siteLH')
            os.remove(temp_prefix + '.raxml.startTree')
        except OSError:
            pass
        
        return model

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

        logL = 0

        os.makedirs(self.temp_dir, exist_ok=True)
        temp_prefix = os.path.join(self.temp_dir, 'temp')

        # Sanitize tree to fix any negative branch lengths before passing to RAxML
        tree_file = self._sanitize_tree_file(tree_file)

        if opt_model:
            opt_model = 'on'
        else:
            opt_model = 'off'

        if opt_branches:
            opt_branches = 'on'
        else:
            opt_branches = 'off'

        # Evaluatae likelihood of seq data given tree in RAxML
        cmd_args = [self.raxml_path,
                    '--evaluate --msa', seq_file,
                    '--threads', str(self.threads),
                    '--model', self.model,
                    '--tree', tree_file,
                    '--prefix', temp_prefix,
                    '--opt-model', opt_model,
                    '--opt-branches', opt_branches, 
                    '--redo']
        cmd = ' '.join(cmd_args)

        try:
            output = subprocess.check_output(cmd, shell=True,stderr=subprocess.STDOUT)
            #sys.stdout.write(output)
        except subprocess.CalledProcessError as exc:
            logging.error(exc.output)
            logging.error('Execution of "%s" failed!\n' % cmd)
            sys.exit(1)
        
        # Parse log likelihood from raxml log file
        with open(temp_prefix + '.raxml.log') as f:
            for line in f:
                if "Final LogLikelihood:" in line:
                    logL = float(line.split()[2])
        
        # Clean up
        try:
            os.remove(temp_prefix + '.raxml.bestModel')
            os.remove(temp_prefix + '.raxml.bestTree')
            os.remove(temp_prefix + '.raxml.bestTreeCollapsed')
            os.remove(temp_prefix + '.raxml.log')
            os.remove(temp_prefix + '.raxml.rba')
            os.remove(temp_prefix + '.raxml.siteLH')
            os.remove(temp_prefix + '.raxml.startTree')
        except OSError:
            pass
        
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
                "msa_allgaps",
                "--precision",
                str(prec),
                "--redo",
            ]
            try:
                subprocess.run(
                    cmd,
                    check=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                )
            except subprocess.CalledProcessError as exc:
                logging.error(exc.stdout)
                logging.error('Execution of "%s" failed!\n', " ".join(cmd))
                raise RuntimeError(f"RAxML-NG site likelihood evaluation failed: {exc.stdout}") from exc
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

    def get_tree_likelihoods_batch(
        self, trees_or_files, seq_file, max_batch_trees=None, precision=None, branch_scale=1.0
    ):
        """Evaluate total log likelihoods for many trees using fixed model/branches.

        Processes trees in bounded chunks and sums site likelihoods per chunk so
        peak memory stays low even on long alignments.
        """
        items = list(trees_or_files)
        if not items:
            return []

        if type(self).get_tree_likelihood is not _ORIG_GET_TREE_LIKELIHOOD:
            results = []
            os.makedirs(self.temp_dir, exist_ok=True)
            with tempfile.TemporaryDirectory(prefix="raxml-eval-", dir=self.temp_dir) as workdir:
                for idx, item in enumerate(items):
                    if isinstance(item, dendropy.Tree):
                        path = str(Path(workdir) / f"tree_{idx}.tre")
                        Path(path).write_text(serialize_tree_for_raxml(item, branch_scale=branch_scale))
                        results.append(float(self.get_tree_likelihood(path, seq_file)))
                    else:
                        results.append(float(self.get_tree_likelihood(str(item), seq_file)))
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

        f = open(best_model_file)
        line = f.readline()
        f.close()
        model = line.split(',')[0]

        return model

    def _sanitize_tree_file(self, tree_file, min_branch_length=1e-9):
        """
            Sanitize tree file to fix negative or zero branch lengths.
            RAxML-NG will fail if the tree contains negative branch lengths.

            Parameters:
                tree_file (str): input newick tree file
                min_branch_length (float): minimum allowed branch length

            Returns:
                tree_file (str): path to sanitized tree file (may be same or new temp file)
        """
        try:
            tree = dendropy.Tree.get(path=tree_file, schema="newick", rooting="default-rooted",
                                    preserve_underscores=True)

            needs_fix = False
            for edge in tree.postorder_edge_iter():
                if edge.length is not None and edge.length < min_branch_length:
                    needs_fix = True
                    break

            # RAxML's Newick parser treats quotes around underscore labels as
            # literal characters. Serialize exact labels without those quotes.
            needs_label_serialization = any('_' in node.taxon.label for node in tree.leaf_node_iter())
            if needs_fix or needs_label_serialization:
                logging.debug(f"Sanitizing RAxML tree serialization in {tree_file}")
                for edge in tree.postorder_edge_iter():
                    if edge.length is not None and edge.length < min_branch_length:
                        edge.length = min_branch_length

                # Write sanitized tree to a temp file
                os.makedirs(self.temp_dir, exist_ok=True)
                sanitized_file = os.path.join(self.temp_dir, 'temp_sanitized.tre')
                tree.write(path=sanitized_file, schema='newick',
                          suppress_annotations=True, suppress_rooting=True, unquoted_underscores=True)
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
        temp_prefix = os.path.join(self.temp_dir, 'temp')

        search_mode = ''
        if dirty:
            search_mode = '--search1'

        cmd_args = [self.raxml_path]
        if search_mode:
            cmd_args.append(search_mode)
        cmd_args.extend([
            '--msa', seq_file,
            '--model', 'GTR+G',
            '--prefix', temp_prefix,
            '--threads', str(self.threads),
            '--seed', str(self.seed),
            '--redo',
        ])
        cmd = ' '.join(cmd_args)

        try:
            output = subprocess.check_output(cmd, shell=True, stderr=subprocess.STDOUT)
        except subprocess.CalledProcessError as exc:
            logging.error(exc.output)
            logging.error('Execution of "%s" failed!\n' % cmd)
            sys.exit(1)

        if parse_model:
            best_model_file = temp_prefix + '.raxml.bestModel'
            self.model = self._parse_best_model(best_model_file)

        try:
            os.rename(temp_prefix + '.raxml.bestTree', tree_file)
        except OSError:
            pass

        if root:
            taxa = dendropy.TaxonNamespace()
            tree = dendropy.Tree.get(
                file=open(tree_file, 'r'),
                schema="newick",
                taxon_namespace=taxa,
                preserve_underscores=True,
            )
            if outgroup_taxon:
                outgroup_node = tree.find_node_with_taxon_label(outgroup_taxon)
                new_root_node = outgroup_node.parent_node
                tree.reroot_at_node(new_root_node, collapse_unrooted_basal_bifurcation=False)
                tree.prune_taxa_with_labels([outgroup_taxon])
            else:
                reroot_at_midpoint_preserving_taxa(tree)
            tree.write(path=tree_file, schema='newick', suppress_annotations=True, suppress_rooting=True)

        try:
            os.remove(temp_prefix + '.raxml.rba')
            os.remove(temp_prefix + '.raxml.startTree')
            os.remove(temp_prefix + '.raxml.bestModel')
            os.remove(temp_prefix + '.raxml.log')
            os.remove(temp_prefix + '.raxml.bestTreeCollapsed')
        except OSError:
            pass
    
    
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
        
        os.makedirs(self.temp_dir, exist_ok=True)
        temp_prefix = os.path.join(self.temp_dir, 'temp')
        
        # Set tree search mode
        search_mode = ''
        if dirty:
            search_mode = '--search1' 
        
        # Reconstruct ML tree in RAxML
        cmd_args = [self.raxml_path,
            search_mode,
            '--msa', seq_file,
            '--model', 'GTR+G',
            '--prefix', temp_prefix,
            '--threads', str(self.threads),
            '--seed', str(self.seed),
            '--redo']
        cmd = ' '.join(cmd_args)
        
        try:
            output = subprocess.check_output(cmd, shell=True,stderr=subprocess.STDOUT)
            #sys.stdout.write(output)
        except subprocess.CalledProcessError as exc:
            logging.error(exc.output)
            logging.error('Execution of "%s" failed!\n' % cmd)
            sys.exit(1)
        
        
        # Parse best model from RAxML output
        if parse_model:
            best_model_file = temp_prefix + '.raxml.bestModel'
            self.model = self._parse_best_model(best_model_file)
        
        # Rename best ML tree as output tree_file
        try:
            os.rename(temp_prefix + '.raxml.bestTree', tree_file)
        except OSError:
            pass
        
        # Root ML tree using midpoint or, if specified, an outgroup
        if root:
            taxa = dendropy.TaxonNamespace()
            with open(tree_file, 'r') as fh:
                tree = dendropy.Tree.get(file=fh, schema="newick", taxon_namespace=taxa, preserve_underscores=True)
            if outgroup_taxon:
                outgroup_node = tree.find_node_with_taxon_label(outgroup_taxon)
                new_root_node = outgroup_node.parent_node
                tree.reroot_at_node(new_root_node,collapse_unrooted_basal_bifurcation=False)
                tree.prune_taxa_with_labels([outgroup_taxon])
            else:
                reroot_at_midpoint_preserving_taxa(tree)
            tree.write(path=tree_file,schema='newick',suppress_annotations=True,suppress_rooting=True)  
        
        # Run least-squares dating in LSD to get a time-calibrated ML tree
        temp_lsd_prefix = os.path.join(self.temp_dir, 'temp.lsd')
        #cmd = lsd_path + ' -i ' + tree_file + ' -d ' + tip_date_file + ' -c -w ' + rate_file + ' -o ' + temp_lsd_prefix
        cmd_args = [self.lsd_path,
            '-i', tree_file,
            '-d', tip_date_file,
            '-c', # constrain internal node times by tip times
            '-w', rate_file,
            '-o', temp_lsd_prefix]
        cmd = ' '.join(cmd_args)
        try:
            output = subprocess.check_output(cmd, shell=True,stderr=subprocess.STDOUT)
            #sys.stdout.write(output)
        except subprocess.CalledProcessError as exc:
            logging.error(exc.output)
            logging.error('Execution of "%s" failed!\n' % cmd)
            sys.exit(1)
        
        # Rename dated ML tree as output tree_file
        # This may be in a newick or nexus file depending on the LSD version
        dated_newick_file = temp_lsd_prefix + '.date.newick'
        if os.path.isfile(dated_newick_file):
            os.rename(dated_newick_file, tree_file)
        else:
            dated_nexus_file = temp_lsd_prefix + '.date.nexus'
            if os.path.isfile(dated_nexus_file): # extract from nexus
                f = open(dated_nexus_file)
                line = f.readline()
                while line:
                    if "tree 1 =" in line:
                        tree = line.split()[3]
                    line = f.readline()
                tree = re.sub(r"\[.*?\]", "", tree) # remove metadata in brackets
                f.close()
                nwk=open(tree_file,"w")
                nwk.write(tree + '\n')
                nwk.close()
            else:
                logging.error("ERROR: Cannot find dated newick or nexus file from LSD!!")
        
        # Clean up
        try:
            #os.remove(temp_dir + 'temp.raxml.reduced.phy')
            os.remove(temp_prefix + '.raxml.rba')
            os.remove(temp_prefix + '.raxml.startTree')
            os.remove(temp_prefix + '.raxml.bestModel')
            os.remove(temp_prefix + '.raxml.log')
            os.remove(temp_lsd_prefix  + '.newick')
            os.remove(temp_lsd_prefix  + '.nexus')
            os.remove(temp_lsd_prefix)
            os.remove(temp_prefix + '.raxml.bestTreeCollapsed')
        except OSError as e:  ## if failed, report it back to the user ##
            print ("Error: %s - %s." % (e.filename, e.strerror))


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
    
    
