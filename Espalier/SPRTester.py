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

import logging
import os
import tempfile

import pandas as pd
from scipy.stats import chi2

from Espalier import TreeOps
from Espalier.Reconciler import attach_subtree, find_attachment_edge
from Espalier.TreeTime import (
    TREE_UNITS_DATED,
    TREE_UNITS_SUBSTITUTIONS,
    calc_consistent_node_ages,
    normalize_tree_units,
)


class SPRTester(object):

    """
        A callable class used to run likelihood ratio test to identify
        statistically well supported recombination/reassortment events
        from the SPR events identified in a MAF
    """

    def __init__(self, raxml, lower_bound_ratio=0.1, **kwargs):

        '''
            Parameters:
                raxml (RAxML): instance of RAxML runner used to compute seq likelihoods
                lower_bound_ratio (float): lower bound ratio used by branch-and-bound algorithm

            Optional keyword arguments:
                temp_dir (str): directory to store temp output
                tree_units (str): 'substitutions'/'divergence' or 'dated'/'time'/'generations'
        '''

        self.raxml = raxml
        self.lower_bound_ratio = lower_bound_ratio
        self.temp_dir = kwargs.get('temp_dir', './')
        self.tree_units = normalize_tree_units(kwargs.get('tree_units', TREE_UNITS_SUBSTITUTIONS))

    def __call__(self, ref_tree, ref_seq_file, alt_tree, alt_seq_file, maf, tree_units=None):

        """
            Run likelihood ratio test to identify statistically well supported recombination/reassortment events
            from the SPR events identified in a MAF

            Parameters:
               ref_tree (dendropy.Tree): input ref tree (T1)
               ref_seq_file (str): fasta sequence file containing alignment for ref tree (T1)
               alt_tree (dendropy.Tree): input alt tree (T2)
               alt_seq_file (str): fasta sequence file containing alignment for alt tree (T2)
               maf (dendropy.TreeList): maximum agreement forest between ref and alt

            Optional keyword arguments:
               tree_units (str): optional override for tree branch length units

            Returns:
               results_df (pandas.DataFrame): Dataframe with test results
        """

        active_tree_units = (
            self.tree_units if tree_units is None else normalize_tree_units(tree_units)
        )

        # Precompute consistent node ages on guide trees (preserving dated tip ages when dated).
        calc_consistent_node_ages(ref_tree, tree_units=active_tree_units)
        calc_consistent_node_ages(alt_tree, tree_units=active_tree_units)
        if active_tree_units == TREE_UNITS_DATED:
            ref_tip_ages = {
                lf.taxon.label: float(getattr(lf, "_tip_age", lf.age))
                for lf in ref_tree.leaf_node_iter()
                if lf.taxon is not None
            }
            for subtree in maf:
                for lf in subtree.leaf_node_iter():
                    if lf.taxon is not None and lf.taxon.label in ref_tip_ages:
                        lf._tip_age = ref_tip_ages[lf.taxon.label]

        os.makedirs(self.temp_dir, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="spr-lrt-", dir=self.temp_dir) as workdir:
            # Write T1/ref tree file
            T1_file = os.path.join(workdir, 'temp_T1.tre')
            ref_tree.write(
                path=T1_file,
                schema='newick',
                suppress_annotations=True,
                suppress_rooting=True,
                unquoted_underscores=True,
            )

            # Write T2/alt tree file
            T2_file = os.path.join(workdir, 'temp_T2.tre')
            alt_tree.write(
                path=T2_file,
                schema='newick',
                suppress_annotations=True,
                suppress_rooting=True,
                unquoted_underscores=True,
            )

            # Precompute likelihoods for L_S1_T1 and L_S2_T2
            L_S1_T1 = self.raxml.get_tree_likelihood(
                T1_file, ref_seq_file, opt_model=True, opt_branches=True
            )
            L_S2_T2 = self.raxml.get_tree_likelihood(
                T2_file, alt_seq_file, opt_model=True, opt_branches=True
            )

            # Reverse order MAF subtrees so we start with final connected component
            maf_ordered = list(reversed(maf))
            subtree_count = len(maf_ordered)

            # Init lists for storing results
            subtree_idx_list = []
            subtree_list = []
            logL_no_spr_list = []
            logL_spr_list = []
            logL_ratio_list = []
            lambda_list = []
            p_value_list = []

            # Outer loop over all subtrees V in MAF
            for V_idx in range(1, subtree_count):

                logging.info("Processing next SPR in MAF : %s", str(V_idx))

                V = maf_ordered[V_idx]
                subtree_str = V.as_string(
                    schema='newick', suppress_rooting=True, suppress_edge_lengths=True
                )
                logging.debug("Testing MAF subtree %s: %s", V_idx, subtree_str.strip())

                # Create trees for alt and ref onto which we'll regraft V
                R_ref = TreeOps.clone_tree(maf_ordered[0])
                R_alt = TreeOps.clone_tree(maf_ordered[0])

                # Regraft all subtrees U in MAF onto R_ref and R_alt
                for U_idx in range(1, subtree_count):

                    U = maf_ordered[U_idx]

                    if U_idx == V_idx:
                        # Find alternative attachment edges: R_ref uses alt_tree, R_alt uses ref_tree
                        logging.debug("Finding attachment edges")
                        attachment_edge_ref = find_attachment_edge(R_ref, alt_tree, U)
                        attachment_edge_alt = find_attachment_edge(R_alt, ref_tree, U)

                        logging.debug("Attaching subtrees")
                        U_clone = TreeOps.clone_tree(U)
                        R_ref = attach_subtree(
                            R_ref,
                            U_clone,
                            alt_tree,
                            attachment_edge_ref,
                            midpoint=False,
                            tree_units=active_tree_units,
                        )
                        U_clone = TreeOps.clone_tree(U)
                        R_alt = attach_subtree(
                            R_alt,
                            U_clone,
                            ref_tree,
                            attachment_edge_alt,
                            midpoint=False,
                            tree_units=active_tree_units,
                        )
                    else:
                        # Find attachment edges in R_ref and R_alt for U
                        logging.debug("Finding attachment edges")
                        attachment_edge_ref = find_attachment_edge(R_ref, ref_tree, U)
                        attachment_edge_alt = find_attachment_edge(R_alt, alt_tree, U)

                        # Attach subtree U to R_ref and R_alt along its native guide tree
                        logging.debug("Attaching subtrees")
                        U_clone = TreeOps.clone_tree(U)
                        R_ref = attach_subtree(
                            R_ref,
                            U_clone,
                            ref_tree,
                            attachment_edge_ref,
                            midpoint=False,
                            tree_units=active_tree_units,
                        )
                        U_clone = TreeOps.clone_tree(U)
                        R_alt = attach_subtree(
                            R_alt,
                            U_clone,
                            alt_tree,
                            attachment_edge_alt,
                            midpoint=False,
                            tree_units=active_tree_units,
                        )

                """
                    Perform likelihood ratio test for SPR with subtree V
                    Test is performed with four trees:
                        T1: Original ref/T1 tree
                        T1*: Tree T1 w/ V regrafted onto parent in T2 (R_ref)
                        T2: Original alt/T2 tree
                        T2*: Tree T2 w/ V regrafted onto parent in T1 (R_alt)
                    And two alignment files:
                        ref_seq_file = seq file for S1 region
                        alt_seq_file = seq file for S2 region
                """

                # Write T1* tree file
                T1_star_file = os.path.join(workdir, f'temp_T1_star_{V_idx}.tre')
                R_ref.write(
                    path=T1_star_file,
                    schema='newick',
                    suppress_annotations=True,
                    suppress_rooting=True,
                    unquoted_underscores=True,
                )

                # Write T2* tree file
                T2_star_file = os.path.join(workdir, f'temp_T2_star_{V_idx}.tre')
                R_alt.write(
                    path=T2_star_file,
                    schema='newick',
                    suppress_annotations=True,
                    suppress_rooting=True,
                    unquoted_underscores=True,
                )

                # Compute likelihoods
                L_S1_T1_star = self.raxml.get_tree_likelihood(
                    T1_star_file, ref_seq_file, opt_model=True, opt_branches=True
                )
                L_S2_T2_star = self.raxml.get_tree_likelihood(
                    T2_star_file, alt_seq_file, opt_model=True, opt_branches=True
                )

                # Compute likelihood ratio
                logL_no_spr = (
                    L_S1_T1 + L_S2_T2_star + L_S1_T1_star + L_S2_T2
                ) / 2  # average of the two simpler models w/ no SPR move
                logL_spr = L_S1_T1 + L_S2_T2  # more complex model with SPR move
                logL_ratio = logL_no_spr - logL_spr

                logging.info("ln(L) no SPR = %s", str(logL_no_spr))
                logging.info("ln(L) SPR = %s", str(logL_spr))
                logging.info("LRT = %s", str(logL_ratio))

                # Test for significance -- reject no SPR model if p_value < alpha
                lambda_lr = -2 * logL_ratio  # likelihood ratio test statistic
                k = 1  # degrees of freedom i.e. difference in free params between models
                p_value = chi2.sf(lambda_lr, k)  # the survival function: 1 - CDF
                logging.info("p-value = %s", str(p_value))

                # Append results to lists
                subtree_idx_list.append(V_idx)
                subtree_list.append(subtree_str)
                logL_no_spr_list.append(logL_no_spr)
                logL_spr_list.append(logL_spr)
                logL_ratio_list.append(logL_ratio)
                lambda_list.append(lambda_lr)
                p_value_list.append(p_value)

        # Pack results into dataframe
        data_dict = {
            'Subtree_index': subtree_idx_list,
            'Subtree': subtree_list,
            'logL_no_SPR': logL_no_spr_list,
            'logL_SPR': logL_spr_list,
            'logL_ratio': logL_ratio_list,
            'lambda': lambda_list,
            'p_value': p_value_list,
        }
        results_df = pd.DataFrame(data_dict)

        return results_df
