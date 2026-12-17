#!/usr/bin/env python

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

from Espalier.MAF import get_maf_4cut
from Espalier.MAF import plot_maf
from Espalier.Reconciler import Reconciler
from Espalier.RAxML import RAxMLRunner
import click
import dendropy
import datetime
import os
import shutil
import tempfile

CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])


def _read_tree_pair(tree1_path, tree2_path):
    taxa = dendropy.TaxonNamespace()
    with open(tree1_path, 'r') as fh1:
        tree1 = dendropy.Tree.get(
            file=fh1,
            schema="newick",
            rooting="default-rooted",
            taxon_namespace=taxa,
            preserve_underscores=True,
        )
    with open(tree2_path, 'r') as fh2:
        tree2 = dendropy.Tree.get(
            file=fh2,
            schema="newick",
            rooting="default-rooted",
            taxon_namespace=taxa,
            preserve_underscores=True,
        )
    return tree1, tree2


@click.group(context_settings=CONTEXT_SETTINGS)
def main():
    pass


@main.command()
@click.argument('tree1', type=click.Path(exists=True))
@click.argument('tree2', type=click.Path(exists=True))
@click.argument('file_out', type=click.File('w'), default='-', required=False)
@click.option('--plot', is_flag=True, help='Plots subtrees in MAF')
def maf(tree1, tree2, file_out, plot):

    """
        Compute maximum agreement forest (MAF) between two discordant trees. Tree files should be in Newick format and rooted.

        Arguments:
               tree1 (str): Newick tree file for tree1
               tree2 (str): Newick tree file for tree2
               file_out (str): Output file to write subtrees in MAF. Default '-' writes to stdout.
    """

    # Read in trees
    tree1_obj, tree2_obj = _read_tree_pair(tree1, tree2)

    # Compute MAF
    click.echo('Computing MAF...')
    forest = get_maf_4cut(tree1_obj, tree2_obj)
    click.echo('MAF contains ' + str(len(forest)) + ' subtrees:')

    # Write subtrees to file_out
    for tr in forest:
        click.echo(
            tr.as_string(
                schema="newick",
                suppress_annotations=True,
                suppress_rooting=True,
                unquoted_underscores=True,
            ),
            file=file_out,
        )

    if plot:
        plot_maf(forest)


@main.command()
@click.argument('tree1', type=click.Path(exists=True))
@click.argument('tree2', type=click.Path(exists=True))
def spr(tree1, tree2):

    """
        Compute subtree-prune-and-regraft distance between two trees through their maximum agreement forest.
        Tree files should be in Newick format and rooted.

        Arguments:
               tree1 (str): Newick tree file for tree1
               tree2 (str): Newick tree file for tree2
    """

    # Read in trees
    tree1_obj, tree2_obj = _read_tree_pair(tree1, tree2)

    # Compute SPR distance from MAF
    click.echo('Computing SPR distance...')
    forest = get_maf_4cut(tree1_obj, tree2_obj)
    d_spr = len(forest) - 1
    click.echo("SPR distance = " + str(d_spr))


@main.command()
@click.argument('tree1', type=click.Path(exists=True))
@click.argument('tree2', type=click.Path(exists=True))
@click.argument('seq_file', type=click.Path(exists=True))
@click.argument('file_out', type=click.File('w'), default='-', required=False)
@click.option('--lbr', default=0.1, help='Lower bound ratio for iterative regrafting')
@click.option('--best', is_flag=True, help='Only return reconciled tree with highest likelihood')
@click.option(
    '--temp_dir',
    '--temp-dir',
    'temp_dir',
    default=None,
    help='Directory to store temp output (created and cleaned up automatically when omitted)',
)
@click.option('--raxml_path', '--raxml-path', 'raxml_path', default='raxml-ng', help='Path to RAxML-NG executable')
@click.option('--lsd_path', '--lsd-path', 'lsd_path', default='lsd', help='Path to LSD executable')
@click.option(
    '--tree_units',
    '--tree-units',
    'tree_units',
    default='substitutions',
    type=click.Choice(['substitutions', 'dated', 'divergence', 'time', 'generations']),
    help='Units of input tree branch lengths (substitutions or dated)',
)
@click.option('--beam_width', '--beam-width', 'beam_width', default=256, type=int, help='Max partial trees retained per MAF level (0 disables)')
@click.option(
    '--beam-mode',
    '--beam_mode',
    'beam_mode',
    default='likelihood',
    type=click.Choice(['likelihood', 'pareto']),
    help='Beam selection strategy: likelihood (top raw logL) or pareto (upper convex hull over alt_steps vs logL)',
)
@click.option(
    '--min-alt-logl-gain',
    '--min_alt_logl_gain',
    'min_alt_logl_gain',
    default=0.0,
    type=float,
    help='Minimum log-likelihood gain (alt - ref) required to retain an alt regraft',
)
@click.option('--max_search_nodes', '--max-search-nodes', 'max_search_nodes', default=25000, type=int, help='Max search nodes evaluated before greedy completion (0 disables)')
def reconcile(
    tree1,
    tree2,
    seq_file,
    file_out,
    lbr,
    best,
    temp_dir,
    raxml_path,
    lsd_path,
    tree_units,
    beam_width,
    beam_mode,
    min_alt_logl_gain,
    max_search_nodes,
):

    """
        Reconcile two discordant trees through their maximum agreement forest (MAF). Tree files should be in Newick format and rooted.
        Discordances will be reconciled if not strongly supported by sequence data in seq_file.
        Returns set of reconciled trees sorted by the log likelihood of the sequence data given each reconciled tree.
        Does not currently allow for information from external sites to be considered when reconciling local trees.

        Arguments:
               tree1 (str): Newick tree file for tree1
               tree2 (str): Newick tree file for tree2
               seq_file (str): Fasta sequence file used to evaluate support for discordances.
               file_out (str): Output file to write reconciled trees. Default '-' writes to stdout.
    """

    created_default_temp_dir = temp_dir is None
    if created_default_temp_dir:
        timestamp = datetime.datetime.now().strftime('%Y-%m-%d_%H%M%S')
        temp_dir = tempfile.mkdtemp(prefix=f'espalier-temp-{timestamp}-')
    else:
        os.makedirs(temp_dir, exist_ok=True)

    try:
        # Initialize Espalier objects
        raxml = RAxMLRunner(raxml_path=raxml_path, lsd_path=lsd_path, temp_dir=temp_dir)
        reconciler = Reconciler(
            raxml,
            lower_bound_ratio=lbr,
            prior_gamma=0.0,
            temp_dir=temp_dir,
            tree_units=tree_units,
            beam_width=None if beam_width <= 0 else beam_width,
            beam_mode=beam_mode,
            min_alt_logl_gain=max(0.0, float(min_alt_logl_gain)),
            max_search_nodes=None if max_search_nodes <= 0 else max_search_nodes,
        )

        # Read in trees
        tree1_obj, tree2_obj = _read_tree_pair(tree1, tree2)

        # Reconcile trees through their MAF
        forest = get_maf_4cut(tree1_obj, tree2_obj)
        reconciled = reconciler(tree1_obj, tree2_obj, forest, seq_file)
        if not reconciled:
            raise click.ClickException(
                "No reconciled trees were produced for the input trees and alignment."
            )

        reconciled.sort(key=lambda x: x.like, reverse=True)

        # Write reconciled trees to file_out
        if best:
            rec_tree = reconciled[0].tree
            click.echo(
                rec_tree.as_string(
                    schema="newick",
                    suppress_annotations=True,
                    suppress_rooting=True,
                    unquoted_underscores=True,
                ),
                file=file_out,
            )
        else:
            for rec_tree in reconciled:
                tr = rec_tree.tree
                like = rec_tree.like
                click.echo('Tree log likelihood: ' + f'{like:.2f}', file=file_out)
                click.echo(
                    tr.as_string(
                        schema="newick",
                        suppress_annotations=True,
                        suppress_rooting=True,
                        unquoted_underscores=True,
                    ),
                    file=file_out,
                )
    finally:
        if created_default_temp_dir and os.path.isdir(temp_dir):
            shutil.rmtree(temp_dir, ignore_errors=True)


if __name__ == '__main__':
    main()
