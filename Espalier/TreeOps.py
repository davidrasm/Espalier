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

import io
import dendropy
import logging
from Espalier.TreeTime import TREE_UNITS_SUBSTITUTIONS, calc_consistent_node_ages

"""
    Functions for operating on tree topologies including SPR moves
"""

_NODE_CLONE_ATTRS = ("age", "height", "_tip_age", "concordant", "locked")


def clone_tree(tree):
    """Iteratively clone a DendroPy Tree sharing its taxon_namespace.

    Avoids Python recursion limits on deep ladderized trees (depth > ~200) where
    ``tree.clone(depth=2)`` raises ``RecursionError`` in ``copy.deepcopy``, while
    preserving topology, sibling order, taxa, node/edge labels, branch lengths,
    rooting, and standard Espalier node/edge attributes.
    """
    new_tree = dendropy.Tree(taxon_namespace=tree.taxon_namespace)
    new_tree.is_rooted = tree.is_rooted
    new_tree.label = tree.label
    if tree.seed_node is None:
        return new_tree

    stack = [(tree.seed_node, new_tree.seed_node)]
    while stack:
        src, dst = stack.pop()
        dst.taxon = src.taxon
        dst.label = src.label
        src_edge = src.edge
        dst_edge = dst.edge
        if src_edge is not None and dst_edge is not None:
            dst_edge.length = src_edge.length
            dst_edge.label = src_edge.label
            if hasattr(src_edge, "concordant"):
                dst_edge.concordant = src_edge.concordant
        for attr in _NODE_CLONE_ATTRS:
            if hasattr(src, attr):
                setattr(dst, attr, getattr(src, attr))
        children = src.child_nodes()
        if children:
            pairs = [(ch, dst.new_child()) for ch in children]
            stack.extend(reversed(pairs))

    return new_tree


def clone_tree_list(trees):
    """Iteratively clone a DendroPy TreeList without triggering recursive deepcopy."""
    return dendropy.TreeList(
        [clone_tree(tr) for tr in trees],
        taxon_namespace=getattr(trees, "taxon_namespace", None),
    )


def has_polytomy(tree):
    """Return True if any internal node in ``tree`` has more than 2 children."""
    if tree is None or tree.seed_node is None:
        return False
    return any(len(nd.child_nodes()) > 2 for nd in tree.postorder_internal_node_iter())


def _sort_multifurcating_children_canonically(tree):
    """Iteratively sort children of multifurcating (>2) nodes by descendant tip labels."""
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


def resolve_polytomies_deterministically(tree, min_branch_length=0.0, clone=False):
    """Deterministically resolve multifurcations (>2 children).

    Returns ``tree`` unchanged when already binary. When multifurcations exist,
    clones first if ``clone=True``, canonically sorts children of multifurcating
    nodes by descendant tip labels, resolves to strictly binary via DendroPy,
    and clamps newly introduced internal edges to ``min_branch_length`` when > 0.
    """
    if not has_polytomy(tree):
        return tree
    target = clone_tree(tree) if clone else tree
    existing_nodes = set(target.postorder_node_iter()) if min_branch_length > 0.0 else None
    _sort_multifurcating_children_canonically(target)
    target.resolve_polytomies(limit=2, update_bipartitions=False)
    if min_branch_length > 0.0:
        min_bl = float(min_branch_length)
        for node in target.postorder_node_iter():
            if node not in existing_nodes and node.edge is not None:
                if node.edge.length is None or node.edge.length < min_bl:
                    node.edge.length = min_bl
    return target

def extract_subtree(tree,node):
    
    """
    
        Extract subtree starting at 'node' from tree.
        Resulting subtree will be rooted on 'node'.
    
        Parameters:     
           tree (dendropy.Tree): input tree
           node (dendropy.Node): node to extract at
           
        Returns:     
           subtree (dendropy.TreeList): extracted subtree
    """
    
    for nd in tree.preorder_node_iter():
        nd.remove = False
    for nd in node.preorder_iter():
        nd.remove = True
    node_filter_fn = lambda nd: nd.remove
    subtree = tree.extract_tree(node_filter_fn=node_filter_fn)
    
    return subtree


def regraft_subtree(subtree,graft_node,graft_node_age,min_edge_length=0.0,tree_units=TREE_UNITS_SUBSTITUTIONS):
    
    """
        
        Regraft subtree to tree at graft_node.
        Length of edge connecting subtree to graft_node is determined by graft_node_age.
    
        Parameters:     
           subtree (dendropy.Tree): subtree to regraft
           graft_node (dendropy.Node): node to regraft to
           graft_node_age (float): age (height) of graft node
        
        Optional keyword arguements:
            min_edge_length (float): minimum allowable edge/branch length
            tree_units (str): 'substitutions' or 'dated'
        
        Returns:     
           None
    """
    
    calc_consistent_node_ages(subtree, tree_units=tree_units)
    subtree_root = subtree.seed_node
    subtree_height = subtree_root.age
        
    # Edge length is difference between mrca age and height of subtree
    subtree_root_length = graft_node_age - subtree_height #subtree_root.age
    if subtree_root_length >= 0.0:
        subtree_root.edge.length = subtree_root_length
    else:
        logging.debug('Subtree edge length is less than zero!!')
        subtree_root.edge.length = min_edge_length
    graft_node.add_child(subtree_root)

def add_deep_root(tree,reroot=True,min_root_height=None,tree_units=TREE_UNITS_SUBSTITUTIONS):
    
    """
    
        Add deep root above current root by adding dummy node as new root.
    
        Parameters:     
           tree (dendropy.Tree): input tree
           
        Returns:     
            new_tree (dendropy.Tree): deep rooted tree
    """
    
    calc_consistent_node_ages(tree, tree_units=tree_units)
    curr_root = tree.seed_node
    curr_root_age = float(curr_root.age) if getattr(curr_root, "age", None) is not None else 0.0
    stem_target = max(curr_root_age * 2.0 + 1e-3, 1.0)
    if min_root_height is not None:
        stem_target = max(stem_target, float(min_root_height) * 1.5 + 1e-3)

    new_tree = dendropy.Tree(taxon_namespace=tree.taxon_namespace)
    dummy = new_tree.seed_node.new_child() # dummy node above new root
    dummy.edge.length = stem_target
    curr_root.edge.length = max(stem_target - curr_root_age, 1e-3)
    new_tree.seed_node.add_child(curr_root)
    
    if reroot:
        new_root = new_tree.seed_node
        new_tree.reroot_at_node(new_root, update_bipartitions=False)    
    
    # Reuse or add taxon label for dummy node without duplicating in shared namespace
    dummy.taxon = new_tree.taxon_namespace.require_taxon(label="dummy")
    # Anchor dummy outgroup at age 0.0 so calc_consistent_node_ages in dated mode
    # retains cached _tip_age values on real tips rather than re-deriving them.
    dummy._tip_age = 0.0
    
    return new_tree

def remove_deep_root(tree):
    
    """
    
        Remove deep root above current root by adding dummy node as new root
    
        Parameters:     
           tree (dendropy.Tree): input tree
           
        Returns:     
            tree (dendropy.Node): tree with deep root removed
    """
    
    tree.prune_taxa_with_labels(["dummy"])
    
    return tree


def deep_root_pair(ref, alt):
    
    """
    
        Deep root a pair of trees preserving a shared taxon namespace in memory.
    
        Parameters:     
           ref (dendropy.Tree): first input tree T1
           alt (dendropy.Tree): second input tree T2
           
        Returns:     
            ref_deep_rooted (dendropy.Tree): ref tree with deep root
            alt_deep_rooted (dendropy.Tree): alt tree with deep root
    """
    
    ref_deep_rooted = add_deep_root(ref)
    alt_deep_rooted = add_deep_root(alt)
    
    # Serialize and parse in memory to assign a clean shared TaxonNamespace without temp files
    ref_newick = ref_deep_rooted.as_string(schema='newick', suppress_annotations=True)
    alt_newick = alt_deep_rooted.as_string(schema='newick', suppress_annotations=True)
    taxa = dendropy.TaxonNamespace()
    ref_deep_rooted = dendropy.Tree.get(
        file=io.StringIO(ref_newick),
        schema="newick",
        rooting="default-rooted",
        taxon_namespace=taxa,
        preserve_underscores=True,
    )
    alt_deep_rooted = dendropy.Tree.get(
        file=io.StringIO(alt_newick),
        schema="newick",
        rooting="default-rooted",
        taxon_namespace=taxa,
        preserve_underscores=True,
    )

    return ref_deep_rooted, alt_deep_rooted

#################################################
    # Deprecated functions slated for removal
#################################################

# def add_deep_root_with_ages(tree,reroot=True):

#     "Get age of curr root in tree"
#     curr_root = get_root_node(tree)
#     tree.calc_node_ages(ultrametricity_precision=False)
#     curr_root_age = curr_root.age
    
#     "Add deep root above current root by adding dummy node at new root"
#     new_tree = dendropy.Tree(taxon_namespace=tree.taxon_namespace)
#     dummy = new_tree.seed_node.new_child() # dummy node above new root
#     dummy.edge.length = curr_root_age
    
#     new_tree.seed_node.add_child(curr_root)
#     curr_root.edge.length = 0.0
    
#     if reroot:
#         new_root = get_root_node(new_tree)
#         new_tree.reroot_at_node(new_root, update_bipartitions=False)    
    
#     "Add taxon label for dummy node"
#     new_tree.taxon_namespace.add_taxon(dendropy.Taxon("dummy"))
#     dummy.taxon = new_tree.taxon_namespace.get_taxon("dummy")
    
#     return new_tree

# def get_root_node(tree):
    
#     """
#         TODO: replace all instances with tree.seed_node
#         Get root node of tree
    
#         Parameters:     
#            tree (dendropy.Tree): input tree
           
#         Returns:     
#             root (dendropy.Node): root node
#     """
    
#     for nd in tree.preorder_node_iter():
#         root = nd
#         break
    
#     seed_node = tree.seed_node
    
#     assert seed_node == root
    
#     return root

# def get_root_edge(tree):
    
#     """
    
#         Get root edge of tree
    
#         Parameters:     
#            tree (dendropy.Tree): input tree
           
#         Returns:     
#             root (dendropy.Node): root edge
#     """
    
#     for ed in tree.preorder_edge_iter():
#         root = ed
#         break
#     return root


