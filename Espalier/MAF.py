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

from Espalier import TreeOps
import dendropy

def _is_subtree_concordant(edge):
    """Return True iff edge and every descendant edge under edge.head_node are concordant."""
    if edge is None or not getattr(edge, "concordant", False):
        return False
    for nd in edge.head_node.preorder_iter():
        if nd.edge is not None and not getattr(nd.edge, "concordant", False):
            return False
    return True


def _canonicalize_for_maf(tree):
    """Reorder children by ascending clade size then sorted descendant labels.

    Ensures postorder traversal and 4-cut tie-breaking are invariant to sibling
    display order while keeping smaller clades first (ascending ladderization).
    """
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


def _harmonize_working_trees(ref_in, alt_in):
    """Clone and canonicalize working trees into a shared taxon namespace without mutating inputs."""
    ref = TreeOps.clone_tree(ref_in)
    alt = TreeOps.clone_tree(alt_in)
    if ref.taxon_namespace is not alt.taxon_namespace:
        shared_ns = dendropy.TaxonNamespace(ref.taxon_namespace.labels())
        ref.migrate_taxon_namespace(shared_ns)
        alt.migrate_taxon_namespace(shared_ns)
    ref = _canonicalize_for_maf(ref)
    alt = _canonicalize_for_maf(alt)
    return ref, alt


def _extract_subtree_fast(tree, root_node):
    """Iteratively extract subtree rooted at root_node with exact TreeOps.extract_subtree stem lengths."""
    sub = dendropy.Tree(taxon_namespace=tree.taxon_namespace)
    sub.is_rooted = tree.is_rooted
    stem = None
    curr = root_node
    while curr is not None:
        el = curr.edge.length if curr.edge is not None else None
        if el is not None:
            stem = el if stem is None else stem + el
        curr = curr.parent_node

    stack = [(root_node, sub.seed_node, True)]
    while stack:
        src, dst, is_root = stack.pop()
        dst.taxon = src.taxon
        dst.label = src.label
        if dst.edge is not None:
            dst.edge.length = (
                stem
                if is_root
                else (src.edge.length if src.edge is not None else None)
            )
        children = src.child_nodes()
        if children:
            pairs = [(ch, dst.new_child(), False) for ch in children]
            stack.extend(reversed(pairs))

    return sub


def _prune_and_update_masks(tree, child_nd, keep_mask, mask_edge):
    """Prune child_nd in-place from a rooted tree without unifurcations and update bitmasks.

    Returns (removed_masks, added_masks, changed_edges).
    """
    removed_masks = []
    added_masks = []
    changed_edges = []

    parent = child_nd.parent_node
    parent_will_suppress = parent is not None and parent.num_child_nodes() == 2

    for nd in child_nd.preorder_iter():
        m = nd.edge._maf_mask
        mask_edge.pop(m, None)
        removed_masks.append(m)

    ancestors = []
    curr = parent
    while curr is not None:
        ancestors.append(curr)
        curr = curr.parent_node

    tree.prune_subtree(child_nd, update_bipartitions=False, suppress_unifurcations=True)

    start_idx = 0
    if parent_will_suppress and ancestors:
        p_edge = ancestors[0].edge
        old_m = p_edge._maf_mask
        mask_edge.pop(old_m, None)
        removed_masks.append(old_m)
        start_idx = 1

    for anc in ancestors[start_idx:]:
        edge = anc.edge
        old_m = edge._maf_mask
        new_m = old_m & keep_mask
        mask_edge.pop(old_m, None)
        removed_masks.append(old_m)
        edge._maf_mask = new_m
        mask_edge[new_m] = edge
        added_masks.append(new_m)
        changed_edges.append(edge)

    return removed_masks, added_masks, changed_edges


def _get_maf_4cut_fallback(ref, alt, plot=False):
    """Fallback DendroPy-cloning 4-cut evaluator for unrooted or mismatched-leafset trees."""
    ref_bipartition_dict = ref.split_bitmask_edge_map
    discordant = _update_concordance(alt, ref_bipartition_dict)

    forest = dendropy.TreeList()
    counter = 0
    max_iterations = 10000
    while discordant and counter < max_iterations:
        discordant_edge = None
        for edge in alt.postorder_edge_iter():
            if not edge.concordant:
                discordant_edge = edge
                break
        if discordant_edge is None:
            break

        parent = discordant_edge.head_node
        edge_cut_list = parent.child_edges()

        if len(edge_cut_list) < 2:
            if discordant_edge.tail_node is not None and discordant_edge not in edge_cut_list:
                edge_cut_list = [discordant_edge]
            if len(edge_cut_list) == 0:
                discordant_edge.concordant = True
                discordant_edge.head_node.concordant = True
                discordant = any(not e.concordant for e in alt.postorder_edge_iter())
                counter += 1
                continue

        ref_bipartition_dict = ref.split_bitmask_edge_map
        alt_bipartition_dict = alt.split_bitmask_edge_map

        if len(edge_cut_list) < 2:
            counter += 1
            alt_cut = TreeOps.clone_tree(alt)
            ref_cut = TreeOps.clone_tree(ref)
            alt_cut.encode_bipartitions()
            ref_cut.encode_bipartitions()
            alt_cut_bipartition_dict = alt_cut.split_bitmask_edge_map
            ref_cut_bipartition_dict = ref_cut.split_bitmask_edge_map
            edge = edge_cut_list[0]
            bitmask = edge.leafset_bitmask
            alt_cut_edge = alt_cut_bipartition_dict.get(bitmask, None)
            ref_cut_edge = ref_cut_bipartition_dict.get(bitmask, None)

            if alt_cut_edge is None or ref_cut_edge is None:
                discordant_edge.concordant = True
                discordant_edge.head_node.concordant = True
                discordant = any(not e.concordant for e in alt.postorder_edge_iter())
                continue

            child_nd = alt_cut_edge.head_node
            component = TreeOps.extract_subtree(alt_cut, child_nd)
            forest.append(component)
            alt_cut.prune_subtree(child_nd, update_bipartitions=True, suppress_unifurcations=True)
            ref_cut_child = ref_cut_edge.head_node
            ref_cut.prune_subtree(ref_cut_child, update_bipartitions=True, suppress_unifurcations=True)
            alt = alt_cut
            ref = ref_cut
            ref_bipartition_dict = ref.split_bitmask_edge_map
            discordant = _update_concordance(alt, ref_bipartition_dict)
            continue

        edge_A = edge_cut_list[0]
        edge_C = edge_cut_list[1]

        ref_edge_A = ref_bipartition_dict.get(edge_A.leafset_bitmask, None)
        if ref_edge_A is None or ref_edge_A.tail_node is None:
            discordant_edge.concordant = True
            discordant_edge.head_node.concordant = True
            discordant = any(not e.concordant for e in alt.postorder_edge_iter())
            counter += 1
            continue
        parent_edge_A = ref_edge_A.tail_node
        child_edges = parent_edge_A.child_edges()
        if len(child_edges) < 2:
            discordant_edge.concordant = True
            discordant_edge.head_node.concordant = True
            discordant = any(not e.concordant for e in alt.postorder_edge_iter())
            counter += 1
            continue
        if child_edges[0] is ref_edge_A:
            sibling_edge = child_edges[1]
        else:
            sibling_edge = child_edges[0]
        alt_edge_B = alt_bipartition_dict.get(sibling_edge.leafset_bitmask, None)
        if _is_subtree_concordant(alt_edge_B):
            edge_cut_list.append(alt_edge_B)

        ref_edge_C = ref_bipartition_dict.get(edge_C.leafset_bitmask, None)
        if ref_edge_C is not None and ref_edge_C.tail_node is not None:
            parent_edge_C = ref_edge_C.tail_node
            child_edges = parent_edge_C.child_edges()
            if len(child_edges) >= 2:
                if child_edges[0] is ref_edge_C:
                    sibling_edge = child_edges[1]
                else:
                    sibling_edge = child_edges[0]
                alt_edge_D = alt_bipartition_dict.get(sibling_edge.leafset_bitmask, None)
                if _is_subtree_concordant(alt_edge_D):
                    edge_cut_list.append(alt_edge_D)

        cut_scores = []
        alt_cut_trees = []
        ref_cut_trees = []
        components = []
        seen_bitmasks = set()
        for edge in edge_cut_list:
            bitmask = edge.leafset_bitmask
            if bitmask in seen_bitmasks:
                continue
            seen_bitmasks.add(bitmask)

            alt_cut = TreeOps.clone_tree(alt)
            ref_cut = TreeOps.clone_tree(ref)
            alt_cut.encode_bipartitions()
            ref_cut.encode_bipartitions()

            alt_cut_bipartition_dict = alt_cut.split_bitmask_edge_map
            ref_cut_bipartition_dict = ref_cut.split_bitmask_edge_map
            alt_cut_edge = alt_cut_bipartition_dict.get(bitmask, None)
            ref_cut_edge = ref_cut_bipartition_dict.get(bitmask, None)
            if alt_cut_edge is None or ref_cut_edge is None:
                continue

            child_nd = alt_cut_edge.head_node
            component = TreeOps.extract_subtree(alt_cut, child_nd)
            comp_labels = tuple(
                sorted(str(lf.taxon.label) for lf in component.leaf_node_iter() if lf.taxon is not None)
            )
            components.append(component)

            alt_cut.prune_subtree(child_nd, update_bipartitions=True, suppress_unifurcations=True)
            ref_cut_child = ref_cut_edge.head_node
            ref_cut.prune_subtree(ref_cut_child, update_bipartitions=True, suppress_unifurcations=True)

            ref_cut_bipartition_dict = ref_cut.split_bitmask_edge_map
            discordant = _update_concordance(alt_cut, ref_cut_bipartition_dict)
            d_val = _count_discordant_edges(alt_cut, ref_cut_bipartition_dict)
            cut_scores.append((d_val, len(comp_labels), comp_labels))
            alt_cut_trees.append(alt_cut)
            ref_cut_trees.append(ref_cut)

        if not cut_scores:
            discordant_edge.concordant = True
            discordant_edge.head_node.concordant = True
            discordant = any(not e.concordant for e in alt.postorder_edge_iter())
            counter += 1
            continue

        cut = min(range(len(cut_scores)), key=lambda idx: cut_scores[idx])
        alt = alt_cut_trees[cut]
        ref = ref_cut_trees[cut]
        cut_tree = components[cut]
        forest.append(cut_tree)

        counter += 1
        if plot:
            print("-" * 20)
            print("MAF iteration: " + str(counter))
            print("Reference tree:")
            ref.print_plot()
            print()
            print("Alternate tree:")
            alt.print_plot()
            print()
            print("Cut tree:")
            if len(cut_tree.nodes()) > 1:
                cut_tree.print_plot()
            else:
                print('---' + cut_tree.nodes()[0].taxon.label)
            print()
            print("-" * 20)

        ref_bipartition_dict = ref.split_bitmask_edge_map
        discordant = _update_concordance(alt, ref_bipartition_dict)

    forest.append(alt)
    return forest


def get_maf_4cut(ref_in, alt_in, plot=False):

    """
    
        Computes a MAF between two trees using the 4-cut algorithm. 
        A discordant edge is identified at each iteration and
        four possible edges surrounding that edge are cut.
        If a given edge in ALT is discordant with children A,C
        we find the sibling of A in REF and call this B,
        and then find the sibling of C in REF and call this D.
        B or D may not exist in ALT
        The edge (A,B,C or D) that minimizes discordance in the pruned trees is then cut.
        IMPORTANT: Subtrees in forest will be cut from ALT such that branch lengths in the MAF will reflect those in ALT
    
        Parameters:     
           ref_in (dendropy.Tree): input ref tree (T1)
           alt_in (dendropy.Tree): input alt tree (T2) 
           
        Optional keyword arguments:
            plot (boolean): plots subtrees in MAF if True
           
        Returns:     
           forest (dendropy.TreeList): the MAF as a list of trees
    """
    
    # Deep copy, harmonize taxon namespaces, and canonicalize working trees so MAF is
    # invariant to sibling order and never mutates caller-owned inputs.
    ref, alt = _harmonize_working_trees(ref_in, alt_in)

    # Encode bipartitions once on each working tree (suppressing any unifurcations).
    ref.encode_bipartitions()
    alt.encode_bipartitions()

    ref_mask_edge = {}
    ref_edge_count = 0
    for edge in ref.postorder_edge_iter():
        m = edge.leafset_bitmask
        edge._maf_mask = m
        ref_mask_edge[m] = edge
        ref_edge_count += 1

    alt_mask_edge = {}
    alt_edge_count = 0
    for edge in alt.postorder_edge_iter():
        m = edge.leafset_bitmask
        edge._maf_mask = m
        alt_mask_edge[m] = edge
        alt_edge_count += 1

    all_mask = alt.seed_node.edge._maf_mask
    use_fast = (
        bool(ref.is_rooted)
        and bool(alt.is_rooted)
        and ref.seed_node.edge._maf_mask == all_mask
        and len(ref_mask_edge) == ref_edge_count
        and len(alt_mask_edge) == alt_edge_count
    )
    if not use_fast:
        for edge in alt.postorder_edge_iter():
            if hasattr(edge, "_maf_mask"):
                delattr(edge, "_maf_mask")
        for edge in ref.postorder_edge_iter():
            if hasattr(edge, "_maf_mask"):
                delattr(edge, "_maf_mask")
        return _get_maf_4cut_fallback(ref, alt, plot=plot)

    # Initial edge concordance on ALT against REF bitmasks.
    discordant_count = 0
    for edge in alt.postorder_edge_iter():
        c = edge._maf_mask in ref_mask_edge
        edge.concordant = c
        edge.head_node.concordant = c
        if not c:
            discordant_count += 1

    def _apply_cut(best_bitmask, forest_out):
        nonlocal all_mask, discordant_count
        alt_cut_edge = alt_mask_edge[best_bitmask]
        ref_cut_edge = ref_mask_edge[best_bitmask]
        child_nd = alt_cut_edge.head_node
        cut_tree = _extract_subtree_fast(alt, child_nd)
        forest_out.append(cut_tree)

        for nd in child_nd.preorder_iter():
            if not nd.edge.concordant:
                discordant_count -= 1
        alt_parent = child_nd.parent_node
        if alt_parent is not None and alt_parent.num_child_nodes() == 2:
            if not alt_parent.edge.concordant:
                discordant_count -= 1

        keep_mask = all_mask ^ best_bitmask
        all_mask = keep_mask

        _alt_rem, _alt_add, changed_alt_edges = _prune_and_update_masks(
            alt, child_nd, keep_mask, alt_mask_edge
        )
        ref_rem, ref_add, _ref_chg = _prune_and_update_masks(
            ref, ref_cut_edge.head_node, keep_mask, ref_mask_edge
        )

        to_check = set(changed_alt_edges)
        for m in ref_rem:
            e = alt_mask_edge.get(m)
            if e is not None:
                to_check.add(e)
        for m in ref_add:
            e = alt_mask_edge.get(m)
            if e is not None:
                to_check.add(e)

        for e in to_check:
            old_c = e.concordant
            new_c = e._maf_mask in ref_mask_edge
            if old_c != new_c:
                e.concordant = new_c
                e.head_node.concordant = new_c
                discordant_count += -1 if new_c else 1

        return cut_tree

    # Run MAF algorithm using fast integer-bitmask candidate evaluation so full tree
    # pruning/extraction happens only once per iteration for the winning cut.
    forest = dendropy.TreeList()
    counter = 0
    max_iterations = 10000
    while discordant_count > 0 and counter < max_iterations:
        # Find first discordant edge in postorder
        discordant_edge = None
        for edge in alt.postorder_edge_iter():
            if not edge.concordant:
                discordant_edge = edge
                break

        if discordant_edge is None:
            break

        parent = discordant_edge.head_node
        edge_cut_list = parent.child_edges()

        # Handle degenerate case where parent has fewer than 2 children
        if len(edge_cut_list) < 2:
            if discordant_edge.tail_node is not None and discordant_edge not in edge_cut_list:
                edge_cut_list = [discordant_edge]
            if len(edge_cut_list) == 0:
                discordant_edge.concordant = True
                discordant_edge.head_node.concordant = True
                discordant_count -= 1
                counter += 1
                continue

        if len(edge_cut_list) < 2:
            counter += 1
            edge = edge_cut_list[0]
            bitmask = edge._maf_mask
            if bitmask not in alt_mask_edge or bitmask not in ref_mask_edge:
                discordant_edge.concordant = True
                discordant_edge.head_node.concordant = True
                discordant_count -= 1
                continue
            _apply_cut(bitmask, forest)
            continue

        edge_A = edge_cut_list[0]
        edge_C = edge_cut_list[1]

        # Get sibling edge B in REF and verify full subtree concordance in ALT
        ref_edge_A = ref_mask_edge.get(edge_A._maf_mask, None)
        if ref_edge_A is None or ref_edge_A.tail_node is None:
            discordant_edge.concordant = True
            discordant_edge.head_node.concordant = True
            discordant_count -= 1
            counter += 1
            continue
        parent_edge_A = ref_edge_A.tail_node
        child_edges = parent_edge_A.child_edges()
        if len(child_edges) < 2:
            discordant_edge.concordant = True
            discordant_edge.head_node.concordant = True
            discordant_count -= 1
            counter += 1
            continue
        if child_edges[0] is ref_edge_A:
            sibling_edge = child_edges[1]
        else:
            sibling_edge = child_edges[0]
        alt_edge_B = alt_mask_edge.get(sibling_edge._maf_mask, None)
        if _is_subtree_concordant(alt_edge_B):
            edge_cut_list.append(alt_edge_B)

        # Get sibling edge D in REF and verify full subtree concordance in ALT
        ref_edge_C = ref_mask_edge.get(edge_C._maf_mask, None)
        if ref_edge_C is not None and ref_edge_C.tail_node is not None:
            parent_edge_C = ref_edge_C.tail_node
            child_edges = parent_edge_C.child_edges()
            if len(child_edges) >= 2:
                if child_edges[0] is ref_edge_C:
                    sibling_edge = child_edges[1]
                else:
                    sibling_edge = child_edges[0]
                alt_edge_D = alt_mask_edge.get(sibling_edge._maf_mask, None)
                if _is_subtree_concordant(alt_edge_D):
                    edge_cut_list.append(alt_edge_D)

        # Evaluate each unique candidate cut via integer bitmasks, preserving exact
        # tie-breaking on (discordant_edge_count, cut_leaf_count, sorted_leaf_labels).
        ref_masks = ref_mask_edge.keys()
        alt_masks = alt_mask_edge.keys()
        best_score = None
        best_bitmask = None
        seen_bitmasks = set()
        for edge in edge_cut_list:
            bitmask = edge._maf_mask
            if bitmask in seen_bitmasks:
                continue
            seen_bitmasks.add(bitmask)

            alt_cut_edge = alt_mask_edge.get(bitmask, None)
            ref_cut_edge = ref_mask_edge.get(bitmask, None)
            if alt_cut_edge is None or ref_cut_edge is None:
                continue

            keep_mask = all_mask ^ bitmask
            ref_cut_masks = {m & keep_mask for m in ref_masks}
            ref_cut_masks.discard(0)
            alt_cut_masks = {m & keep_mask for m in alt_masks}
            alt_cut_masks.discard(0)
            d_val = len(alt_cut_masks - ref_cut_masks)

            comp_labels = tuple(
                sorted(
                    str(lf.taxon.label)
                    for lf in alt_cut_edge.head_node.leaf_iter()
                    if lf.taxon is not None
                )
            )
            score = (d_val, len(comp_labels), comp_labels)
            if best_score is None or score < best_score:
                best_score = score
                best_bitmask = bitmask

        if best_bitmask is None:
            discordant_edge.concordant = True
            discordant_edge.head_node.concordant = True
            discordant_count -= 1
            counter += 1
            continue

        cut_tree = _apply_cut(best_bitmask, forest)
        counter += 1
        if plot:
            print("-" * 20)
            print("MAF iteration: " + str(counter))
            print("Reference tree:")
            ref.print_plot()
            print()
            print("Alternate tree:")
            alt.print_plot()
            print()
            print("Cut tree:")
            if len(cut_tree.nodes()) > 1:
                cut_tree.print_plot()
            else:
                print('---' + cut_tree.nodes()[0].taxon.label)
            print()
            print("-" * 20)

    for edge in alt.postorder_edge_iter():
        if hasattr(edge, "_maf_mask"):
            delattr(edge, "_maf_mask")
    alt.encode_bipartitions()
    forest.append(alt)
    return forest

def get_maf_3approx(ref_in,alt_in,deep_root=True,plot=False):
    
    
    """
    
        Computes a MAF between two trees using the 3-approximation of Whidden and Zeh (2009)
        If a given edge in ALT is discordant with children A,C
        We find sibling of A in REF and call this B
        Then cut edge A,B and C placing resulting sub
        Note that default is to deep_root tree otherwise root edge is often cut and algorithm fails
    
        Parameters:     
           ref_in (dendropy.Tree): input ref tree (T1)
           alt_in (dendropy.Tree): input alt tree (T2) 
           
        Optional keyword arguments:
            deep_root (boolean): adds deep root both ALT and REF if true
            plot (boolean): plots subtrees in MAF if True
           
        Returns:     
           forest (dendropy.TreeList): the MAF as a list of trees
    """
    
    # Deep copy original trees iteratively so we don't mutate inputs or hit recursion limits
    ref = TreeOps.clone_tree(ref_in)
    alt = TreeOps.clone_tree(alt_in)
    
    # Deep root trees by adding dummy node as outgroup
    if deep_root:
        ref,alt = TreeOps.deep_root_pair(ref,alt)
    
    # Encode bipartitions of leaf taxa set in each tree
    ref.encode_bipartitions()
    alt.encode_bipartitions()
    
    # Create dict mapping edge/split bitmasks (integers) to their corresponding edge 
    ref_bipartition_dict = ref.split_bitmask_edge_map #dictionary mapping split bitmasks (integers) to their corresponding edges through the Tree.split_bitmask_edge_map attribute
    #for key, value in ref_bipartition_dict.items(): print(key, value)
    
    # Check for discordance between trees
    discordant = _update_concordance(alt,ref_bipartition_dict)
        
    # Run MAF algorithm
    forest = dendropy.TreeList() # forest to hold subtrees in MAF
    counter = 0
    while discordant:
                    
        # Find first discordant edge
        for edge in alt.postorder_edge_iter():
            if not edge.concordant: break
            
        parent = edge.head_node #first discordant sibling pair (edge) in t1
        edge_cut_list = parent.child_edges()
        
        # Update edge bipartition dicts
        ref_bipartition_dict = ref.split_bitmask_edge_map
        alt_bipartition_dict = alt.split_bitmask_edge_map
        
        # Get sibling of A and C in ALT
        edge_A = edge_cut_list[0]
        edge_C = edge_cut_list[1]
        
        # Get sibling edge B
        ref_edge_A = ref_bipartition_dict.get(edge_A.leafset_bitmask,None)
        parent_edge_A = ref_edge_A.tail_node
        child_edges = parent_edge_A.child_edges()
        if child_edges[0] is ref_edge_A:
            sibling_edge = child_edges[1]
        else:
            sibling_edge = child_edges[0]
        alt_edge_B = alt_bipartition_dict.get(sibling_edge.leafset_bitmask,None)
        if alt_edge_B:
            edge_cut_list.append(alt_edge_B)
            
        if not alt_edge_B:
            # Get sibling edge D in place of B
            ref_edge_C = ref_bipartition_dict.get(edge_C.leafset_bitmask,None)
            parent_edge_C = ref_edge_C.tail_node
            child_edges = parent_edge_C.child_edges()
            if child_edges[0] is ref_edge_C:
                sibling_edge = child_edges[1]
            else:
                sibling_edge = child_edges[0]
            alt_edge_D = alt_bipartition_dict.get(sibling_edge.leafset_bitmask,None)
            if alt_edge_D:
                edge_cut_list.append(alt_edge_D)
        
        # Cut all three edges in edge_cut_list
        for edge in edge_cut_list:
            
            alt_bipartition_dict = alt.split_bitmask_edge_map
            ref_bipartition_dict = ref.split_bitmask_edge_map
    
            bitmask = edge.leafset_bitmask
            alt_cut_edge = alt_bipartition_dict.get(bitmask,None)
            ref_cut_edge = ref_bipartition_dict.get(bitmask,None)
            
            # Make sure we're getting the correct edges
            #edge_taxa = set([lf.taxon.label for lf in edge.head_node.leaf_iter()])
            #alt_cut_edge_taxa = set([lf.taxon.label for lf in alt_cut_edge.head_node.leaf_iter()])
            #ref_cut_edge_taxa = set([lf.taxon.label for lf in ref_cut_edge.head_node.leaf_iter()])

            # Extract subtree from alt and place in subtree forest
            child_nd = alt_cut_edge.head_node
            component = TreeOps.extract_subtree(alt,child_nd)
            forest.append(component)
        
            # Prune subtree from alt_cut
            alt.prune_subtree(child_nd, update_bipartitions=True, suppress_unifurcations=True)
        
            # Find and prune corresponding edge in ref_cut tree
            ref_cut_child = ref_cut_edge.head_node
            ref.prune_subtree(ref_cut_child, update_bipartitions=True, suppress_unifurcations=True)
        
        counter += 1
        if plot:
            print("-" * 20)
            print("MAF iteration: " + str(counter))
            print("Reference tree:")
            ref.print_plot()
            print()
            print("Alternate tree:")
            alt.print_plot()
            print()
            print("Cut tree:")
            if len(component.nodes()) > 1:
                component.print_plot()
            else:
                print('---' + component.nodes()[0].taxon.label)
            print()
            print("-" * 20)
            
        # Make sure discordant is updated
        ref_bipartition_dict = ref.split_bitmask_edge_map 
        discordant = _update_concordance(alt,ref_bipartition_dict)
    
    # Remove dummy node at deep root
    #if deep_root:
        #alt = remove_deep_root(alt)
    
    forest.append(alt) # append what's left of alt (should at least be a rooted tree with two edges)
    return forest

def _update_concordance(alt,ref_bipartition_dict):
    
    """
        
        Determine if each edge in ALT is (dis)concordant based on  edge bipartitions present in REF
        Returns discordant = True if any edge in ALT is discordant
    
        Parameters:     
           alt (dendropy.Tree): input ALT tree (T1)
           ref_bipartition_dict (dict): dict mapping edge/split bitmasks (integers) to their corresponding edge in REF (T2) 
           
        Returns:     
           discordant (boolean): True if any edge in ALT/REF is discordant
    """
    
    # Determine if each edge and its child node is concordant/discordant
    discordant = False
    for edge in alt.postorder_edge_iter():
        bitmask = edge.leafset_bitmask
        ref_edge = ref_bipartition_dict.get(bitmask,None)
        if ref_edge: # if edge bipartition exists in reference
            edge.concordant = True
            edge.head_node.concordant = True # child node of edge
        else:
            edge.concordant = False
            edge.head_node.concordant = False
            discordant = True
            
    return discordant

def _count_discordant_edges(alt,ref_bipartition_dict):
    
    """
        
        Count discordant edges between ALT and REF trees
        Assumes concordant status is known from _update_concordance()
    
        Parameters:     
           alt (dendropy.Tree): input ALT tree (T1)
           ref_bipartition_dict (dict): dict mapping edge/split bitmasks (integers) to their corresponding edge in REF (T2) 
           
        Returns:     
           count (int): Number of discordant edges between trees
    """
    
    count = 0
    for edge in alt.postorder_edge_iter():
        bitmask = edge.leafset_bitmask
        ref_edge = ref_bipartition_dict.get(bitmask,None)
        if not ref_edge: # if edge bipartition does not exist in reference 
            count += 1
            
    return count

def get_maf(ref,alt):

    """
    
        Short-cut alias for get_maf_4cut()
        Computes a MAF between two trees using the 4-cut algorithm.
    
        Parameters:     
           ref (dendropy.Tree): input ref tree (T1)
           alt (dendropy.Tree): input alt tree (T2) 
           
        Returns:     
           forest (dendropy.TreeList): the MAF as a list of trees
    """
    
    forest = get_maf_4cut(ref,alt)
    
    return forest

def get_spr_dist(ref, alt):
    
    """
    
        Compute subtree prune and regraft (SPR) distance between ref and alt trees using the 4-cut MAF algorithm.
        Does not mutate caller-owned trees or taxon namespaces.
    
        Parameters:     
           ref (dendropy.Tree): input ref tree (T1)
           alt (dendropy.Tree): input alt tree (T2) 
           
        Returns:     
           spr_dist (int): SPR distance
    """
    
    maf = get_maf_4cut(ref, alt)
    spr_dist = len(maf) - 1
    
    return spr_dist


def test_discordance(ref,alt):
    
    """
    
        Wrapper function to test discordance between a pair of trees REF and ALT
    
        Parameters:     
           ref (dendropy.Tree): input ref tree (T1)
           alt (dendropy.Tree): input alt tree (T2) 
           
        Returns:     
           discordant (boolean): True if input trees are discordant
    """
    
    ref.encode_bipartitions() # need to encode bipartitions before can access them    
    alt.encode_bipartitions()
    ref_bipartition_dict = ref.split_bitmask_edge_map #dictionary mapping split bitmasks (integers) to their corresponding edges through the Tree.split_bitmask_edge_map attribute
    discordant = _update_concordance(alt,ref_bipartition_dict)
    return discordant

def plot_maf(maf):
        
    print("-" * 25)
    print("Maximum agreement forest:")
    print("-" * 25)
    for tr in maf:
        print()
        if len(tr.nodes()) > 1:
            tr.print_plot()
        else:
            print('---' + tr.nodes()[0].taxon.label)
            
