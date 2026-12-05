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

import math
import tskit
import numpy as np
import pandas as pd
import copy
import logging

from Espalier.ARGNodeTypes import RECOMBINANT_FLAG, SAMPLE_FLAG, is_recombinant
from Espalier.TreeTime import (
    TREE_UNITS_SUBSTITUTIONS,
    calc_consistent_node_ages,
    default_time_epsilon,
    normalize_tree_units,
)

RECOMB_FLAG = RECOMBINANT_FLAG


def _metadata_sort_key(value):
    if value is None:
        return ""
    return str(value)


def _sort_nodes_df(node_df):
    sorted_df = node_df.copy()
    sorted_df["_metadata_sort_key"] = sorted_df["metadata"].map(_metadata_sort_key)
    sorted_df.sort_values(
        ["time", "_metadata_sort_key"],
        ignore_index=True,
        inplace=True,
        kind="mergesort",
    )
    sorted_df.drop(columns=["_metadata_sort_key"], inplace=True)
    return sorted_df

def convert(tree_path, tree_intervals, run_deep_checks=False, tree_units=TREE_UNITS_SUBSTITUTIONS):
    
    """
        Main conversion routine for converting tree_path with recombination events into tskit TreeSequence.
        Local trees are first converted into node and edge tables, which are sequentially merged across genome regions (segments)
        After merging, duplicate nodes/edges are removed from these tables.
        Two optional checks can be performed on tables to repair difficult ARGs:
        1) A "post-order" check to ensure all nodes have one and only one parent
        2) A "pre-order" check to ensure no node has more than two children
        Additional "hidden" nodes may be added during checks to satisfy parent-child requirements.
        While these two checks can help, they are not sufficient and conversion may still fail.
        
        Important: all unifurcations in local trees will be interpreted as recombination events
        
        Parameters:     
            tree_path (list(dendropy.Tree)): tree path
            tree_intervals (list(tuple)): list of genomic intervals for each local tree specified as a tuple (start,end)
            run_deep_checks (bool): run slower post/pre-order repairs after initial tskit validation
                 
        Returns:     
           merged_ts (tskit.TreeSequence): tree sequence representing a connected ARG

    """
    
    # Get local tree and ts for first interval
    segments = len(tree_path)
    tree = tree_path[0]
    tip_count = tree.__len__()
    left_pos = tree_intervals[0][0]
    right_pos = tree_intervals[0][1]
    total_length = tree_intervals[-1][-1]
    
    mode = normalize_tree_units(tree_units)
    clade_id_map = {}
    uid_bitmasks = {}

    # Convert tree to node and edge dataframes
    merged_node_df, tree = tree2nodesdf(
        tree, tree_units=mode, clade_id_map=clade_id_map, uid_bitmasks=uid_bitmasks
    )
    # Use Python int conversion to handle arbitrarily large bitmasks
    id_dict = dict(zip([int(x) for x in merged_node_df['unique_id']], merged_node_df.index))
    merged_edge_df = tree2edgedf(tree,left_pos,right_pos,id_dict)
    
    logging.debug("Merging node and edge tables")
    
    # Iteratively add nodes and edges from each local tree into merged dataframes 
    for loc in range(1,segments):
        
        tree = tree_path[loc]
        left_pos = tree_intervals[loc][0] #ts.first().interval.left
        right_pos = tree_intervals[loc][1] #ts.first().interval.right
        
        # Get node df for next tree and merge node tables
        next_node_df, tree = tree2nodesdf(
            tree,
            prev_node_df=merged_node_df,
            tree_units=mode,
            clade_id_map=clade_id_map,
            uid_bitmasks=uid_bitmasks,
        )
        merged_node_df = pd.concat([merged_node_df, next_node_df], ignore_index=True)
        merged_node_df.drop_duplicates(ignore_index=True,inplace=True)
        merged_node_df = _sort_nodes_df(merged_node_df)
        
        # Create dictionary to map unique ids to new tskit node ids
        # Use Python int conversion to handle arbitrarily large bitmasks
        id_dict = dict(zip([int(x) for x in merged_node_df['unique_id']], merged_node_df.index))
        
        # Reindex edge df to update parent/child ids based on mapping in id_dict
        # Explaination: Once we've merged the node tables we may have added new coalescent/recomb nodes
        # So we need to get a new id_dict to map unique_ids to new node indexes
        # BUT merged_edge_tables still has old node ids so we need to reindex parent/child ids in edge table before we merge 
        merged_edge_df = reindex_edgedf(merged_edge_df,id_dict)
        
        # Get edge df for next trees and merge edge tables
        next_edge_df = tree2edgedf(tree,left_pos,right_pos,id_dict)
        merged_edge_df = pd.concat([merged_edge_df, next_edge_df], ignore_index=True)
        
        # Check if we can assemble TableCollection and TreeSequence after each merger
        #merged_tables = df2TreeTables(merged_edge_df,merged_node_df,total_length)
        #merged_tables.edges.squash() # squash sorts and combines "equivalent" adjacent edges
        #merged_ts = merged_tables.tree_sequence()
    
    # Check to make sure all child node times are below parent times 
    #check_time_constraints(merged_edge_df,merged_node_df)

    # Check to make sure each child has only one parent over each genomic interval
    check_parent_child_intervals(merged_edge_df,merged_node_df)

    # Fix any time constraint violations BEFORE creating TreeSequence
    # (tskit requires time[parent] > time[child] for all edges)
    merged_node_df = fix_time_constraints(merged_edge_df, merged_node_df)

    # Create initial TreeSequence with retry logic for time constraint issues
    for retry in range(3):
        merged_tables = df2TreeTables(merged_edge_df, merged_node_df, total_length)
        merged_tables.sort()  # Sort after time fixes to ensure proper edge ordering
        merged_tables.edges.squash()  # squash combines "equivalent" adjacent edges
        merged_tables.sort()  # Re-sort after squash to ensure proper ordering
        try:
            merged_ts = merged_tables.tree_sequence()
            break
        except Exception as e:
            if retry < 2:
                logging.warning(f"Initial TreeSequence creation failed (attempt {retry + 1}): {e}")
                logging.info("Attempting additional time constraint fixes...")
                # Fix time constraints on the original dataframes with larger epsilon
                merged_node_df = fix_time_constraints(merged_edge_df, merged_node_df, epsilon=1e-5 * (retry + 2))
            else:
                raise

    if not run_deep_checks:
        logging.info("Skipping optional post/pre-order checks - returning validated TreeSequence")
        return merged_ts

    # Work with TableCollection for checking instead of TreeSequence b/c TS are not mutable
    tables = merged_ts.dump_tables() # return copy of tables we'll work with
    edges_df, nodes_df = treeTables2df(tables)

    # Run post-order traversal checking child-parent relationships
    nodes_df, edges_df = postorder_check(edges_df,nodes_df,tip_count)

    # Run pre-order traversal checking parent-child relationships
    nodes_df, edges_df = preorder_check(edges_df,nodes_df,tip_count)

    # Fix any time constraint violations that may have been introduced by post/pre-order checks
    nodes_df = fix_time_constraints(edges_df, nodes_df)

    # Convert back to tskit tables with retry logic for time constraint issues
    max_retries = 3
    for retry in range(max_retries):
        edges_df_clean = edges_df.drop_duplicates()  # need to drop dups or squash will throw conflicting child/parent error
        merged_tables = df2TreeTables(edges_df_clean, nodes_df, total_length)
        merged_tables.sort()  # Sort after time fixes to ensure proper edge ordering
        merged_tables.edges.squash()  # squash combines "equivalent" adjacent edges
        merged_tables.sort()  # Re-sort after squash

        try:
            merged_ts = merged_tables.tree_sequence()
            return merged_ts
        except Exception as e:
            if retry < max_retries - 1:
                logging.warning(f"TreeSequence creation failed (attempt {retry + 1}): {e}")
                logging.info("Attempting additional time constraint fixes...")
                # Fix time constraints on the edges/nodes with larger epsilon
                nodes_df = fix_time_constraints(edges_df_clean, nodes_df, epsilon=1e-5 * (retry + 2))
            else:
                raise

    return merged_ts


def postorder_check(edges_df,nodes_df,tip_count):

    """
        Run postorder ARG check making sure all nodes have one and only one parent 
        Adds additional "hidden" nodes required to have proper TreeSequence
    """
    
    logging.info("Post-order ARG traversal checking child-parent relationships")   
     
    # Post-order traversal: length of nodes_df can change while iterating due to adding nodes 
    nd_idx = 0
    while nd_idx < len(nodes_df.index):
        
        #print("Current node: " + str(nd_idx))
        
        # Get parents of current node
        nd_parents = list(set(edges_df.loc[edges_df['child'] == nd_idx, 'parent'].tolist()))
        
        #print("Parents: ", nd_parents)
        #if nd_idx == 28:
            #print()
        
        # Add necessary nodes if node has more than one parent in ARG
        if len(nd_parents) > 1:
            
            # Determine if parents are coalescent or recombination nodes
            parent_types = [nodes_df.at[x,'flags'] for x in nd_parents]
            #coal_parents = [y for x,y in enumerate(nd_parents) if parent_types[x] == 0] # not used
            recomb_parents = [y for x,y in enumerate(nd_parents) if is_recombinant(parent_types[x])]
            
            # Determine order of parents by their node times and get the most recent parent
            parent_times = [nodes_df.at[x,'time'] for x in nd_parents]
            mrp = nd_parents[np.argmin(parent_times)] # most recent parent
            mrp_type = nodes_df.at[mrp,'flags']
            
            if is_recombinant(mrp_type): # recomb event

                if len(recomb_parents) > 2:
                    logging.error('Warning: node has more than two recombination node parents')

                # Check if we have at least 2 recombination parents
                if len(recomb_parents) < 2:
                    logging.warning(f'Node {nd_idx} has recomb parent but fewer than 2 recomb_parents ({len(recomb_parents)}). Skipping.')
                    nd_idx += 1
                    continue

                # Find recombinant parents
                recomb_parent_edges_1 = edges_df.loc[(edges_df['parent'] == recomb_parents[0]) & (edges_df['child'] == nd_idx)]
                recomb_parent_edges_2 = edges_df.loc[(edges_df['parent'] == recomb_parents[1]) & (edges_df['child'] == nd_idx)]
                if recomb_parent_edges_1.left.min() < recomb_parent_edges_2.left.min():
                    left_recomb_parent = recomb_parents[0]
                    left_recomb_edge = recomb_parent_edges_1
                    right_recomb_parent = recomb_parents[1]
                elif recomb_parent_edges_1.left.min() > recomb_parent_edges_2.left.min(): # replace with genome length param
                    left_recomb_parent = recomb_parents[1]
                    left_recomb_edge = recomb_parent_edges_2
                    right_recomb_parent = recomb_parents[0]
                rec_breakpoint = left_recomb_edge['right'].values[0]
                
                # Split edges missing recombination event by adding recombination node between parent and child
                deeper_parents = copy.deepcopy(nd_parents)
                deeper_parents.remove(left_recomb_parent)
                deeper_parents.remove(right_recomb_parent)
                
                # Check if adding more recent rec node between node and deeper parents createss a conflicting parent-child edge
                # Current code cannot handle this condition
                conflict = check_conflicting_edges(edges_df,deeper_parents,left_recomb_parent,nd_idx)
                if conflict:
                    logging.error("Adding left recombinant parent conflicts with another parent-child relationship")
                conflict = check_conflicting_edges(edges_df,deeper_parents,right_recomb_parent,nd_idx)
                if conflict:
                    logging.error("Adding right recombinant parent conflicts with another parent-child relationship")
                
                # Add left/right recomb parent to all edges between parent and current node
                for parent_nd in deeper_parents: # should be nd_parent with recomb_parents removed
                    edges_df = split_edge_on_rec(edges_df,parent_nd,nd_idx,left_recomb_parent,right_recomb_parent,rec_breakpoint)
                    
            elif mrp_type == 0: # coalescent event
                
                # Find parents deeper in ARG than most recent parent (mrp)
                deeper_parents = copy.deepcopy(nd_parents)
                deeper_parents.remove(mrp)
                recent_parent = mrp #coal_parents[np.argmin(coal_parent_times)]
                
                # Check if adding more recent parent between node and deeper parent creates a conflicting parent-child edge
                conflict = check_conflicting_edges(edges_df,deeper_parents,recent_parent,nd_idx)
                if conflict:
                    
                    logging.debug("Found conflict in parent-child relations: need to add additional recombination node")
                    
                    # Find recomb breakpoint by extent of parent-child relationships  
                    child_recent_parent_edges = edges_df.loc[(edges_df['parent'] == recent_parent) & (edges_df['child'] == nd_idx)]
                    child_deeper_parent_edges = edges_df.loc[(edges_df['parent'] == deeper_parents[0]) & (edges_df['child'] == nd_idx)]
                    if child_recent_parent_edges.left.min() < child_deeper_parent_edges.left.min():
                        rec_breakpoint = child_recent_parent_edges.right.max() # if left of conflicting edges
                    elif child_recent_parent_edges.left.min() > child_deeper_parent_edges.left.min(): # replace with genome length param
                        rec_breakpoint = child_recent_parent_edges.left.min() # if right of conflicting edges
                    else:
                        # Not sure if this ever happens
                        logging.debug('Could not localize recomb event based on child-recent_parent start/end')
                    
                    # Add two addtional hidden rec nodes to nodes_df
                    time = nodes_df.at[nd_idx,'time'] + (nodes_df.at[recent_parent,'time'] - nodes_df.at[nd_idx,'time'])/2 # can just pick a random time between parent and child
                    new_rec_node = {'flags': RECOMB_FLAG, 'population': -1, 'individual': -1, 'time':time, 'metadata':time} # add extra edge for old parent and split node
                    nodes_df = pd.concat([nodes_df, pd.DataFrame([new_rec_node])], ignore_index=True)
                    left_recomb_parent = len(nodes_df.index) - 1
                    nodes_df = pd.concat([nodes_df, pd.DataFrame([new_rec_node])], ignore_index=True)
                    right_recomb_parent = len(nodes_df.index) - 1
                    deeper_parents.append(recent_parent) # need to include recent parent
                    for parent_nd in deeper_parents:
                        edges_df = split_edge_on_rec(edges_df,parent_nd,nd_idx,left_recomb_parent,right_recomb_parent,rec_breakpoint)
                        
                    # Resort nodes_df in chronological order an re-index parents/children in edges_df
                    nodes_df, edges_df = resort_dfs(tip_count, nodes_df, edges_df)
                
                else:
                    
                    # Add more recent_parent to all edges between parent and child node
                    for parent_nd in deeper_parents:
                        # Split all edges with parent and child node into two edges with recent_parent between them
                        edges_df = split_edge(edges_df,parent_nd,recent_parent,nd_idx)
        
            # Check if we can assemble TalbeCollection and TreeSequence after each merger
            # edges_df.drop_duplicates(inplace=True) # need to drop dups or squash will throw conflicting child/parent error
            # updated_tables = df2TreeTables(edges_df,nodes_df,1000)
            # updated_tables.edges.squash() # squash sorts and combines "equivalent" adjacent edges
            # updated_ts = updated_tables.tree_sequence()            
            # for tree in updated_ts.trees():
            #     print("-" * 20)
            #     print("tree {}: interval = {}".format(tree.index, tree.interval))
            #     print(tree.draw(format="unicode"))
            
        nd_idx += 1
        
    return nodes_df, edges_df

def preorder_check(edges_df,nodes_df,tip_count):
    
    """
        Run pre-order ARG check making sure all nodes have no more than two children
        And that rec nodes have no more than one child.
        Adds additional "hidden" nodes required to have proper TreeSequence
        
        TODO: Never fully implemented. Works in "most" cases where we need to add a single node so that parent has single child across all local trees.
        But does not necessarily work in more complex cases where added node still has multiple children.
        Also in the future we should check if splitting edge on a new child creates a conflicting parent-child relationship in the ARG.
        If it does we likely need to add additional recombination nodes as we do for conflicting relationships in the post-order check.
        
    """
    
    logging.info("Pre-order ARG traversal checking parent-child relationships")   
    
    # Pre-order traversal: length of nodes_df can change while iterating due to adding nodes 
    nd_idx = len(nodes_df.index) - 1
    while nd_idx >= 0:
        
        #print("Current node: " + str(nd_idx))
        
        # Get children of current node
        nd_children = list(set(edges_df.loc[edges_df['parent'] == nd_idx, 'child'].tolist()))
        #print("Children: ", nd_children)
        
        # Get parent type (coalescent/recombination)
        parent_type = nodes_df.at[nd_idx,'flags']
        
        if is_recombinant(parent_type): # recomb event
            
            # Not currently accounted for
            if len(nd_children) > 1:
                logging.error('Warning: recombination node has too many children')
        
        elif parent_type == 0:
        
            if len(nd_children) > 2:
                
                logging.debug("Coalescent node has multiple children: need to add additional recombination node")
                
                child_edges = edges_df.loc[edges_df['parent'] == nd_idx]
                
                # Get left and right limits of inteveral over which parent has multiple children
                breakpoints = list(set(child_edges.left.values.tolist() + child_edges.right.values.tolist()))
                breakpoints.sort()
                interval_lefts = []
                interval_rights = []
                for bp_idx in range(len(breakpoints)-1):
                    start_loc = breakpoints[bp_idx]
                    end_loc = breakpoints[bp_idx+1]
                    interval_children = list(set(child_edges.loc[(child_edges['left'] <= start_loc) & (child_edges['right'] >= end_loc), 'child'].tolist()))
                    if len(interval_children) > 1:
                        interval_lefts.append(start_loc)
                        interval_rights.append(end_loc)
                        if len(interval_children) > 2:
                            # This should not happen and not sure how to fix it if it does
                            logging.error("WARNING: Coalescent node has more than two children in the same genomic interval")
                left_limit = min(interval_lefts)
                right_limit = max(interval_rights)
                
                # Find children of node that change between intervals
                changing_children = []
                for child in nd_children:
                    child_recent_parent_edges = edges_df.loc[(edges_df['parent'] == nd_idx) & (edges_df['child'] == child)]
                    child_left_limit = child_recent_parent_edges.left.min()
                    child_right_limit = child_recent_parent_edges.right.max()
                    if child_left_limit > left_limit or child_right_limit < right_limit:
                        changing_children.append(child)
                #print("Changing children: " + str(len(changing_children)))
                
                child_times = [nodes_df.at[x,'time'] for x in changing_children] 
                min_coal_time = max(child_times) #max(nodes_df.at[changing_children[0],'time'],nodes_df.at[changing_children[1],'time'])
                time = nodes_df.at[nd_idx,'time'] - (nodes_df.at[nd_idx,'time'] - min_coal_time)/2 # can just pick a random time between parent and child
                #time = nodes_df.at[nd_idx,'time'] - (nodes_df.at[nd_idx,'time'] - min_coal_time) * 0.01
                new_coal_node = {'flags': 0, 'population': -1, 'individual': -1, 'time':time, 'metadata':time} # add extra edge for old parent and split node
                nodes_df = pd.concat([nodes_df, pd.DataFrame([new_coal_node])], ignore_index=True)
                new_node_index = len(nodes_df.index) - 1
                
                for child_nd in changing_children:
                    "Split edge with deeper_parent and child node into two edges"
                    edges_df = split_edge(edges_df,nd_idx,new_node_index,child_nd)
                
                # Add recombination event if necessary -- never implemented
                # Find recomb breakpoint by extent of parent-child relationships  
                # child1_edges = edges_df.loc[(edges_df['parent'] == nd_idx) & (edges_df['child'] == changing_children[0])]
                # child2_edges = edges_df.loc[(edges_df['parent'] == nd_idx) & (edges_df['child'] == changing_children[1])]
                # if child1_edges.left.min() < child2_edges.left.min():
                #     rec_breakpoint = child1_edges.right.max() # if left of conflicting edges
                # elif child1_edges.left.min() > child2_edges.left.min(): # replace with genome length param
                #     rec_breakpoint = child1_edges.left.min() # if right of conflicting edges
                # else:
                #     # Not sure if this can ever happen
                #     print('Could not localize recomb event based on child-recent_parent start/end')
                
                # add two rec nodes to nodes_df
                # min_rec_time = max(nodes_df.at[changing_children[0],'time'],nodes_df.at[changing_children[1],'time'])
                # time = nodes_df.at[nd_idx,'time'] - (nodes_df.at[nd_idx,'time'] - min_rec_time)/2 # can just pick a random time between parent and child
                # new_rec_node = {'flags': RECOMB_FLAG, 'population': -1, 'individual': -1, 'time':time, 'metadata':time} # add extra edge for old parent and split node
                # nodes_df = nodes_df.append(new_rec_node, ignore_index = True)
                # left_recomb_parent = len(nodes_df.index) - 1
                # nodes_df = nodes_df.append(new_rec_node, ignore_index = True)
                # right_recomb_parent = len(nodes_df.index) - 1
                
                # for child_nd in changing_children:
                #     edges_df = split_edge_on_rec(edges_df,nd_idx,child_nd,left_recomb_parent,right_recomb_parent,rec_breakpoint)
                    
                # Resort nodes_df in chronological order an re-index parents/children in edges_df
                nodes_df, edges_df = resort_dfs(tip_count, nodes_df, edges_df)
                
        nd_idx -= 1
        
    return nodes_df, edges_df

def tree2nodesdf(
    tree,
    prev_node_df=pd.DataFrame(),
    tree_units=TREE_UNITS_SUBSTITUTIONS,
    clade_id_map=None,
    uid_bitmasks=None,
):

    """
        Converts tree into nodes dataframe compatible with ts.tables.nodes.
        Coalescent nodes are matched across adjacent segments first by exact
        ``(split_bitmask, age)`` and second (for ancestral coalescent events above
        a recombination/reassortment whose descendant set changed by the moved
        subtree) by exact coalescent timestamp among unused, taxon-overlapping
        coalescent nodes. Within-tree collisions and disjoint-clade merges are
        never permitted.
    """
    
    # Collect rows first to avoid concat-on-empty warnings and then build the DataFrame once
    node_rows = []
    
    # Encode bipartitions -- used for unique node ids
    tree.encode_bipartitions(suppress_unifurcations=False)
    
    # Calculate chronologically consistent node ages (preserving dated tip ages when dated)
    calc_consistent_node_ages(tree, tree_units=tree_units)
    
    # Set negative counter for unique recombination node ids and collision-free fresh IDs
    min_fresh_uid = 1 << max(1, len(tree.taxon_namespace) + 1)
    if not prev_node_df.empty:
        min_id = int(prev_node_df['unique_id'].min())
        recomb_id = min_id - 1 if min_id < 0 else -1
        next_fresh_uid = max(int(prev_node_df['unique_id'].max()), min_fresh_uid) + 1
        prev_sample_times = {
            int(uid): float(t)
            for uid, flg, t in zip(
                prev_node_df['unique_id'], prev_node_df['flags'], prev_node_df['time']
            )
            if int(flg) & SAMPLE_FLAG
        }
        prev_uid_times = {
            int(uid): float(t)
            for uid, t in zip(prev_node_df['unique_id'], prev_node_df['time'])
        }
        prev_coal_by_time = {}
        for uid, flg, t in zip(
            prev_node_df['unique_id'], prev_node_df['flags'], prev_node_df['time']
        ):
            if int(flg) == 0:
                prev_coal_by_time.setdefault(float(t), []).append(int(uid))
    else:
        recomb_id = -1
        next_fresh_uid = min_fresh_uid + 1
        prev_sample_times = {}
        prev_uid_times = {}
        prev_coal_by_time = {}

    if clade_id_map is None:
        clade_id_map = {}
    if uid_bitmasks is None:
        uid_bitmasks = {}
    used_in_this_tree = set()
    
    # Process each node in reverse chronological order
    for node in tree.ageorder_node_iter():
        
        children = list(node.child_nodes())
        bitmask = int(node.edge.split_bitmask)
        age = float(node.age)

        if len(children) == 0: # node is a sampled tip
            flags = SAMPLE_FLAG
            metadata = str(node.taxon.label)
            if bitmask in prev_sample_times:
                age = prev_sample_times[bitmask]
                node.age = age
            node_rows.append({'flags':flags, 'time':age, 'population':-1, 'metadata':metadata, 'unique_id':bitmask})
            node.unique_id = bitmask
            used_in_this_tree.add(bitmask)
        elif len(children) == 1: # node is recombination event
            flags = RECOMB_FLAG # recomb_flag
            node_rows.append({'flags':flags, 'time':age, 'population':-1, 'metadata':None, 'unique_id':recomb_id})
            node.unique_id = recomb_id
            used_in_this_tree.add(recomb_id)
            recomb_id -= 1 # decrement recombinant node unique id counter
        else: # Coalescent node
            flags = 0
            clade_key = (bitmask, age)
            matched_uid = None

            if clade_key in clade_id_map and clade_id_map[clade_key] not in used_in_this_tree:
                matched_uid = clade_id_map[clade_key]
            elif (
                bitmask in prev_uid_times
                and math.isclose(prev_uid_times[bitmask], age, rel_tol=1e-9, abs_tol=1e-12)
                and bitmask not in used_in_this_tree
            ):
                matched_uid = bitmask
                age = prev_uid_times[bitmask]
                node.age = age
            elif age > 0.0 and prev_coal_by_time:
                # Ancestral coalescent events above a recombination share the same
                # coalescent timestamp (up to ~1e-11 floating-point roundoff from
                # branch-length subtraction/re-summation) even though their clade
                # bitmask differs by the moved subtree. Match only against unused
                # coalescent nodes whose descendant taxa overlap (highest Jaccard).
                best_score = (0.0, 0)
                matched_time = None
                for prev_t, cand_uids in prev_coal_by_time.items():
                    if not math.isclose(prev_t, age, rel_tol=1e-9, abs_tol=1e-12):
                        continue
                    for cand_uid in cand_uids:
                        if cand_uid in used_in_this_tree:
                            continue
                        cand_mask = uid_bitmasks.get(cand_uid, cand_uid if cand_uid < min_fresh_uid else 0)
                        overlap = (cand_mask & bitmask).bit_count()
                        if overlap == 0:
                            continue
                        union = (cand_mask | bitmask).bit_count()
                        score = (overlap / union if union else 0.0, overlap)
                        if score > best_score:
                            best_score = score
                            matched_uid = cand_uid
                            matched_time = prev_t
                if matched_uid is not None and matched_time is not None:
                    age = matched_time
                    node.age = age

            if matched_uid is not None:
                unique_id = matched_uid
            elif bitmask not in prev_uid_times and bitmask not in used_in_this_tree:
                unique_id = bitmask
            else:
                unique_id = next_fresh_uid
                next_fresh_uid += 1

            clade_id_map[clade_key] = unique_id
            uid_bitmasks[unique_id] = uid_bitmasks.get(unique_id, 0) | bitmask
            prev_uid_times[unique_id] = age
            used_in_this_tree.add(unique_id)
                
            node_rows.append({'flags':flags, 'time':age, 'population':-1, 'metadata':None, 'unique_id':unique_id})
            node.unique_id = unique_id

    nodes_df = pd.DataFrame(node_rows, columns=['flags', 'time', 'population', 'metadata','unique_id'])

    return nodes_df, tree                 

def tree2edgedf(tree,left,right,id_dict):
    
    """
        Converts tree into edges dataframe compatible with ts.tables.edges.
    """   
    
    edge_rows = []
    for node in tree.ageorder_node_iter():
        children = list(node.child_nodes())
        parent_id = id_dict[node.unique_id]
        for child in children:
            child_id = id_dict[child.unique_id]
            edge_rows.append({'left':left, 'right':right, 'parent':parent_id, 'child':child_id, 'parent_unique_id':node.unique_id, 'child_unique_id':child.unique_id})
    edges_df = pd.DataFrame(edge_rows, columns=['left', 'right', 'parent', 'child','parent_unique_id','child_unique_id'])

    return edges_df     


def reindex_edgedf(edge_df,id_dict):
    
    """
        Reindex parent/child ids in edge table based on new id_dict
        id_dict maps unique_ids -> updated node ids
    """

    reindexed = edge_df.copy()
    try:
        reindexed['parent'] = [
            id_dict[int(unique_id)]
            for unique_id in reindexed['parent_unique_id']
        ]
        reindexed['child'] = [
            id_dict[int(unique_id)]
            for unique_id in reindexed['child_unique_id']
        ]
    except KeyError as e:
        raise KeyError(f"Could not reindex edge endpoint with unique_id {e}") from e

    return reindexed.astype({"parent": int, "child": int})


def df2TreeTables(edge_df,node_df,total_length):
    
    """
        Convert pandas dataframe to tskit tree tables
    """
    
    tables = tskit.TableCollection(total_length)
    for index, row in edge_df.iterrows():
        tables.edges.add_row(row['left'], row['right'], int(row['parent']), int(row['child']))  
    for index, row in node_df.iterrows():
        tables.nodes.add_row(flags=int(row['flags']), time=row['time'], population=int(row['population'])) 
        #tables.nodes.add_row(flags=int(row['flags']), time=row['time'], population=int(row['population']), metadata=row['metadata'])        
    tables.sort()
    
    return tables


def treeTables2df(tables):
    
    """
        Convert tskit tree tables to pandas dataframe
    """
    
    "As pandas dataframe"
    edges_dict = {'left':tables.edges.left,
                  'right':tables.edges.right,
                  'parent':tables.edges.parent,
                  'child':tables.edges.child}
    edges_df = pd.DataFrame.from_dict(edges_dict)
    
    nodes_dict = {'flags':tables.nodes.flags,
                  'population':tables.nodes.population,
                  'individual':tables.nodes.individual,
                  'time':tables.nodes.time,
                  'metadata':[None] * len(tables.nodes)}
    nodes_df = pd.DataFrame.from_dict(nodes_dict)
    
    return edges_df, nodes_df

def check_time_constraints(edge_df,node_df):

    """
        Check to make sure parent/child nodes are in chronological order in node/edge dfs
        TODO: Not currently used -- can remove in future
    """

    for index, row in edge_df.iterrows():
        parent = int(row['parent'])
        child = int(row['child'])
        parent_time = node_df.iloc[parent].time
        child_time = node_df.iloc[child].time
        if child_time > parent_time:
            print("WARNING: child node time is greater than parent node time for child " + str(child) + " and parent " + str(parent))


def fix_time_constraints(edge_df, node_df, epsilon=None):
    """
        Fix time constraint violations by adjusting parent node times while keeping
        paired recombinant parents synchronized at identical timestamps.
        tskit requires that time[parent] > time[child] for all edges.
    """

    node_df = node_df.reset_index(drop=True).copy()
    times = node_df['time'].to_numpy(dtype=float, copy=True)
    flags = node_df['flags'].to_numpy(dtype=np.int64, copy=False)
    eps = default_time_epsilon(times) if epsilon is None else float(epsilon)

    parent_to_children = {}
    child_to_recomb_parents = {}
    for parent, child in zip(edge_df['parent'], edge_df['child']):
        parent = int(parent)
        child = int(child)
        parent_to_children.setdefault(parent, set()).add(child)
        if is_recombinant(int(flags[parent])):
            child_to_recomb_parents.setdefault(child, set()).add(parent)

    twin_of = {}
    for rec_parents in child_to_recomb_parents.values():
        if len(rec_parents) == 2:
            p1, p2 = sorted(rec_parents)
            twin_of[p1] = p2
            twin_of[p2] = p1

    total_fixes = 0
    max_iterations = 200
    iteration = 0

    for iteration in range(max_iterations):
        violations_fixed = 0
        node_order = np.argsort(times, kind="mergesort")

        for node_idx in node_order:
            node_idx = int(node_idx)
            children = parent_to_children.get(node_idx)
            if not children:
                continue

            max_child_time = max(times[c] for c in children)
            if times[node_idx] <= max_child_time:
                new_parent_time = max_child_time + eps
                twin = twin_of.get(node_idx)
                if twin is not None:
                    synced = max(new_parent_time, times[twin])
                    times[node_idx] = synced
                    times[twin] = synced
                else:
                    times[node_idx] = new_parent_time
                violations_fixed += 1
                total_fixes += 1

        if violations_fixed == 0:
            break

    if violations_fixed > 0:
        logging.warning(f"Reached max iterations ({max_iterations}) while fixing time constraints. Some violations may remain.")
        unique_times = sorted(set(times.tolist()))
        time_map = {t: i * eps for i, t in enumerate(unique_times)}
        times = np.array([time_map[t] for t in times], dtype=float)
        logging.info("Applied strict time ordering as fallback")

    node_df['time'] = times
    if total_fixes > 0:
        logging.info(f"Fixed {total_fixes} time constraint violations in {iteration + 1} iteration(s)")

    return node_df

def check_parent_child_intervals(edge_df,node_df):
    
    """
        Check that each child only has one parent over each genomic interval
    """

    breakpoints = list(set(edge_df.left.values.tolist() + edge_df.right.values.tolist()))
    breakpoints.sort()
    for bp_idx in range(len(breakpoints)-1):
        start_loc = breakpoints[bp_idx]
        end_loc = breakpoints[bp_idx+1]
        for node_idx, node in node_df.iterrows(): 
            interval_parents = list(set(edge_df.loc[(edge_df['left'] <= start_loc) & (edge_df['right'] >= end_loc) & (edge_df['child'] == node_idx), 'parent'].tolist()))
            if len(interval_parents) > 1:
                logging.debug("Node " + str(node_idx) + "has more than two parents over interval: " + str(start_loc) + ":" + str(end_loc))


def split_edge(edges_df,parent_nd,split_nd,child_nd):
    
    """
        Split all edges in edges_df between parent_nd and child_nd by adding split_nd between them
    """
    
    edges_to_split = edges_df.loc[(edges_df['parent'] == parent_nd) & (edges_df['child'] == child_nd)]
    for edge_idx, edge in edges_to_split.iterrows(): 
    
        edges_df.loc[edge_idx,'parent'] = split_nd # replace old parent with split node
        new_parent_edge = {'left': edge.left, 'right': edge.right, 'parent': parent_nd, 'child': split_nd} # add extra edge for old parent and split node
        edges_df = pd.concat([edges_df, pd.DataFrame([new_parent_edge])], ignore_index=True)

    edges_df = edges_df.astype({"parent": int, "child": int}) # wish we didn't have to do this!
    return edges_df

def split_edge_on_rec(edges_df,parent_nd,child_nd,left_recomb_parent,right_recomb_parent,rec_breakpoint):
    
    """
        Split all edges in edges_df between parent_nd and child_nd by adding additional recombinant node (split_nd) between them
        Whether left or right recombinant parent is used depends on whether edge is to left/right of breakpoint
    """
    
    edges_to_split = edges_df.loc[(edges_df['parent'] == parent_nd) & (edges_df['child'] == child_nd)]
    for edge_idx, edge in edges_to_split.iterrows(): 
    
        if edge.right <= rec_breakpoint:
            rec_node = left_recomb_parent
        else:
            rec_node = right_recomb_parent    
    
        edges_df.loc[edge_idx,'parent'] = rec_node # replace old parent with split node
        new_parent_edge = {'left': edge.left, 'right': edge.right, 'parent': parent_nd, 'child': rec_node} # add extra edge for old parent and split node
        edges_df = pd.concat([edges_df, pd.DataFrame([new_parent_edge])], ignore_index=True)

    edges_df = edges_df.astype({"parent": int, "child": int}) # wish we didn't have to do this!
    return edges_df

def check_conflicting_edges(edges_df,deeper_parents,recent_parent,child_nd):
    
    """
        Check if adding recent_parent creates a conflicting parent-child edge
        Such that the child has two parents in same genomic interval.
        If it does, then we need to add another recombination event to reconcile the difference
    """

    conflict = False
    for parent_nd in deeper_parents:
        edges_to_split = edges_df.loc[(edges_df['parent'] == parent_nd) & (edges_df['child'] == child_nd)]
        recent_parent_edges = edges_df.index[edges_df['child'] == recent_parent]
        for ed_idx, ed in edges_to_split.iterrows():
            for ped_idx in recent_parent_edges:
                overlap = test_overlap(edges_df,ed_idx,ped_idx)
                if overlap:
                    conflict = True
                    
    return conflict

def test_overlap(edges_df,idx1,idx2):
    
    """
        Test if the span of two edges overlap over any genomic interval
    """
    
    overlap = False
    if edges_df.at[idx1,'left'] <= edges_df.at[idx2,'left']:
        left_idx = idx1
        right_idx = idx2
    else:
        left_idx = idx2
        right_idx = idx1
    if edges_df.at[left_idx,'right'] > edges_df.at[right_idx,'left']: # if overlap
        overlap = True
        
    return overlap

def resort_dfs(tip_count, nodes_df, edges_df):
    
    """
        Resort nodes_df by time and then reindex parent/child nodes in edges_df 
        But do not sort tip nodes or else tip taxon labels will change
    """

    tip_nodes_df = nodes_df.iloc[0:tip_count]
    sorted_nodes_df = nodes_df.iloc[tip_count:len(nodes_df.index)]
    sorted_nodes_df = sorted_nodes_df.sort_values('time', ignore_index=False)
    old_indexes = list(range(tip_count)) + sorted_nodes_df.index.tolist()
    nodes_df = pd.concat([tip_nodes_df, sorted_nodes_df], ignore_index=True)
    id_dict = dict(zip(old_indexes, nodes_df.index))
    for index, row in edges_df.iterrows():
        edges_df.loc[index,'parent'] = id_dict[row.parent]
        edges_df.loc[index,'child'] = id_dict[row.child]
    
    return nodes_df, edges_df
