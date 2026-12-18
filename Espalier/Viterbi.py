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
import logging

from Espalier.Utils import resolve_rng

def viterbi(tree_trellis, trans_probs, like_array, log_trans=False):
    
    """
        
        Viterbi algorithm to select a most likely tree path from trellis of candidate trees.
        Tree path is the maximum a posterior (MAP) path given the sequence data and trans probs provided.
        
        Parameters:     
           tree_trellis (list): list of TreeLists containting candidate tree states for each genomic region
           trans_probs (3D array-like): transition probabilities (or log-probabilities when log_trans=True) where entry n,i,j contains prob of transitioning from tree i in region n-1 to tree j in region n
           like_array (2D array-like): sequence likelihoods where entry n,i gives likelihood of sequence data in region n given tree i  
           log_trans (bool): if True, trans_probs already contains log transition probabilities (prevents float64 underflow at large rSPR distances).
           
        Returns:     
           tree_path (list): selected tree path
           opt (list): integer-valued indexes of trees in tree path
    """
    
    logging.info("Running Viterbi algorithm")
    
    segments = len(tree_trellis) # i.e. genomic regions/intervals
    tree_states = [len(trees) for trees in tree_trellis]
    max_states = max(tree_states)
    state_probs = np.zeros((segments,max_states))
    path = np.zeros((segments,max_states)).astype(int) # pointers
    prior = [1.0]*tree_states[0]
    
    # Compute state probs for trees in region 0 based on priors 
    for st in range(tree_states[0]):
        state_probs[0][st] = np.log(prior[st]) + like_array[0][st] # always working on log scale
        path[0][st] = 0
        
    # Forward pass: computes prob of path ending in state st given trees observed up to region loc
    for loc in range(1, segments):
        for st in range(tree_states[loc]):
            probs = []
            for prev_st in range(tree_states[loc-1]):
                tp = float(trans_probs[loc][prev_st][st])
                if log_trans:
                    log_tp = tp
                else:
                    log_tp = np.log(tp) if tp > 0.0 else -np.inf
                probs.append(state_probs[loc-1][prev_st] + log_tp)
            path[loc][st] = int(np.argmax(probs))
            state_probs[loc][st] = max(probs) + like_array[loc][st]
    
    # Select most likely state/tree for final region 
    final_probs = state_probs[-1][:tree_states[-1]]
    best_st = int(np.argmax(final_probs))
    opt = []
    opt.append(best_st)
    max_prob = final_probs[best_st]
 
    # Backwards pass to select tree path based on pointers in path
    previous = best_st
    tree_path = []
    tree_path.append(tree_trellis[-1][best_st])
    for loc in range(segments - 2, -1, -1):
        previous = int(path[loc+1][previous])
        opt.append(previous)
        tree_path.append(tree_trellis[loc][previous])
    
    # Reverse tree_path and opt
    tree_path = list(reversed(tree_path))
    opt = list(reversed(opt))
    
    logging.info(
        'The path of trees is %s with a path likelihood of %s',
        ' '.join(str(int(idx)) for idx in opt),
        max_prob,
    )
    
    return tree_path, opt


def _logsumexp(log_vals):
    """Return log(sum(exp(log_vals))) stably without overflow or underflow."""
    arr = np.asarray(log_vals, dtype=float)
    if arr.size == 0:
        return -np.inf
    finite_mask = np.isfinite(arr)
    if not np.any(finite_mask):
        return -np.inf
    max_val = float(np.max(arr[finite_mask]))
    shifted = np.where(finite_mask, arr - max_val, -np.inf)
    total = float(np.sum(np.exp(shifted)))
    if not np.isfinite(total) or total <= 0.0:
        return -np.inf
    return max_val + float(np.log(total))


def _norm_log_probs(log_probs):
    """
        Normalize array of log probabilities using standard log-sum-exp shifting.
        Shifts by the maximum finite log probability so exponentials stay in [0, 1]
        and never overflow to inf/inf = NaN. Falls back to uniform if all entries
        are non-finite or sum to zero.
    """
    arr = np.asarray(log_probs, dtype=float)
    n = arr.size
    if n == 0:
        return arr
    finite_mask = np.isfinite(arr)
    if not np.any(finite_mask):
        return np.full(n, 1.0 / n, dtype=float)
    max_lp = float(np.max(arr[finite_mask]))
    shifted = np.where(finite_mask, arr - max_lp, -np.inf)
    probs = np.exp(shifted)
    total = float(np.sum(probs))
    if not np.isfinite(total) or total <= 0.0:
        return np.full(n, 1.0 / n, dtype=float)
    return probs / total


def _log_norm_probs(log_probs):
    """Return log of normalized probabilities, preserving finite tail log-ratios."""
    arr = np.asarray(log_probs, dtype=float)
    n = arr.size
    if n == 0:
        return arr
    log_z = _logsumexp(arr)
    if not np.isfinite(log_z):
        return np.full(n, -np.log(n), dtype=float)
    return np.where(np.isfinite(arr), arr - log_z, -np.inf)


def forward_back(tree_trellis, trans_probs, like_array, rng=None, log_trans=False):
    
    """
        
        Run forward-backwards algorithm to sample a tree path from trellis of candidate trees.
        Unlike in Viterbi algorithm, trees are sampled probabilistically based on the path probs.
        Note: to prevent numerical overflow/underflow in path probs we normalize in log-space.
        
        Parameters:     
           tree_trellis (list): list of TreeLists containting candidate tree states for each genomic region
           trans_probs (3D array-like): transition probabilities (or log-probabilities when log_trans=True) where entry n,i,j contains prob of transitioning from tree i in region n-1 to tree j in region n
           like_array (2D array-like): sequence likelihoods where entry n,i gives likelihood of sequence data in region n given tree i  
           rng (numpy.random.Generator): generator used to sample states. Defaults to the
               seeded generator from Utils so a sampled path is reproducible.
           log_trans (bool): if True, trans_probs already contains log transition probabilities.
           
        Returns:     
           tree_path (list): sampled tree path
    """
    
    rng = resolve_rng(rng)
    
    segments = len(tree_trellis)
    tree_states = [len(trees) for trees in tree_trellis]
    max_states = max(tree_states)
    state_probs = np.zeros((segments, max_states))
    log_state_probs_norm = np.full((segments, max_states), -np.inf, dtype=float)
    prior = [1.0]*tree_states[0]
    
    # Compute state probs for tree states in region 0 based on priors
    log_state_probs = []
    for st in range(tree_states[0]):
        log_prior = np.log(prior[st]) if prior[st] > 0.0 else -np.inf
        log_state_probs.append(log_prior + like_array[0][st]) # always working on log scale
    
    # Normalize (log) probs
    norm_probs = _norm_log_probs(log_state_probs)
    log_norm = _log_norm_probs(log_state_probs)
    for st in range(tree_states[0]):
        state_probs[0][st] = norm_probs[st]
        log_state_probs_norm[0][st] = log_norm[st]
    
    # Run forward pass
    for loc in range(1, segments):
        
        # Compute forward probs in log-space so extreme logL spreads or tiny
        # transition probabilities never underflow psum to 0 or produce NaN.
        log_state_probs = []
        for st in range(tree_states[loc]):
            log_terms = np.empty(tree_states[loc-1], dtype=float)
            for prev_st in range(tree_states[loc-1]):
                tp = float(trans_probs[loc][prev_st][st])
                prev_lp = log_state_probs_norm[loc-1][prev_st]
                if not np.isfinite(prev_lp):
                    log_terms[prev_st] = -np.inf
                elif log_trans:
                    log_terms[prev_st] = prev_lp + tp if np.isfinite(tp) else -np.inf
                elif tp > 0.0:
                    log_terms[prev_st] = prev_lp + np.log(tp)
                else:
                    log_terms[prev_st] = -np.inf
            log_psum = _logsumexp(log_terms)
            if np.isfinite(log_psum):
                log_state_probs.append(log_psum + like_array[loc][st])
            else:
                log_state_probs.append(-np.inf)
        
        # Normalize (log) probs 
        norm_probs = _norm_log_probs(log_state_probs)
        log_norm = _log_norm_probs(log_state_probs)
        for st in range(tree_states[loc]):
            state_probs[loc][st] = norm_probs[st]
            log_state_probs_norm[loc][st] = log_norm[st]
    
    # Randomly sample state/tree for final loc proportional to probs
    final_probs = state_probs[-1][:tree_states[-1]]
    final_sum = float(np.sum(final_probs))
    if not np.isfinite(final_sum) or final_sum <= 0.0:
        final_probs = np.full(tree_states[-1], 1.0 / tree_states[-1], dtype=float)
    else:
        final_probs = final_probs / final_sum
    chosen_st = int(rng.choice(list(range(tree_states[-1])), 1, p=final_probs)[0])
    opt = []
    opt.append(chosen_st)
 
    # Backward pass
    previous = chosen_st
    tree_path = []
    back_prob = like_array[-1][chosen_st] # these are on a log scale
    tree_path.append(tree_trellis[-1][chosen_st])
    for loc in range(segments - 2, -1, -1):
        log_weights = np.empty(tree_states[loc], dtype=float)
        for st in range(tree_states[loc]):
            tp = float(trans_probs[loc+1][st][previous])
            st_lp = log_state_probs_norm[loc][st]
            if not np.isfinite(st_lp):
                log_weights[st] = -np.inf
            elif log_trans:
                log_weights[st] = st_lp + tp if np.isfinite(tp) else -np.inf
            elif tp > 0.0:
                log_weights[st] = st_lp + np.log(tp)
            else:
                log_weights[st] = -np.inf
        if np.any(np.isfinite(log_weights)):
            W = _norm_log_probs(log_weights)
        else:
            fallback = state_probs[loc][:tree_states[loc]]
            fsum = float(np.sum(fallback))
            if np.isfinite(fsum) and fsum > 0.0:
                W = fallback / fsum
            else:
                W = np.full(tree_states[loc], 1.0 / tree_states[loc], dtype=float)
        k = int(rng.choice(list(range(tree_states[loc])), 1, p=W)[0])
        tprob = float(trans_probs[loc+1][k][previous])
        previous = k
        if log_trans:
            log_tprob = tprob
        else:
            log_tprob = np.log(tprob) if tprob > 0.0 else -np.inf
        back_prob += like_array[loc][previous] + log_tprob
        opt.append(previous)
        tree_path.append(tree_trellis[loc][previous])
    
    logging.info(
        'The path of sampled trees is %s with a max path likelihood of %s',
        ' '.join(str(int(idx)) for idx in reversed(opt)),
        back_prob,
    )
    
    return list(reversed(tree_path))

