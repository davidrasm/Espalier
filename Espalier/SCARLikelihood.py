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

import math
from types import SimpleNamespace

import numpy as np
from scipy.linalg import expm
from scipy.optimize import OptimizeResult

from Espalier.ARGNodeTypes import (
    classify_node_flags,
    get_edges_child,
    get_edges_left,
    get_edges_parent,
    get_edges_right,
    get_nodes_flags,
    get_nodes_population,
    get_nodes_time,
    pair_recombination_events_from_arrays,
)


def _merge_intervals(intervals):
    ordered = [(float(left), float(right)) for left, right in intervals if float(right) > float(left)]
    if not ordered:
        return ()
    ordered.sort()
    merged = [ordered[0]]
    for left, right in ordered[1:]:
        prev_left, prev_right = merged[-1]
        if left <= prev_right:
            merged[-1] = (prev_left, max(prev_right, right))
        else:
            merged.append((left, right))
    return tuple(merged)


class SCAR(object):

    """
        Model class for the structured coalescent with ancestral recombination (SCAR)
        Ancestral states can be given (known) or marginalized over (unknown).
        This version relaxes rules about the ARG:
        Specifically coal nodes need not be strictly bifurcating and can have any number of children.
        But all children must have one and only one parent.
    """

    rate_model_name = "uniform_site"
    rate_units = "per_site_per_generation"
    rate_display_units = "per site per generation"

    def __init__(self, rec_rate, M, Ne, genome_length, **kwargs):
        '''
            Parameters:
                rec_rate (float): recombination rate per lineage per site
                M (2D list/array): migration rates (forward-time) between subpopulations
                Ne (1D list/array): effective population size of each subpopulation
                genome_length (int): total length of genome

            Optional keyword arguments:
                bounds (tuple): lower and upper bounds on estimated parameter given as (lower,upper)
                dt_step (float): integration time step used when marginalizing multi-deme lineage states
                known_ancestral_states (boolean): ancestral states need to be given in tree series (ts) if True
        '''

        # Model params
        self.rec_rate = rec_rate
        self.M = np.transpose(np.array(M, dtype=float))  # transpose to get reverse time matrix
        self.Ne = np.array(Ne, dtype=float)
        self.genome_length = genome_length

        # Likelihood calculation params
        self.bounds = kwargs.get('bounds', (0.0, np.inf))
        self.dt_step = kwargs.get('dt_step', 0.1)
        self.known_ancestral_states = kwargs.get('known_ancestral_states', False)
        self.last_opt_result = None
        self.last_rate_estimate_status = None
        self.last_likelihood_diagnostics = None
        self.last_recomb_exposure = None

    @staticmethod
    def _build_edge_index(ts):
        """Pre-index edges in one O(E) pass to avoid O(N*E) array scans."""
        children_arr = np.asarray(get_edges_child(ts))
        parents_arr = np.asarray(get_edges_parent(ts))
        lefts_arr = np.asarray(get_edges_left(ts), dtype=float)
        rights_arr = np.asarray(get_edges_right(ts), dtype=float)

        children_by_parent = {}
        parents_by_child = {}
        intervals_by_child = {}
        intervals_by_edge = {}

        for parent, child, left, right in zip(parents_arr, children_arr, lefts_arr, rights_arr):
            p = int(parent)
            c = int(child)
            l_val = float(left)
            r_val = float(right)
            children_by_parent.setdefault(p, set()).add(c)
            parents_by_child.setdefault(c, set()).add(p)
            intervals_by_child.setdefault(c, []).append((l_val, r_val))
            intervals_by_edge.setdefault((c, p), []).append((l_val, r_val))

        return (
            children_by_parent,
            parents_by_child,
            intervals_by_child,
            intervals_by_edge,
            children_arr,
            rights_arr,
            lefts_arr,
        )

    def _opportunities_from_intervals(self, intervals):
        if not intervals:
            return 0
        if len(intervals) == 1:
            left, right = intervals[0]
            return max(0.0, float(right) - float(left) - 1.0)
        low = min(left for left, _ in intervals)
        high = max(right for _, right in intervals)
        return max(0.0, float(high) - float(low) - 1.0)

    def _recomb_event_opportunities(self, child, left_parent, right_parent, child_links, intervals_by_edge):
        """Return effective opportunity count entering the recombination event density."""
        return child_links

    def compute_neg_log_like(self, rec_rate, ts):
        """
            Compute the negative log likelihood of ARG in TreeSequence under the SCAR model.

            Parameters:
                rec_rate (float): recombination rate per site (or per boundary in BoundarySCAR)
                ts (tskit.TreeSequence): ARG encoded as a TreeSequence object
        """

        self.last_likelihood_diagnostics = {
            "status": "running",
            "rate": float(rec_rate),
            "observed_recombination_events": 0,
            "zero_recomb_opportunity_events": 0,
            "recomb_exposure": 0.0,
            "rate_identifiable": False,
            "first_nonfinite_event": None,
        }

        if rec_rate < 0 or not np.isfinite(rec_rate):
            self._record_nonfinite_likelihood(
                reason="invalid_rate",
                order_idx=None,
                node_id=None,
                event=None,
                event_type=None,
                event_prob=None,
            )
            return np.inf

        pops = ts.num_populations
        if pops == 0:  # we never assigned populations
            pops = 1

        # Transition rate matrix for migration
        Q = self.M - np.diag(np.sum(self.M, axis=1))
        zero_migration = (pops == 1) or bool(np.all(Q == 0.0))
        use_exact_interval = bool(self.known_ancestral_states) or zero_migration
        use_fast_opportunity = (
            type(self)._get_line_recomb_opportunities is SCAR._get_line_recomb_opportunities
            or type(self)._get_line_recomb_opportunities is BoundarySCAR._get_line_recomb_opportunities
        )

        # Pre-index edges once in O(E)
        (
            children_by_parent,
            parents_by_child,
            intervals_by_child,
            intervals_by_edge,
            children,
            rights,
            lefts,
        ) = self._build_edge_index(ts)

        node_flags = np.asarray(get_nodes_flags(ts))
        node_times = np.asarray(get_nodes_time(ts), dtype=float)
        populations = np.asarray(get_nodes_population(ts))
        parents_arr = np.asarray(get_edges_parent(ts))

        # Pre-pair recombinant events using the same multi-breakpoint equal-time
        # twin pairing as ARGNodeTypes.summarize_recombination_events so event
        # counts and per-timestamp lineage splits agree on multi-segment ARGs.
        recomb_summary = pair_recombination_events_from_arrays(
            node_flags,
            node_times,
            children,
            parents_arr,
            lefts,
            rights,
        )
        paired_event_by_parent = {}
        for ev in recomb_summary["events"]:
            for p_id in ev["parents"]:
                paired_event_by_parent[int(p_id)] = ev

        # Maximum parent time for each node: a lineage has no ancestral edges
        # (and cannot undergo further coalescent/recombination waiting) once the
        # sweep reaches or passes the time of its oldest parent edge.
        max_parent_time = {}
        for child_id, pset in parents_by_child.items():
            max_parent_time[child_id] = max(float(node_times[p]) for p in pset)

        def get_line_opp(line_id):
            if use_fast_opportunity:
                return self._opportunities_from_intervals(intervals_by_child.get(line_id, ()))
            return self._get_line_recomb_opportunities(line_id, children, rights, lefts)

        def get_opp_for_intervals(line_id, intervals):
            if use_fast_opportunity:
                return self._opportunities_from_intervals(intervals)
            if not intervals:
                return 0
            rem_lefts = np.array([iv[0] for iv in intervals], dtype=float)
            rem_rights = np.array([iv[1] for iv in intervals], dtype=float)
            rem_children = np.full(len(intervals), line_id)
            return self._get_line_recomb_opportunities(line_id, rem_children, rem_rights, rem_lefts)

        consumed_parents_by_child = {}
        handled_recomb_nodes = set()
        visited_nodes = set()

        def remaining_parents(child_id):
            all_p = parents_by_child.get(child_id)
            if not all_p:
                return ()
            consumed = consumed_parents_by_child.get(child_id)
            if not consumed:
                return tuple(all_p)
            return tuple(p for p in all_p if p not in consumed)

        def remaining_intervals(child_id):
            rem_p = remaining_parents(child_id)
            if not rem_p:
                return ()
            ivs = []
            for p in rem_p:
                ivs.extend(intervals_by_edge.get((child_id, p), ()))
            return ivs

        def has_unhandled_parents(child_id, current_time):
            rem_p = remaining_parents(child_id)
            if not rem_p:
                return False
            return any(
                float(node_times[p]) > current_time or p not in visited_nodes
                for p in rem_p
            )

        # Active lineage structures
        active_lines = []
        active_pos = {}
        active_rec_links = []
        line_state_probs = []
        total_active_links = 0.0
        log_like = 0.0

        def add_active(line_id, links_val, state_vec):
            nonlocal total_active_links
            active_pos[line_id] = len(active_lines)
            active_lines.append(line_id)
            links_f = float(links_val)
            active_rec_links.append(links_f)
            line_state_probs.append(state_vec)
            total_active_links += links_f

        def update_active_links(pos, new_links_val):
            nonlocal total_active_links
            links_f = float(new_links_val)
            total_active_links += links_f - active_rec_links[pos]
            active_rec_links[pos] = links_f

        def replace_active(pos, new_line_id, new_links_val, new_state_vec):
            nonlocal total_active_links
            old_line_id = active_lines[pos]
            del active_pos[old_line_id]
            active_lines[pos] = new_line_id
            active_pos[new_line_id] = pos
            links_f = float(new_links_val)
            total_active_links += links_f - active_rec_links[pos]
            active_rec_links[pos] = links_f
            line_state_probs[pos] = new_state_vec

        def remove_active_positions(positions):
            nonlocal total_active_links
            for pos in sorted(positions, reverse=True):
                old_line_id = active_lines[pos]
                del active_pos[old_line_id]
                total_active_links -= active_rec_links[pos]
                last_idx = len(active_lines) - 1
                if pos != last_idx:
                    moved_id = active_lines[last_idx]
                    active_lines[pos] = moved_id
                    active_rec_links[pos] = active_rec_links[last_idx]
                    line_state_probs[pos] = line_state_probs[last_idx]
                    active_pos[moved_id] = pos
                active_lines.pop()
                active_rec_links.pop()
                line_state_probs.pop()

        # Cache expm(Q * dt_step) for multi-deme Euler steps
        cached_step_expm = None if use_exact_interval else expm(Q * self.dt_step)
        inv_Ne = 1.0 / self.Ne

        node_order = np.lexsort((np.arange(len(node_times)), node_times))
        n_nodes = len(node_order)

        for order_idx, raw_idx in enumerate(node_order):
            idx = int(raw_idx)
            visited_nodes.add(idx)
            event_time = float(node_times[idx])
            if order_idx + 1 < n_nodes:
                next_time = float(node_times[int(node_order[order_idx + 1])])
            else:
                next_time = event_time
            t_elapsed = next_time - event_time

            event_flag = int(node_flags[idx])
            event_pop = int(populations[idx])
            event_type = classify_node_flags(event_flag)

            event_prob = 1.0
            log_no_coal = 0.0
            log_no_mig = 0.0
            log_no_recomb = 0.0

            if event_type == 'sample':
                state_probs = np.zeros(pops, dtype=float)
                state_probs[0 if event_pop == -1 else event_pop] = 1.0
                add_active(idx, get_line_opp(idx), state_probs)

            elif event_type == 'coalescent':
                raw_children = children_by_parent.get(idx)
                active_children = [c for c in raw_children if c in active_pos] if raw_children else []
                child_indexes = [active_pos[c] for c in active_children]

                if not child_indexes:
                    event_prob = 1.0
                else:
                    if pops == 1:
                        lambda_sum = float(inv_Ne.reshape(-1)[0])
                        event_prob = lambda_sum
                        parent_probs = np.ones(1, dtype=float)
                    else:
                        coal_probs = np.ones(pops, dtype=float)
                        for child_idx in child_indexes:
                            coal_probs *= line_state_probs[child_idx]
                        coal_probs = coal_probs * inv_Ne
                        lambda_sum = float(np.sum(coal_probs))
                        event_prob = lambda_sum
                        if self.known_ancestral_states:
                            parent_probs = np.zeros(pops, dtype=float)
                            parent_probs[0 if event_pop == -1 else event_pop] = 1.0
                        else:
                            parent_probs = coal_probs / lambda_sum if lambda_sum > 0.0 else coal_probs

                    retired_positions = []
                    for ch in active_children:
                        consumed_parents_by_child.setdefault(ch, set()).add(idx)
                        if has_unhandled_parents(ch, event_time):
                            update_active_links(
                                active_pos[ch],
                                get_opp_for_intervals(ch, remaining_intervals(ch)),
                            )
                        else:
                            retired_positions.append(active_pos[ch])

                    if retired_positions:
                        replace_active(retired_positions[0], idx, get_line_opp(idx), parent_probs)
                        if len(retired_positions) > 1:
                            remove_active_positions(retired_positions[1:])
                    else:
                        add_active(idx, get_line_opp(idx), parent_probs)

            elif event_type == 'hidden_coalescent':
                raw_children = children_by_parent.get(idx)
                active_coal = [c for c in raw_children if c in active_pos] if raw_children else []
                if len(active_coal) < 2:
                    event_prob = 1.0
                else:
                    c1_pos = active_pos[active_coal[0]]
                    c2_pos = active_pos[active_coal[1]]
                    if pops == 1:
                        lambda_sum = float(inv_Ne.reshape(-1)[0])
                        event_prob = lambda_sum
                        parent_probs = np.ones(1, dtype=float)
                    else:
                        coal_probs = (line_state_probs[c1_pos] * line_state_probs[c2_pos]) * inv_Ne
                        lambda_sum = float(np.sum(coal_probs))
                        event_prob = lambda_sum
                        if self.known_ancestral_states:
                            parent_probs = np.zeros(pops, dtype=float)
                            parent_probs[0 if event_pop == -1 else event_pop] = 1.0
                        else:
                            parent_probs = coal_probs / lambda_sum if lambda_sum > 0.0 else coal_probs

                    replace_active(c1_pos, idx, get_line_opp(idx), parent_probs)
                    remove_active_positions([c2_pos])

            elif event_type == 'recombination':
                if idx in handled_recomb_nodes:
                    event_prob = 1.0
                elif idx in paired_event_by_parent:
                    ev = paired_event_by_parent[idx]
                    p1, p2 = ev["parents"]
                    c1 = ev["parent_children"][p1]
                    c2 = ev["parent_children"][p2]

                    if c1 == c2:
                        child = c1
                        if child in active_pos:
                            child_pos = active_pos[child]
                            links = active_rec_links[child_pos]
                            effective_links = self._recomb_event_opportunities(
                                child, p1, p2, links, intervals_by_edge
                            )
                            self.last_likelihood_diagnostics["observed_recombination_events"] += 1
                            if effective_links <= 0:
                                self.last_likelihood_diagnostics["zero_recomb_opportunity_events"] += 1
                            event_prob = float(rec_rate) * float(effective_links)

                            if self.known_ancestral_states:
                                parent_probs = np.zeros(pops, dtype=float)
                                parent_probs[0 if event_pop == -1 else event_pop] = 1.0
                            else:
                                parent_probs = line_state_probs[child_pos].copy()

                            consumed = consumed_parents_by_child.setdefault(child, set())
                            consumed.add(p1)
                            consumed.add(p2)
                            handled_recomb_nodes.add(p1)
                            handled_recomb_nodes.add(p2)
                            visited_nodes.add(p1)
                            visited_nodes.add(p2)

                            if has_unhandled_parents(child, event_time):
                                update_active_links(
                                    child_pos,
                                    get_opp_for_intervals(child, remaining_intervals(child)),
                                )
                                add_active(p1, get_line_opp(p1), parent_probs)
                                add_active(p2, get_line_opp(p2), parent_probs.copy())
                            else:
                                replace_active(child_pos, p1, get_line_opp(p1), parent_probs)
                                add_active(p2, get_line_opp(p2), parent_probs.copy())
                        else:
                            event_prob = 1.0
                    else:
                        base_child = ev["child"]
                        c1_active = c1 in active_pos
                        c2_active = c2 in active_pos
                        if c1_active and c2_active:
                            pos1 = active_pos[c1]
                            pos2 = active_pos[c2]
                            left_iv = intervals_by_edge.get((c1, p1), ())
                            right_iv = intervals_by_edge.get((c2, p2), ())
                            combined_links = get_opp_for_intervals(
                                base_child, list(left_iv) + list(right_iv)
                            )
                            pair_edge_intervals = {
                                (base_child, p1): left_iv,
                                (base_child, p2): right_iv,
                            }
                            effective_links = self._recomb_event_opportunities(
                                base_child, p1, p2, combined_links, pair_edge_intervals
                            )
                            self.last_likelihood_diagnostics["observed_recombination_events"] += 1
                            if effective_links <= 0:
                                self.last_likelihood_diagnostics["zero_recomb_opportunity_events"] += 1
                            event_prob = float(rec_rate) * float(effective_links)

                            if self.known_ancestral_states:
                                probs1 = np.zeros(pops, dtype=float)
                                probs1[0 if event_pop == -1 else event_pop] = 1.0
                                probs2 = probs1.copy()
                            else:
                                probs1 = line_state_probs[pos1].copy()
                                probs2 = line_state_probs[pos2].copy()

                            consumed_parents_by_child.setdefault(c1, set()).add(p1)
                            consumed_parents_by_child.setdefault(c2, set()).add(p2)
                            handled_recomb_nodes.add(p1)
                            handled_recomb_nodes.add(p2)
                            visited_nodes.add(p1)
                            visited_nodes.add(p2)

                            for ch, par, probs in ((c1, p1, probs1), (c2, p2, probs2)):
                                ch_pos = active_pos[ch]
                                if has_unhandled_parents(ch, event_time):
                                    update_active_links(
                                        ch_pos,
                                        get_opp_for_intervals(ch, remaining_intervals(ch)),
                                    )
                                    add_active(par, get_line_opp(par), probs)
                                else:
                                    replace_active(ch_pos, par, get_line_opp(par), probs)
                        elif c1_active or c2_active:
                            ch, par = (c1, p1) if c1_active else (c2, p2)
                            ch_pos = active_pos[ch]
                            probs = line_state_probs[ch_pos].copy()
                            consumed_parents_by_child.setdefault(ch, set()).add(par)
                            handled_recomb_nodes.add(par)
                            visited_nodes.add(par)
                            if has_unhandled_parents(ch, event_time):
                                update_active_links(
                                    ch_pos,
                                    get_opp_for_intervals(ch, remaining_intervals(ch)),
                                )
                                add_active(par, get_line_opp(par), probs)
                            else:
                                replace_active(ch_pos, par, get_line_opp(par), probs)
                            event_prob = 1.0
                        else:
                            event_prob = 1.0
                else:
                    # Unpaired unary recombinant node: advance its edge cleanly without
                    # counting an event while preserving child if future parents remain.
                    raw_children = children_by_parent.get(idx)
                    child = next(iter(raw_children)) if raw_children and len(raw_children) == 1 else None
                    if child is not None and child in active_pos:
                        child_pos = active_pos[child]
                        parent_probs = line_state_probs[child_pos].copy()
                        consumed_parents_by_child.setdefault(child, set()).add(idx)
                        if has_unhandled_parents(child, event_time):
                            update_active_links(
                                child_pos,
                                get_opp_for_intervals(child, remaining_intervals(child)),
                            )
                            add_active(idx, get_line_opp(idx), parent_probs)
                        else:
                            replace_active(child_pos, idx, get_line_opp(idx), parent_probs)
                    event_prob = 1.0

            elif event_type == 'migration':
                raw_children = children_by_parent.get(idx)
                mig_child = next(iter(raw_children)) if raw_children else None
                if mig_child is None or mig_child not in active_pos:
                    event_prob = 1.0
                else:
                    curr_state = int(populations[mig_child])
                    new_state = event_pop
                    migrant_pos = active_pos[mig_child]
                    if self.known_ancestral_states:
                        new_probs = np.zeros(pops, dtype=float)
                        new_probs[new_state] = 1.0
                        replace_active(migrant_pos, idx, active_rec_links[migrant_pos], new_probs)
                        event_prob = float(self.M[curr_state][new_state])
                    else:
                        replace_active(
                            migrant_pos,
                            idx,
                            active_rec_links[migrant_pos],
                            line_state_probs[migrant_pos],
                        )
                        event_prob = 1.0

            # Retire any active lineages whose outgoing parent edges have all ended
            # at or before event_time (terminal marginal roots or lineages orphaned
            # by multi-parent/unpaired annotations), preventing phantom waiting exposure.
            if active_lines:
                expired_positions = [
                    pos for pos, line_id in enumerate(active_lines)
                    if max_parent_time.get(line_id, event_time) <= event_time
                    and not has_unhandled_parents(line_id, event_time)
                ]
                if expired_positions:
                    remove_active_positions(expired_positions)

            # Compute waiting-time log-probabilities over strictly positive intervals
            # (never skip short substitution-scale intervals with np.isclose atol=1e-8).
            if t_elapsed > 0.0:
                if use_exact_interval:
                    if pops == 1:
                        n_active = float(len(active_lines))
                        pairs_val = max(0.0, n_active * (n_active - 1.0) * 0.5)
                        log_no_coal = -(pairs_val * float(inv_Ne.reshape(-1)[0])) * t_elapsed
                        log_no_mig = -(n_active * float(self.M.reshape(-1)[0])) * t_elapsed if self.known_ancestral_states else 0.0
                        sum_links = max(0.0, total_active_links)
                    else:
                        A = np.zeros(pops, dtype=float)
                        for probs in line_state_probs:
                            A += probs
                        pairs = np.maximum((A * (A - 1.0)) * 0.5, 0.0)
                        log_no_coal = -float(np.sum(pairs * inv_Ne)) * t_elapsed
                        if self.known_ancestral_states:
                            log_no_mig = -float(np.sum(A[:, None] * self.M)) * t_elapsed
                        else:
                            log_no_mig = 0.0
                        sum_links = self._sum_active_recomb_opportunities(line_state_probs, active_rec_links)

                    self.last_likelihood_diagnostics["recomb_exposure"] += float(sum_links * t_elapsed)
                    log_no_recomb = -sum_links * rec_rate * t_elapsed

                else:  # Multi-deme marginalization with nonzero migration
                    dt_times = list(np.arange(event_time, next_time, self.dt_step))
                    for step_idx, tx in enumerate(dt_times):
                        if step_idx + 1 < len(dt_times):
                            dt = dt_times[step_idx + 1] - tx
                            expQdt = cached_step_expm
                        else:
                            dt = next_time - tx
                            expQdt = cached_step_expm if abs(dt - self.dt_step) <= 1e-12 else expm(Q * dt)

                        for ldx, probs in enumerate(line_state_probs):
                            line_state_probs[ldx] = np.matmul(probs, expQdt)

                        A = np.zeros(pops, dtype=float)
                        for probs in line_state_probs:
                            A += probs
                        pairs = np.maximum((A * (A - 1.0)) * 0.5, 0.0)
                        log_no_coal += -float(np.sum(pairs * inv_Ne)) * dt
                        log_no_mig = 0.0

                        sum_links = self._sum_active_recomb_opportunities(line_state_probs, active_rec_links)
                        self.last_likelihood_diagnostics["recomb_exposure"] += float(sum_links * dt)
                        log_no_recomb += -sum_links * rec_rate * dt

            log_terms = (log_no_coal, log_no_mig, log_no_recomb)
            if event_prob <= 0 or not np.isfinite(event_prob):
                self._record_nonfinite_likelihood(
                    reason="nonpositive_event_probability",
                    order_idx=order_idx,
                    node_id=idx,
                    event=SimpleNamespace(time=event_time, flags=event_flag),
                    event_type=event_type,
                    event_prob=event_prob,
                )
                return np.inf
            if not all(np.isfinite(term) for term in log_terms):
                self._record_nonfinite_likelihood(
                    reason="nonfinite_waiting_time_probability",
                    order_idx=order_idx,
                    node_id=idx,
                    event=SimpleNamespace(time=event_time, flags=event_flag),
                    event_type=event_type,
                    event_prob=event_prob,
                    log_no_coal=log_no_coal,
                    log_no_mig=log_no_mig,
                    log_no_recomb=log_no_recomb,
                )
                return np.inf
            log_like += np.log(event_prob) + log_no_coal + log_no_mig + log_no_recomb
            if not np.isfinite(log_like):
                self._record_nonfinite_likelihood(
                    reason="nonfinite_log_likelihood",
                    order_idx=order_idx,
                    node_id=idx,
                    event=SimpleNamespace(time=event_time, flags=event_flag),
                    event_type=event_type,
                    event_prob=event_prob,
                    log_no_coal=log_no_coal,
                    log_no_mig=log_no_mig,
                    log_no_recomb=log_no_recomb,
                )
                return np.inf

        exposure = float(self.last_likelihood_diagnostics["recomb_exposure"])
        self.last_likelihood_diagnostics["status"] = "finite"
        self.last_likelihood_diagnostics["rate_identifiable"] = exposure > 0.0
        self.last_likelihood_diagnostics["neg_log_likelihood"] = float(-log_like)
        return float(-log_like)

    def _sum_active_recomb_opportunities(self, line_state_probs, active_rec_links):
        if not active_rec_links:
            return 0.0
        line_prod = np.array(line_state_probs) * np.array(active_rec_links)[:, np.newaxis]
        return float(np.sum(line_prod))

    def _record_nonfinite_likelihood(
        self,
        reason,
        order_idx,
        node_id,
        event,
        event_type,
        event_prob,
        log_no_coal=None,
        log_no_mig=None,
        log_no_recomb=None,
    ):
        if self.last_likelihood_diagnostics is None:
            self.last_likelihood_diagnostics = {}
        self.last_likelihood_diagnostics["status"] = "nonfinite"
        self.last_likelihood_diagnostics["nonfinite_reason"] = reason
        if event is None:
            event_details = None
        else:
            event_details = {
                "order_idx": int(order_idx),
                "node_id": int(node_id),
                "time": float(event.time),
                "flags": int(event.flags),
                "event_type": event_type,
                "event_prob": float(event_prob) if event_prob is not None else None,
            }
            if log_no_coal is not None:
                event_details["log_no_coal"] = float(log_no_coal)
            if log_no_mig is not None:
                event_details["log_no_mig"] = float(log_no_mig)
            if log_no_recomb is not None:
                event_details["log_no_recomb"] = float(log_no_recomb)
        self.last_likelihood_diagnostics["first_nonfinite_event"] = event_details

    def _get_line_recomb_opportunities(self, line, children, rights, lefts):
        """
            Compute the number of sites (links) ancestral to the sample and thus eligible to undergo recombination
        """
        mask = children == line
        if not np.any(mask):
            return 0
        line_lefts = lefts[mask]
        line_rights = rights[mask]
        if len(line_lefts) == 1:
            return max(0.0, float(line_rights[0] - line_lefts[0] - 1))
        return max(0.0, float(np.max(line_rights) - np.min(line_lefts) - 1))

    def opt_MLE(self, ts):
        """
            Find exact bounded MLE of the single recombination/reassortment rate parameter.

            For a fixed ARG, the rate-dependent part of the SCAR negative log likelihood
            is ``-k * log(r) + r * E``, where ``k`` is the observed recombination event
            count and ``E`` is total recombination exposure. Its unique constrained
            minimum on ``[lower, upper]`` is ``clip(k / E, lower, upper)``, which avoids
            bounded Brent's numerical floor (~4e-6 at k=0) and handles infinite upper
            bounds cleanly in O(1) evaluations.
        """
        lower, upper = float(self.bounds[0]), float(self.bounds[1])
        if lower > upper:
            raise ValueError(f"Invalid optimization bounds: {self.bounds}")

        # Evaluate once at a strictly positive finite probe rate to obtain k and E.
        if np.isfinite(upper) and upper > 0.0:
            probe_rate = 0.5 * (max(lower, 0.0) + upper)
            if probe_rate <= 0.0:
                probe_rate = upper
        else:
            probe_rate = max(lower, 1.0)

        probe_nll = self.compute_neg_log_like(probe_rate, ts)
        diag = self.last_likelihood_diagnostics or {}
        exposure = float(diag.get("recomb_exposure", 0.0))
        events = int(diag.get("observed_recombination_events", 0))
        self.last_recomb_exposure = exposure if np.isfinite(probe_nll) else None

        if not np.isfinite(probe_nll):
            fallback_rate = float(lower) if np.isfinite(lower) else 0.0
            self.last_opt_result = OptimizeResult(
                x=fallback_rate,
                fun=float(np.inf),
                success=False,
                nfev=1,
                nit=0,
                message=str(diag.get("nonfinite_reason", "nonfinite_likelihood")),
            )
            self.last_rate_estimate_status = "nonfinite_likelihood"
            return fallback_rate

        if exposure <= 0.0:
            unid_rate = float(lower) if np.isfinite(lower) else 0.0
            fun = self.compute_neg_log_like(unid_rate, ts)
            self.last_opt_result = OptimizeResult(
                x=unid_rate,
                fun=float(fun),
                success=False,
                nfev=2,
                nit=0,
                message="unidentifiable_rate_zero_exposure",
            )
            self.last_rate_estimate_status = "unidentifiable_rate"
            return unid_rate

        unconstrained_mle = float(events) / exposure
        mle = float(np.clip(unconstrained_mle, lower, upper))
        fun = self.compute_neg_log_like(mle, ts)

        res = OptimizeResult(
            x=mle,
            fun=float(fun),
            success=bool(np.isfinite(fun)),
            nfev=2,
            nit=1,
            message="closed_form_mle",
        )
        self.last_opt_result = res
        if not np.isfinite(fun):
            self.last_rate_estimate_status = "nonfinite_likelihood"
        else:
            self.last_rate_estimate_status = self._classify_rate_estimate(mle)

        return mle

    def compute_recomb_exposure(self, ts):
        """
            Total recombination opportunity in an ARG, in units of opportunities x time.

            Exposure does not depend on the rate, so a strictly positive reference rate
            drives the walk (avoiding premature failure if ``self.rec_rate == 0``).
            Returns None if the likelihood is not finite.
        """
        probe_rate = self.rec_rate if (self.rec_rate is not None and np.isfinite(self.rec_rate) and self.rec_rate > 0.0) else 1.0
        neg_log_like = self.compute_neg_log_like(probe_rate, ts)
        diagnostics = self.last_likelihood_diagnostics or {}
        exposure = float(diagnostics.get("recomb_exposure", 0.0))
        self.last_recomb_exposure = exposure if np.isfinite(neg_log_like) else None
        if not np.isfinite(neg_log_like):
            return None
        return exposure

    def estimate_rate_from_event_count(self, ts, event_count):
        """
            Rate estimate from an externally supplied event count (moment estimator k / E).
        """
        exposure = self.compute_recomb_exposure(ts)
        if exposure is None or exposure <= 0:
            return None
        lower, upper = self.bounds
        return float(np.clip(float(event_count) / exposure, lower, upper))

    def _classify_rate_estimate(self, rate):
        """
            Classify whether an optimized rate estimate is at a bound or in the interior.
        """
        if (
            self.last_likelihood_diagnostics is not None
            and self.last_likelihood_diagnostics.get("rate_identifiable") is False
        ):
            return "unidentifiable_rate"

        lower, upper = float(self.bounds[0]), float(self.bounds[1])
        lower_tol = max(1e-12, abs(lower) * 1e-12)
        upper_tol = max(1e-12, abs(upper) * 1e-12) if np.isfinite(upper) else 0.0

        if np.isfinite(lower) and rate <= lower + lower_tol:
            return "hit_lower_bound"
        if np.isfinite(upper) and rate >= upper - upper_tol:
            return "hit_upper_bound"
        return "interior"


class BoundarySCAR(SCAR):

    """
        SCAR variant for segmented reassortment where recombination is only possible
        at predefined segment boundaries rather than uniformly at every genomic link.
    """

    rate_model_name = "boundary_hotspot"
    rate_units = "per_boundary_per_generation"
    rate_display_units = "per boundary per generation"

    def __init__(self, rec_rate, M, Ne, genome_length, boundary_positions, **kwargs):
        self.boundary_positions = sorted(int(position) for position in boundary_positions)
        self.n_boundaries = len(self.boundary_positions)
        super().__init__(rec_rate, M, Ne, genome_length, **kwargs)

    def _opportunities_from_intervals(self, intervals):
        merged = _merge_intervals(intervals)
        if not merged:
            return 0
        low, high = merged[0][0], merged[-1][1]
        return sum(
            1
            for boundary in self.boundary_positions
            if low < boundary < high
            and any(left <= boundary <= right for left, right in merged)
        )

    @staticmethod
    def _tree_total_length(tree):
        if hasattr(tree, "total_branch_length"):
            return float(tree.total_branch_length)
        if hasattr(tree, "preorder_edge_iter"):
            return float(
                math.fsum(
                    float(edge.length)
                    for edge in tree.preorder_edge_iter()
                    if edge.length is not None
                )
            )
        if hasattr(tree, "length") and callable(tree.length):
            return float(tree.length())
        return float(tree)

    @staticmethod
    def compute_genome_exposure_from_trees(
        trees,
        n_segments=None,
        use_coalre_observability=True,
    ):
        """
            Compute order-invariant whole-genome lineage-time exposure directly from
            local segment trees.

            Under the coalescent with reassortment (CoalRe), an active lineage carrying
            K segments attempts whole-genome reassortment at rate rho, with observable
            non-trivial segment-set split probability (1 - 2^(1 - K)). Using sorted
            fsum over segment tree lengths makes the denominator bit-for-bit invariant
            to segment ordering and immune to BoundarySCAR gap/end-segment bias.
        """
        tree_list = list(trees)
        if not tree_list:
            return 0.0
        k_segments = int(n_segments) if n_segments is not None else len(tree_list)
        if k_segments < 1:
            return 0.0
        lengths = sorted(BoundarySCAR._tree_total_length(tree) for tree in tree_list)
        mean_tree_length = math.fsum(lengths) / float(len(lengths))
        if mean_tree_length <= 0.0 or not math.isfinite(mean_tree_length):
            return 0.0
        if use_coalre_observability:
            observability = 1.0 - (2.0 ** (1 - k_segments))
        else:
            observability = 1.0
        return float(observability * mean_tree_length)

    def estimate_genome_rate_from_event_count(
        self,
        event_count,
        genome_exposure,
        bounds=None,
        n_segments=None,
    ):
        """
            Estimate the whole-genome per-lineage reassortment rate (directly comparable
            to CoalRe rho) from an order-invariant event count and whole-genome exposure,
            along with the backward-compatible per-boundary rate genome_rate / max(1, K - 1).

            Returns ``(genome_rate, diagnostics)``.
        """
        effective_bounds = self.bounds if bounds is None else bounds
        lower, upper = float(effective_bounds[0]), float(effective_bounds[1])
        if n_segments is not None:
            k_segments = int(n_segments)
            n_boundaries = max(1, k_segments - 1)
        else:
            n_boundaries = max(1, int(self.n_boundaries))
            k_segments = int(self.n_boundaries) + 1 if self.n_boundaries > 0 else 1

        if (
            genome_exposure is None
            or not np.isfinite(genome_exposure)
            or float(genome_exposure) <= 0.0
        ):
            diagnostics = {
                "event_count": int(event_count),
                "genome_exposure": (
                    float(genome_exposure)
                    if (genome_exposure is not None and np.isfinite(genome_exposure))
                    else None
                ),
                "unconstrained_genome_rate": None,
                "genome_rate": None,
                "per_boundary_rate": None,
                "n_segments": int(k_segments),
                "n_boundaries": int(n_boundaries),
                "bounds": (lower, upper),
                "status": "unidentifiable_rate",
                "rate_units": "per_lineage_per_time_unit",
            }
            return None, diagnostics

        exposure = float(genome_exposure)
        unconstrained_rate = float(event_count) / exposure
        genome_rate = float(np.clip(unconstrained_rate, lower, upper))
        per_boundary_rate = float(genome_rate / float(n_boundaries))
        status = self.classify_rate_against_bounds(genome_rate, (lower, upper))

        diagnostics = {
            "event_count": int(event_count),
            "genome_exposure": exposure,
            "unconstrained_genome_rate": float(unconstrained_rate),
            "genome_rate": genome_rate,
            "per_boundary_rate": per_boundary_rate,
            "n_segments": int(k_segments),
            "n_boundaries": int(n_boundaries),
            "bounds": (lower, upper),
            "status": status,
            "rate_units": "per_lineage_per_time_unit",
        }
        return genome_rate, diagnostics

    @staticmethod
    def classify_rate_against_bounds(rate, bounds):
        """Classify a rate against optimization ``(lower, upper)`` bounds."""
        lower, upper = float(bounds[0]), float(bounds[1])
        val = float(rate)
        lower_tol = max(1e-12, abs(lower) * 1e-12)
        upper_tol = max(1e-12, abs(upper) * 1e-12) if np.isfinite(upper) else 0.0
        if np.isfinite(lower) and val <= lower + lower_tol:
            return "hit_lower_bound"
        if np.isfinite(upper) and val >= upper - upper_tol:
            return "hit_upper_bound"
        return "interior"

    def _recomb_event_opportunities(self, child, left_parent, right_parent, child_links, intervals_by_edge):
        """Count boundaries compatible with the observed parental material split."""
        first = _merge_intervals(intervals_by_edge.get((child, left_parent), ()))
        second = _merge_intervals(intervals_by_edge.get((child, right_parent), ()))
        if not first or not second:
            return child_links
        compatible = sum(
            1
            for boundary in self.boundary_positions
            if (first[-1][1] <= boundary <= second[0][0])
            or (second[-1][1] <= boundary <= first[0][0])
        )
        return compatible if compatible > 0 else child_links

    def _get_line_recomb_opportunities(self, line, children, rights, lefts):
        """
            Count configured segment boundaries separating ancestral material on a lineage.
        """
        line_mask = children == line
        if not np.any(line_mask):
            return 0
        intervals = [
            (left, right)
            for left, right in zip(lefts[line_mask], rights[line_mask])
            if right > left
        ]
        return self._opportunities_from_intervals(intervals)


if __name__ == '__main__':
    from Espalier.sim import ARGSimulator

    samples = 10
    genome_length = 1e4
    rho = 2
    rec_rate = rho / genome_length
    Ne = 1.0
    M = [[0]]

    ts = ARGSimulator.sim_ARG(
        sample_size=samples,
        Ne=Ne,
        length=genome_length,
        recombination_rate=rec_rate,
        min_breakpoints=1,
    )
    breaks = len(ts.breakpoints(as_array=True)) - 2
    print('recombination breakpoints = ' + str(breaks))

    bounds = (0.0, 0.1)
    scar_model = SCAR(rec_rate, M, Ne, genome_length, bounds=bounds)
    mle = scar_model.opt_MLE(ts)
    print(mle)
