"""Exact Branch & Bound: depth-first search that cuts a branch only when a bound PROVES
it cannot beat the best fold found so far."""

from __future__ import annotations

from typing import List, Tuple

import lattice

from .beam_search import box_ok, contacts_gained, grow_box, beam_search
from .common import RELATIVE_MOVES, Clock, energy, make_result, max_side, params_of


def future_contact_capacity(hp: str) -> List[int]:
    """future[k] = upper bound on the contacts residues k+1 .. n-1 can still add.

    Admissible (never underestimates), so pruning with it never removes the optimum:
    - residue j (counted as the later end of a contact) has 4 lattice neighbours; one is j-1
      and, unless j is the last residue, one is j+1, so it can touch at most 2 (3 if j = n-1)
      earlier residues;
    - bipartite parity: j can only touch earlier H residues i with |i - j| odd and i <= j-3,
      so the capacity is also capped by how many such H residues exist.
    """
    n = len(hp)
    cap = [0] * n
    h_even = h_odd = 0          # H residues of each parity with index <= j-3
    for j in range(n):
        if j >= 3 and hp[j - 3] == "H":
            if (j - 3) % 2 == 0:
                h_even += 1
            else:
                h_odd += 1
        if hp[j] == "H" and j >= 3:
            partners = h_odd if j % 2 == 0 else h_even
            cap[j] = min(3 if j == n - 1 else 2, partners)
    future = [0] * n
    running = 0
    for k in range(n - 1, -1, -1):
        future[k] = running
        running += cap[k]
    return future


def branch_and_bound(instance: dict, meter, node_limit: int = 300_000) -> dict:
    """Exact depth-first Branch & Bound, warm-started with the Beam Search solution.

    1. Incumbent: Beam Search runs first, so the bound can prune from the very first node.
    2. Branch: place the next residue with a relative move F/L/R; branches are ordered by the
       contacts they gain right away (best first), so good folds are found early.
    3. Bound: contacts_so_far + future[k] (see future_contact_capacity), also capped by the global
       parity bound. If that cannot beat the incumbent, the whole subtree is cut ("pruned_bound").
    4. Symmetry, collisions and the box constraint are cut as in Beam Search.
    5. Stop early when the incumbent reaches the global upper bound (it is then optimal).

    B&B maximises the number of H-H contacts, i.e. it minimises E_interaction (exact for any
    contact < 0). With a compactness weight > 0 the total energy also has a structure term the
    bound does not cover, so `proven_optimal` is then only claimed for the interaction term
    (reported as False for the total).
    If the search finishes within `node_limit` nodes (and the time limit) the answer is PROVEN
    optimal. Otherwise it is an anytime result: the best fold found so far.
    Worst case time O(3^(n-2)) nodes (O(1) work per node), space O(n) (recursion path).
    """
    hp = instance["hp"]
    n = len(hp)
    side = max_side(instance)
    clock = Clock(instance)

    warm = beam_search(instance, meter)
    best_coords = warm["coords"] if warm["valid"] else None
    best_contacts = warm["contacts_found"] if warm["valid"] else -1
    counts = {"valid": warm["valid_configs"], "invalid": warm["invalid_configs"]}

    # the warm start's own cuts are part of this run, so they are reported here too
    stats = {key: warm.get(key, 0)
             for key in ("pruned_symmetry", "pruned_collision", "pruned_constraint", "pruned_beam")}
    stats["pruned_bound"] = 0
    exact_total = params_of(instance)["compactness"] == 0
    if n <= 3:
        return make_result("branch_and_bound", instance, best_coords, counts, clock,
                       proven_optimal=exact_total, nodes=0, **stats)

    future = future_contact_capacity(hp)
    global_cap = -lattice.theoretical_energy_lower_bound(hp)
    nodes = 0
    complete = True

    coords = [(0, 0), (1, 0)]
    index = {(0, 0): 0, (1, 0): 1}

    def dfs(k: int, contacts: int, direction: Tuple[int, int], turned: bool, box) -> None:
        nonlocal best_contacts, best_coords, nodes, complete
        if k == n:
            if contacts > best_contacts:
                best_contacts = contacts
                best_coords = list(coords)
                meter.record(energy(instance, best_coords))
            return
        last = coords[-1]
        children = []
        for turn in RELATIVE_MOVES:
            if turn == "R" and not turned:
                stats["pruned_symmetry"] += 1
                meter.prune()
                continue
            ndir = lattice.RELATIVE_TURNS[turn](*direction)
            pos = (last[0] + ndir[0], last[1] + ndir[1])
            if pos in index:
                stats["pruned_collision"] += 1
                counts["invalid"] += 1
                meter.prune()
                continue
            new_box = grow_box(box, pos)
            if not box_ok(new_box, side):
                stats["pruned_constraint"] += 1
                counts["invalid"] += 1
                meter.prune()
                continue
            counts["valid"] += 1
            children.append((contacts_gained(hp, k, pos, index), pos, ndir, turned or turn != "F", new_box))
        children.sort(key=lambda c: c[0], reverse=True)      # branch ordering: greedy first
        for gained, pos, ndir, now_turned, new_box in children:
            if best_contacts >= global_cap:                  # incumbent is already optimal
                return
            if nodes >= node_limit or (nodes % 256 == 0 and clock.over()):
                complete = False
                return
            optimistic = min(contacts + gained + future[k], global_cap)
            if optimistic <= best_contacts:                  # bound: cannot beat the incumbent
                stats["pruned_bound"] += 1
                meter.prune()
                continue
            nodes += 1
            meter.count()
            coords.append(pos)
            index[pos] = k
            dfs(k + 1, contacts + gained, ndir, now_turned, new_box)
            coords.pop()
            del index[pos]

    dfs(2, 0, (1, 0), False, (0, 1, 0, 0))

    proven = (complete or best_contacts >= global_cap) and exact_total
    return make_result("branch_and_bound", instance, best_coords, counts, clock,
                   proven_optimal=proven, nodes=nodes, **stats)
