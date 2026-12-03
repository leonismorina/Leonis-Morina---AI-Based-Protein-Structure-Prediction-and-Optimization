"""Exact Branch & Bound: depth-first search that cuts a branch only when a bound PROVES
it cannot beat the best fold found so far."""

from __future__ import annotations

from typing import List

import lattice

from .beam_search import beam_search
from .common import Clock, energy, make_result, max_side, params_of
from .tree import ROOT_BOX, ROOT_COORDS, ROOT_DIRECTION, children


def future_contact_capacity(hp: str) -> List[int]:
    """future[k] = the most contacts residues k+1 .. n-1 can still add (an upper bound).

    Each contact is counted once, at its later residue j. Residue j can touch at most:
      - 2 earlier residues (3 if j is the last one): 2 of its 4 grid neighbours are its chain
        neighbours j-1 and j+1;
      - and only earlier H residues i <= j-3 with |i - j| odd (parity: the grid is a checkerboard).
    The bound never underestimates, so cutting with it can never lose the optimum.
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
    2. Branch: place the next residue with F, L or R (tree.children cuts mirror copies,
       overlaps and folds outside the box); try the moves that gain contacts right away first.
    3. Bound: contacts so far + future[k], capped by the global parity bound. If that cannot
       beat the incumbent, the whole subtree is cut ("pruned_bound").
    4. Stop early when the incumbent reaches the global parity bound (it is then optimal).

    If the search finishes within `node_limit` nodes (and the time limit) the answer is PROVEN
    optimal. Otherwise it is the best fold found so far, never worse than Beam Search.
    B&B maximises H-H contacts, so with a compactness weight > 0 (a term the bound does not
    cover) it does not claim `proven_optimal`.
    Worst case O(3^(n-2)) nodes with O(1) work each; space O(n) (the recursion path).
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
    coords = list(ROOT_COORDS)                              # the current path, grown and shrunk in place
    index = {c: i for i, c in enumerate(ROOT_COORDS)}

    def dfs(k: int, contacts: int, direction, turned: bool, box) -> None:
        nonlocal best_contacts, best_coords, nodes, complete
        if k == n:                                          # a complete fold
            if contacts > best_contacts:
                best_contacts = contacts
                best_coords = list(coords)
                meter.record(energy(instance, best_coords))
            return
        options = children(hp, k, coords[-1], index, direction, turned, box, side, stats, counts, meter,
                           count_each=False)
        options.sort(key=lambda o: o[4], reverse=True)      # branch ordering: most contacts first
        for pos, new_dir, now_turned, new_box, gained in options:
            if best_contacts >= global_cap:                 # incumbent is already optimal
                return
            if nodes >= node_limit or (nodes % 256 == 0 and clock.over()):
                complete = False                            # budget used up: not proven
                return
            if min(contacts + gained + future[k], global_cap) <= best_contacts:
                stats["pruned_bound"] += 1                  # bound: this subtree cannot win
                meter.prune()
                continue
            nodes += 1
            meter.count()
            coords.append(pos)
            index[pos] = k
            dfs(k + 1, contacts + gained, new_dir, now_turned, new_box)
            coords.pop()
            del index[pos]

    dfs(2, 0, ROOT_DIRECTION, False, ROOT_BOX)

    proven = (complete or best_contacts >= global_cap) and exact_total
    return make_result("branch_and_bound", instance, best_coords, counts, clock,
                       proven_optimal=proven, nodes=nodes, **stats)
