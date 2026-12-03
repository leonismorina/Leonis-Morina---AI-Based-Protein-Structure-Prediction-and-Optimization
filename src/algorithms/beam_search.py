"""Beam Search: build the chain residue by residue and keep only the W best partial folds."""

from __future__ import annotations

from typing import Dict, Optional, Tuple

import lattice

from .common import RELATIVE_MOVES, Clock, energy, make_result, max_side


def contacts_gained(hp: str, k: int, pos: Tuple[int, int], index: Dict[Tuple[int, int], int]) -> int:
    """H-H contacts gained when residue k is placed at `pos` (only earlier residues are placed).

    Each contact is counted exactly once: by its later residue. Residue k-1 is a chain
    neighbour, not a contact. O(1): only the 4 lattice neighbours are checked.
    """
    if hp[k] != "H":
        return 0
    gained = 0
    for dx, dy in lattice.DIR_VECTORS.values():
        i = index.get((pos[0] + dx, pos[1] + dy))
        if i is not None and i < k - 1 and hp[i] == "H":
            gained += 1
    return gained


def grow_box(box: Tuple[int, int, int, int], pos: Tuple[int, int]) -> Tuple[int, int, int, int]:
    """Bounding box (min_x, max_x, min_y, max_y) after adding pos. A partial fold's box only grows,
    so a partial fold that is already too wide can be pruned safely."""
    return (min(box[0], pos[0]), max(box[1], pos[0]), min(box[2], pos[1]), max(box[3], pos[1]))


def box_ok(box: Tuple[int, int, int, int], side: Optional[int]) -> bool:
    return side is None or (box[1] - box[0] < side and box[3] - box[2] < side)


def beam_search(instance: dict, meter, beam_width: int = 40) -> dict:
    """Level-by-level tree search that keeps only the `beam_width` most promising partial folds.

    Search-space reductions (each one counted separately in the result):
    1. Relative moves F/L/R: the first bond is fixed, removing the 4 rotations -> 3^(n-2) leaves.
    2. Mirror symmetry: the first turn that is not F must be L ("pruned_symmetry").
    3. Collision pruning: a branch that steps onto an occupied cell is cut ("pruned_collision").
       The box constraint (if any) is checked the same way ("pruned_constraint").
    4. Beam cut: only the best `beam_width` children survive each level ("pruned_beam").
    Ranking heuristic: contacts so far, then compactness (smaller radius of gyration).

    Beam search is a heuristic: the beam cut can throw away the branch that leads to the optimum,
    so it gives no optimality guarantee. Time O(n * W * 3 * n) (the n inside comes from the
    radius-of-gyration ranking), space O(W * n). If the time limit is hit, the remaining levels
    run with width 1 (greedy completion), so a complete fold is always returned.
    """
    hp = instance["hp"]
    n = len(hp)
    side = max_side(instance)
    clock = Clock(instance)
    counts = {"valid": 0, "invalid": 0}
    stats = {"pruned_symmetry": 0, "pruned_collision": 0, "pruned_constraint": 0, "pruned_beam": 0}
    if n <= 2:
        meter.count()
        coords = [(i, 0) for i in range(n)]
        return make_result("beam_search", instance, coords, counts, clock, **stats)

    # state: (coords, index{pos: residue}, contacts, direction, has_turned, box)
    start_coords = [(0, 0), (1, 0)]
    beam = [(start_coords, {(0, 0): 0, (1, 0): 1}, 0, (1, 0), False, (0, 1, 0, 0))]

    for k in range(2, n):                       # place residue k
        width = 1 if clock.over() else beam_width
        children = []
        for coords, index, contacts, (dx, dy), turned, box in beam:
            for turn in RELATIVE_MOVES:
                if turn == "R" and not turned:  # mirror image of an L-branch
                    stats["pruned_symmetry"] += 1
                    meter.prune()
                    continue
                meter.count()
                ndx, ndy = lattice.RELATIVE_TURNS[turn](dx, dy)
                last = coords[-1]
                pos = (last[0] + ndx, last[1] + ndy)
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
                new_contacts = contacts + contacts_gained(hp, k, pos, index)
                new_coords = coords + [pos]
                new_index = dict(index)
                new_index[pos] = k
                rank = new_contacts * 10.0 - 0.1 * lattice.radius_of_gyration_sq(new_coords)
                children.append((rank, new_coords, new_index, new_contacts, (ndx, ndy),
                                 turned or turn != "F", new_box))
        if not children:
            beam = []
            break
        children.sort(key=lambda c: c[0], reverse=True)
        cut = max(0, len(children) - width)
        stats["pruned_beam"] += cut
        meter.prune(cut)
        beam = [c[1:] for c in children[:width]]

    coords = None
    contacts = -1
    final = []
    if beam and len(beam[0][0]) == n:
        best = max(beam, key=lambda s: s[2])
        coords, contacts = best[0], best[2]
        meter.record(energy(instance, coords))
        final = [s[0] for s in beam]          # every complete fold left in the beam (for the hybrid)
    return make_result("beam_search", instance, coords, counts, clock, contacts_found=contacts,
                   final_beam=final, **stats)
