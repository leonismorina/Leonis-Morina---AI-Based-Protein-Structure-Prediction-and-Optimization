"""Beam Search: build the chain residue by residue and keep only the W best partial folds."""

from __future__ import annotations

import lattice

from .common import Clock, energy, make_result, max_side
from .tree import ROOT_BOX, ROOT_COORDS, ROOT_DIRECTION, children


def beam_search(instance: dict, meter, beam_width: int = 40) -> dict:
    """Level-by-level tree search that keeps only the `beam_width` most promising partial folds.

    1. Start from the root (first two residues).
    2. For each next residue k, extend every fold in the beam with F, L and R
       (tree.children cuts mirror copies, overlaps and folds outside the box).
    3. Rank the extensions by 10 * contacts - 0.1 * Rg^2 (contacts first, then compactness)
       and keep the best `beam_width` of them; the rest are dropped ("pruned_beam").
    4. At the end, return the fold in the beam with the most contacts.

    Not exact: step 3 can drop the branch that leads to the optimum.
    Time O(W n^2): n levels, at most 3W children per level, O(n) to rank each (Rg^2).
    Space O(W n). If the time limit is hit, the remaining levels run with width 1
    (greedy completion), so a complete fold is always returned.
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

    # a partial fold: (coords, index {cell: residue}, contacts, direction, has_turned, box)
    beam = [(list(ROOT_COORDS), {c: i for i, c in enumerate(ROOT_COORDS)}, 0, ROOT_DIRECTION, False, ROOT_BOX)]

    for k in range(2, n):                                   # place residue k
        width = 1 if clock.over() else beam_width
        extended = []
        for coords, index, contacts, direction, turned, box in beam:
            for pos, new_dir, now_turned, new_box, gained in children(
                    hp, k, coords[-1], index, direction, turned, box, side, stats, counts, meter,
                    count_each=True):
                new_coords = coords + [pos]
                new_index = dict(index)
                new_index[pos] = k
                rank = (contacts + gained) * 10.0 - 0.1 * lattice.radius_of_gyration_sq(new_coords)
                extended.append((rank, new_coords, new_index, contacts + gained, new_dir, now_turned, new_box))
        if not extended:                                    # every extension was cut
            beam = []
            break
        extended.sort(key=lambda e: e[0], reverse=True)
        cut = max(0, len(extended) - width)                 # the beam cut
        stats["pruned_beam"] += cut
        meter.prune(cut)
        beam = [e[1:] for e in extended[:width]]

    coords, contacts, final = None, -1, []
    if beam and len(beam[0][0]) == n:
        best = max(beam, key=lambda s: s[2])
        coords, contacts = best[0], best[2]
        meter.record(energy(instance, coords))
        final = [s[0] for s in beam]          # every complete fold left in the beam (used by the hybrid)
    return make_result("beam_search", instance, coords, counts, clock, contacts_found=contacts,
                       final_beam=final, **stats)
