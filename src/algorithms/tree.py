"""The search tree shared by Beam Search and Branch & Bound.

Both algorithms build a fold residue by residue. The root is the first two residues at (0, 0)
and (1, 0); every node has at most three children, one for each relative move F, L, R that
places the next residue. `children()` is that branching step, with the cuts that are always
safe: mirror symmetry, overlaps and the optional box constraint.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import lattice

from .common import RELATIVE_MOVES

Cell = Tuple[int, int]
Box = Tuple[int, int, int, int]          # (min_x, max_x, min_y, max_y) of the cells used so far

ROOT_COORDS: List[Cell] = [(0, 0), (1, 0)]   # first bond fixed -> no rotated copies of a fold
ROOT_DIRECTION: Cell = (1, 0)
ROOT_BOX: Box = (0, 1, 0, 0)


def contacts_gained(hp: str, k: int, pos: Cell, index: Dict[Cell, int]) -> int:
    """H-H contacts gained when residue k is placed at `pos` (only residues 0..k-1 are placed).

    Each contact is counted exactly once: by its later residue. Residue k-1 is a chain
    neighbour, not a contact. O(1): only the 4 grid neighbours are checked.
    """
    if hp[k] != "H":
        return 0
    gained = 0
    for dx, dy in lattice.DIR_VECTORS.values():
        i = index.get((pos[0] + dx, pos[1] + dy))
        if i is not None and i < k - 1 and hp[i] == "H":
            gained += 1
    return gained


def grow_box(box: Box, pos: Cell) -> Box:
    """Bounding box after adding pos. A partial fold's box only grows, so a partial fold that
    is already too wide can be cut safely."""
    return (min(box[0], pos[0]), max(box[1], pos[0]), min(box[2], pos[1]), max(box[3], pos[1]))


def box_ok(box: Box, side: Optional[int]) -> bool:
    return side is None or (box[1] - box[0] < side and box[3] - box[2] < side)


def children(hp: str, k: int, last: Cell, index: Dict[Cell, int], direction: Cell, turned: bool,
             box: Box, side: Optional[int], stats: dict, counts: dict, meter,
             count_each: bool) -> List[tuple]:
    """The legal ways to place residue k after a partial fold that ends at `last`.

    A move is cut (and counted in `stats`) when:
      - it is R before the chain has turned at all: it is the mirror image of an L branch
        ("pruned_symmetry"),
      - it lands on an occupied cell: overlap, an invalid configuration ("pruned_collision"),
      - the fold no longer fits in the max_side x max_side box ("pruned_constraint").
    Returns one tuple (pos, new_direction, now_turned, new_box, contacts_gained) per legal move.
    `count_each`: count every generated move as an explored state (Beam Search does; B&B counts
    the nodes it actually expands instead).
    """
    out = []
    for turn in RELATIVE_MOVES:
        if turn == "R" and not turned:
            stats["pruned_symmetry"] += 1
            meter.prune()
            continue
        if count_each:
            meter.count()
        new_direction = lattice.RELATIVE_TURNS[turn](*direction)
        pos = (last[0] + new_direction[0], last[1] + new_direction[1])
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
        out.append((pos, new_direction, turned or turn != "F", new_box, contacts_gained(hp, k, pos, index)))
    return out
