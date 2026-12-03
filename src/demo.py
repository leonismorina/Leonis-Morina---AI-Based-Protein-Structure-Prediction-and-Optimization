"""A guided tour of the project on one small protein, step by step.

    python tasks.py demo

1. The model: a fold, its contacts and its energy.
2. How big the search space is, and how the symmetry tricks shrink it.
3. Brute force vs Beam Search vs Branch & Bound on the same protein.
4. The three local moves (pivot, pull, corner flip) on a real fold.
5. Simulated Annealing: how the temperature and the energy change over time.
"""

from __future__ import annotations

import itertools
import random
import sys
import time

from vsi.measure import Meter

import algorithms
import lattice

HP = "PHPHPHPPHPHP"          # 12 residues; Beam Search misses the optimum here, B&B proves it


def title(text: str) -> None:
    print("\n" + "=" * 78 + f"\n{text}\n" + "=" * 78)


def show(coords, label: str) -> None:
    contacts = lattice.hp_contacts(HP, coords)
    print(f"{label}   (energy {-len(contacts)}, H-H contacts {contacts})")
    print(lattice.format_ascii_lattice(HP, coords))


def part_model() -> None:
    title("1. THE MODEL")
    print(f"Protein (H = water-avoiding, P = water-loving): {HP}   n = {len(HP)}")
    print("A fold = a path on the grid; two residues can never share a cell.")
    print("Every pair of H residues that touch on the grid (but are not chain neighbours) = one contact = -1.\n")
    straight = lattice.relative_to_coordinates("F" * (len(HP) - 2))
    show(straight, "A straight fold")
    overlap = lattice.relative_to_coordinates("LLL" + "F" * (len(HP) - 5))
    print(f"\nMoves L,L,L turn the chain back onto its start: valid = {lattice.is_valid_walk(overlap)}"
          f" (overlaps: {lattice.count_collisions(overlap)}) -> rejected.")


def part_space() -> None:
    title("2. THE SEARCH SPACE")
    n = len(HP)
    print(f"Absolute moves U/D/L/R:            4^(n-1) = {4 ** (n - 1):>12,} move sequences")
    print(f"Relative moves F/L/R, 1st bond fixed: 3^(n-2) = {3 ** (n - 2):>12,}  (rotations removed)")
    print(f"First turn must be L (mirror rule):  about  {3 ** (n - 2) // 2:>12,}  (mirror images removed)")
    for m in (24, 36, 50):
        print(f"   for n = {m}: 3^(n-2) = {3 ** (m - 2):.1e}  -> trying them all is impossible")


def part_search() -> None:
    title("3. BRUTE FORCE vs BEAM SEARCH vs BRANCH & BOUND")
    n = len(HP)
    t0 = time.perf_counter()
    best, valid = -1, 0
    for moves in itertools.product("FLR", repeat=n - 2):
        coords = lattice.relative_to_coordinates("".join(moves))
        if lattice.is_valid_walk(coords):
            valid += 1
            c = len(lattice.hp_contacts(HP, coords))
            if c > best:
                best = c
    brute_s = time.perf_counter() - t0
    print(f"Brute force: checked all {3 ** (n - 2):,} sequences ({valid:,} valid) in {brute_s:.2f} s"
          f" -> best energy {-best}")

    inst = {"hp": HP}
    beam = algorithms.beam_search(inst, Meter())
    print(f"Beam Search (keeps 40 per level): energy {beam['energy']:.0f}"
          "   <- misses the optimum: the beam cut threw the right branch away")

    meter = Meter()
    t0 = time.perf_counter()
    bnb = algorithms.branch_and_bound(inst, meter)
    bnb_s = time.perf_counter() - t0
    print(f"Branch & Bound: energy {bnb['energy']:.0f}, proven optimal = {bnb['proven_optimal']}, "
          f"{bnb_s:.3f} s")
    print(f"   it expanded only {bnb['nodes']} tree nodes (plus the Beam Search warm start)")
    print(f"   cut by the bound:      {bnb['pruned_bound']:>5}  (\"this branch cannot beat the best fold\")")
    print(f"   cut by overlaps:       {bnb['pruned_collision']:>5}")
    print(f"   cut by mirror symmetry:{bnb['pruned_symmetry']:>5}")
    print(f"Same answer as brute force: {-best == bnb['energy']}")
    show(bnb["coords"], "\nThe optimal fold")


def part_moves() -> None:
    title("4. LOCAL MOVES (used by Simulated Annealing and the Hybrid)")
    fold = lattice.relative_to_coordinates("FLFLRRFLRL")
    show(fold, "Start fold")
    pivot = next(m for m in (lattice.apply_pivot_move(fold, i, a) for i in range(2, 8) for a in range(3))
                 if m is not None)
    show(pivot, "\nPIVOT: the whole tail is rotated around one residue (a big jump)")
    pull = next(m for m in (lattice.apply_pull_move(fold, i, c) for i in range(3, 9) for c in range(4))
                if m is not None and m != fold)
    show(pull, "\nPULL: one residue moves to a free diagonal cell, the chain behind it follows")
    corner_at = next(i for i in range(1, len(fold) - 1)
                     if lattice.is_corner(fold, i) and lattice.apply_corner_flip(fold, i))
    show(lattice.apply_corner_flip(fold, corner_at), f"\nCORNER FLIP: residue {corner_at + 1} jumps to the opposite corner")
    print("\nAll three keep the chain connected; a move that would overlap is rejected.")


def part_annealing() -> None:
    title("5. SIMULATED ANNEALING OVER TIME")
    print("Accept a worse fold with probability exp(-dE / T): often when T is high, almost never when T is low.\n")
    import math
    from algorithms.common import Clock
    from algorithms.simulated_annealing import anneal
    inst = {"hp": HP}
    rng = random.Random(1)
    start = algorithms.generate_random_valid_walk(HP, 50, rng)
    print(f"{'temperature':>12} {'chance to accept dE=+1':>24} {'best energy so far':>20}")
    temp = 5.0
    current = start
    counts = {"valid": 0, "invalid": 0}
    best_e = algorithms.energy(inst, start)
    while temp > 0.05:
        current, e = anneal(inst, Meter(), current, rng, counts, Clock(inst), t_start=temp,
                            t_min=temp * 0.98 ** 25, alpha=0.98, steps_per_temp=30, pivot_prob=0.35,
                            record_start=False, pull_prob=0.5)
        best_e = min(best_e, e)
        print(f"{temp:>12.2f} {math.exp(-1 / temp):>23.0%} {best_e:>20.0f}")
        temp *= 0.98 ** 25


def main(argv=None) -> None:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass
    part_model()
    part_space()
    part_search()
    part_moves()
    part_annealing()
    print("\nNext: python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY   (all algorithms on your own protein)")


if __name__ == "__main__":
    main()
