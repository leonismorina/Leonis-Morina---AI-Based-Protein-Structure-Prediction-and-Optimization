"""Simulated Annealing: improve one fold with small valid moves (pivot, pull, corner flip),
sometimes accepting a worse fold so the search does not get stuck."""

from __future__ import annotations

import math
import random
from typing import Optional, Tuple

import lattice

from .beam_search import beam_search
from .common import Clock, Coords, energy, fits, generate_random_valid_walk, make_result, max_side


def anneal(instance: dict, meter, start: Coords, rng: random.Random, counts: dict, clock: Clock,
            t_start: float, t_min: float, alpha: float, steps_per_temp: int, pivot_prob: float,
            record_start: bool, pull_prob: float = 0.0) -> Tuple[Coords, float]:
    """Metropolis annealing from a valid fold, using pivot moves, pull moves and corner flips.

    Move mix: pivot with probability pivot_prob, pull move with probability pull_prob,
    corner flip otherwise.

    Every move keeps the chain connected; a move whose result overlaps itself (or breaks the
    box constraint) is counted as an invalid configuration and rejected, so the current fold
    is always valid.
    """
    hp = instance["hp"]
    n = len(hp)
    current = list(start)
    current_e = energy(instance, current)
    best, best_e = list(current), current_e
    if record_start:
        meter.record(best_e)

    temp = t_start
    while temp > t_min and not clock.over():
        for _ in range(steps_per_temp):
            meter.count()
            r = rng.random()
            if r < pivot_prob and n > 3:
                pivot_idx = rng.randint(0, n - 2)
                angle_choice = rng.randint(0, 2)
                candidate = lattice.apply_pivot_move(current, pivot_idx, angle_choice)
            elif r < pivot_prob + pull_prob:
                candidate = lattice.apply_pull_move(current, rng.randint(0, n - 1), rng.randint(0, 3))
            else:
                corner_idx = rng.randint(1, n - 2)
                if not lattice.is_corner(current, corner_idx):   # no flip possible: no configuration
                    meter.prune()
                    continue
                candidate = lattice.apply_corner_flip(current, corner_idx)

            if candidate is None or not fits(instance, candidate):
                counts["invalid"] += 1
                meter.prune()
                continue
            counts["valid"] += 1

            cand_e = energy(instance, candidate)
            delta_e = cand_e - current_e
            if delta_e <= 0 or rng.random() < math.exp(-delta_e / temp):
                current, current_e = candidate, cand_e
                if current_e < best_e:
                    best, best_e = list(candidate), current_e
                    meter.record(best_e)
        temp *= alpha
    return best, best_e


def valid_start(instance: dict, rng: random.Random, attempts: int = 50) -> Optional[Coords]:
    """A random valid fold to start a local search from (Beam Search if the constraint is tight)."""
    hp = instance["hp"]
    for _ in range(attempts if max_side(instance) is not None else 1):
        coords = generate_random_valid_walk(hp, max_attempts=attempts, rng=rng)
        if coords is not None and fits(instance, coords):
            return coords
    if max_side(instance) is None:
        return [(i, 0) for i in range(len(hp))]
    from vsi.measure import Meter  # the fallback's own work is not part of this algorithm's counts
    fallback = beam_search(instance, Meter())
    return fallback["coords"] if fallback["valid"] else None


def simulated_annealing(
    instance: dict,
    meter,
    t_start: float = 5.0,
    t_min: float = 0.05,
    alpha: float = 0.98,
    steps_per_temp: int = 30,
    seed: Optional[int] = None,
    pivot_prob: float = 0.35,
    pull_prob: float = 0.50,
) -> dict:
    """Simulated Annealing on HP Protein Folding using pivot, pull and corner-flip moves.

    Features:
    - Validity preservation: only self-avoiding configurations are accepted.
    - Perturbations: Madras-Sokal pivot move (35%: large jumps, good while the fold is open),
      pull move (50%: local, still works inside compact folds where pivots collide) and
      corner flip (15%).
    - Metropolis criterion: accept worsening moves with probability exp(-delta_E / T).
    """
    if seed is None:
        seed = instance.get("seed", 42)
    rng = random.Random(seed)
    clock = Clock(instance)
    counts = {"valid": 0, "invalid": 0}

    start = valid_start(instance, rng)
    if start is None:
        return make_result("simulated_annealing", instance, None, counts, clock)
    best, _ = anneal(instance, meter, start, rng, counts, clock, t_start, t_min, alpha,
                      steps_per_temp, pivot_prob=pivot_prob, record_start=True, pull_prob=pull_prob)
    return make_result("simulated_annealing", instance, best, counts, clock)
