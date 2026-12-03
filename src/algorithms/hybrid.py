"""Hybrid pipeline: Genetic Algorithm -> Beam Search -> Simulated Annealing."""

from __future__ import annotations

import random
from typing import Optional

from .beam_search import beam_search
from .common import Clock, energy, is_valid, make_result
from .genetic_algorithm import genetic_algorithm
from .simulated_annealing import anneal, valid_start


def hybrid(
    instance: dict, meter, seed: Optional[int] = None, k: int = 3, sa_budget: int = 6840,
    t_start: float = 2.0,
) -> dict:
    """Hybrid pipeline from the brief: GA -> candidate structures -> Beam Search -> keep the
    strongest -> Simulated Annealing -> final structure.

    Stage 1 (explore, at most 40% of the time limit): a Genetic Algorithm (P = 40, G = 35);
            its valid survivors are candidate structures from many different basins.
    Stage 2 (construct): Beam Search (W = 40) adds its final beam: compact, contact-rich folds.
    Stage 3 (select): pool both, remove duplicates, keep the k = 3 lowest-energy candidates.
    Stage 4 (exploit): Simulated Annealing from each of the k candidates, sharing the SAME
            proposal budget as plain SA (6840 in total), with a cooler start (T0 = 2) because the
            candidates are already good, and pull moves so compact folds can still change.

    The final fold is never worse than Beam Search's (its best fold is one of the starts and SA
    keeps the best seen). Time O(G P n + W n^2 + K n), space O(P n + W n).
    """
    if seed is None:
        seed = instance.get("seed", 42)
    rng = random.Random(seed)
    clock = Clock(instance)

    ga = genetic_algorithm(instance, meter, pop_size=40, generations=35, seed=seed,
                           clock=Clock(instance, share=0.4))
    beam = beam_search(instance, meter)
    counts = {"valid": ga["valid_configs"] + beam["valid_configs"],
              "invalid": ga["invalid_configs"] + beam["invalid_configs"]}

    pool, seen = [], set()
    for coords in ga["final_population"] + beam["final_beam"]:
        key = tuple(coords)
        if key not in seen and is_valid(instance, coords):
            seen.add(key)
            pool.append(coords)
    if not pool:
        start = valid_start(instance, rng)
        if start is None:
            return make_result("hybrid", instance, None, counts, clock)
        pool = [start]
    pool.sort(key=lambda c: energy(instance, c))
    starts = pool[:k]

    steps_per_temp = 30
    temps = max(1, sa_budget // len(starts) // steps_per_temp)
    alpha = (0.05 / t_start) ** (1 / temps)            # cooling that spends exactly the budget
    best, best_e = None, float("inf")
    for start in starts:
        coords, e = anneal(instance, meter, start, rng, counts, clock, t_start=t_start, t_min=0.05,
                            alpha=alpha, steps_per_temp=steps_per_temp, pivot_prob=0.35,
                            record_start=best is None, pull_prob=0.50)
        if e < best_e:
            best, best_e = coords, e
    return make_result("hybrid", instance, best, counts, clock, candidates=len(pool))
