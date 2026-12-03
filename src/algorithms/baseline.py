"""Baseline: Monte Carlo random sampling of self-avoiding folds (the bar every algorithm must beat)."""

from __future__ import annotations

import random
from typing import Optional

from .common import Clock, energy, fits, generate_random_valid_walk, make_result


def baseline(instance: dict, meter, samples: int = 200, seed: Optional[int] = None) -> dict:
    """Baseline: Monte Carlo random sampling of self-avoiding conformations."""
    if seed is None:
        seed = instance.get("seed", 42)
    rng = random.Random(seed)
    hp = instance["hp"]
    clock = Clock(instance)
    counts = {"valid": 0, "invalid": 0}

    best_coords = None
    best_energy = float("inf")

    for _ in range(samples):
        if clock.over():
            break
        meter.count()
        coords = generate_random_valid_walk(hp, max_attempts=5, rng=rng)
        if coords is None or not fits(instance, coords):
            counts["invalid"] += 1
            meter.prune()
            continue
        counts["valid"] += 1

        e = energy(instance, coords)
        if e < best_energy:
            best_energy = e
            best_coords = coords
            meter.record(best_energy)

    return make_result("baseline", instance, best_coords, counts, clock)
