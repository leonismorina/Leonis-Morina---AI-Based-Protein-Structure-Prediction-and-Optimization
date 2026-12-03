"""Shared pieces of every algorithm: the energy function, the constraints, the time limit,
the result format, and a random self-avoiding walk generator."""

from __future__ import annotations

import random
import time
from typing import Any, Dict, List, Optional, Tuple

import lattice

RELATIVE_MOVES = ["F", "L", "R"]
DEFAULT_PARAMS = {"contact": -1.0, "collision": 1000.0, "compactness": 0.0}

Coords = List[Tuple[int, int]]


def params_of(instance: dict) -> Dict[str, float]:
    """Energy parameters of an instance (defaults = the classic HP model)."""
    params = {**DEFAULT_PARAMS, **(instance.get("params") or {})}
    if params["contact"] >= 0:
        raise ValueError("contact energy must be negative (H-H contacts are attractive)")
    if params["collision"] <= 0 or params["compactness"] < 0:
        raise ValueError("collision penalty must be > 0 and compactness weight >= 0")
    return params


def energy(instance: dict, coords: Coords) -> float:
    """E(S) = E_interaction + E_collision + E_structure (see lattice.energy_terms). Lower is better."""
    return lattice.energy_terms(instance["hp"], coords, **params_of(instance))["total"]


def max_side(instance: dict) -> Optional[int]:
    return (instance.get("constraints") or {}).get("max_side")


def fits(instance: dict, coords: Coords) -> bool:
    """Structural constraint: the fold fits in a max_side x max_side box (always True without one)."""
    side = max_side(instance)
    if side is None:
        return True
    w, h = lattice.bounding_box_sides(coords)
    return w <= side and h <= side


def is_valid(instance: dict, coords: Optional[Coords]) -> bool:
    """A configuration is valid if it is a full self-avoiding walk that satisfies the constraints."""
    return (coords is not None and len(coords) == len(instance["hp"])
            and lattice.is_valid_walk(coords) and fits(instance, coords))


class Clock:
    """Wall-clock budget: `Clock(instance).over()` turns True once instance["time_limit"] seconds passed."""

    def __init__(self, instance: dict, share: float = 1.0) -> None:
        limit = instance.get("time_limit")
        self.deadline = None if limit is None else time.perf_counter() + limit * share
        self.hit = False

    def over(self) -> bool:
        if self.deadline is not None and time.perf_counter() >= self.deadline:
            self.hit = True
        return self.hit


def make_result(name: str, instance: dict, coords: Optional[Coords], counts: dict, clock: Clock, **extra) -> dict:
    ok = is_valid(instance, coords)
    return {
        "algorithm": name,
        "coords": coords,
        "energy": energy(instance, coords) if ok else float("inf"),
        "valid": ok,
        "valid_configs": counts["valid"],
        "invalid_configs": counts["invalid"],
        "timed_out": clock.hit,
        **extra,
    }


def generate_random_valid_walk(
    hp: str, max_attempts: int = 100, rng: Optional[random.Random] = None
) -> Optional[Coords]:
    """Grow a self-avoiding random walk step-by-step."""
    if rng is None:
        rng = random.Random()

    n = len(hp)
    for _ in range(max_attempts):
        coords = [(0, 0)]
        occupied = {(0, 0)}
        failed = False
        for step in range(1, n):
            x, y = coords[-1]
            candidates = [(x + dx, y + dy) for dx, dy in lattice.DIR_VECTORS.values()]
            valid_candidates = [c for c in candidates if c not in occupied]
            if not valid_candidates:
                failed = True
                break
            chosen = rng.choice(valid_candidates)
            coords.append(chosen)
            occupied.add(chosen)
        if not failed:
            return coords
    return None


def score(instance: dict, result: Any) -> dict:
    """Extract quality and performance metrics for results/metrics.csv."""
    coords = result.get("coords") if isinstance(result, dict) else None
    if not is_valid(instance, coords):
        return {
            "solved": False,
            "energy": float("inf"),
            "contacts": 0,
            "valid": False,
            "compactness": 0.0,
            "bound_gap": float("inf"),
        }

    hp = instance["hp"]
    e = energy(instance, coords)
    contacts = len(lattice.hp_contacts(hp, coords))
    compactness = lattice.radius_of_gyration_sq(coords)
    bound = instance.get("theoretical_lower_bound", 0)

    return {
        "solved": e <= 0,
        "energy": float(e),
        "contacts": contacts,
        "valid": True,
        "compactness": round(compactness, 2),
        "bound_gap": float(-contacts - bound),   # contact (interaction) gap to the parity bound
    }
