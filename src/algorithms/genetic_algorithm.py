"""Genetic Algorithm: evolve a population of folds with selection, crossover and mutation."""

from __future__ import annotations

import random
from typing import List, Optional, Tuple

import lattice

from .common import RELATIVE_MOVES, Clock, Coords, energy, make_result, max_side, params_of


def genetic_algorithm(
    instance: dict,
    meter,
    pop_size: int = 50,
    generations: int = 60,
    crossover_prob: float = 0.85,
    mutation_prob: float = 0.15,
    tournament_k: int = 3,
    seed: Optional[int] = None,
    clock: Optional[Clock] = None,
) -> dict:
    """Genetic Algorithm for HP Protein Folding.

    Representation: Chromosome is a list of relative moves (length n-2).
    Fitness: higher is better. Valid folds: -E(S). Invalid folds (overlaps or outside the box):
    -collision_penalty - 100 * (number of overlaps / cells outside the box), so every valid fold
    ranks above every invalid one, and less-broken folds rank above more-broken ones.
    Operators:
    - Tournament selection
    - Single-point crossover
    - Direction mutation
    - Elitism (top 2 individuals preserved)
    """
    if seed is None:
        seed = instance.get("seed", 42)
    rng = random.Random(seed)
    hp = instance["hp"]
    n = len(hp)
    num_moves = max(0, n - 2)
    penalty = params_of(instance)["collision"]
    side = max_side(instance)
    clock = clock or Clock(instance)
    counts = {"valid": 0, "invalid": 0}

    def evaluate_chromosome(chrom: List[str]) -> Tuple[float, Coords, bool]:
        coords = lattice.relative_to_coordinates("".join(chrom))
        broken = lattice.count_collisions(coords)
        if side is not None and broken == 0:
            w, h = lattice.bounding_box_sides(coords)
            broken = max(0, w - side) + max(0, h - side)
        if broken == 0:
            counts["valid"] += 1
            return -energy(instance, coords), coords, True
        counts["invalid"] += 1
        return -penalty - broken * 100.0, coords, False

    # Initialize population
    population = []
    for _ in range(pop_size):
        meter.count()
        chrom = [rng.choice(RELATIVE_MOVES) for _ in range(num_moves)]
        fit, coords, valid = evaluate_chromosome(chrom)
        population.append({"chrom": chrom, "fitness": fit, "coords": coords, "valid": valid})

    best_individual = max(population, key=lambda ind: ind["fitness"])
    best_energy = energy(instance, best_individual["coords"]) if best_individual["valid"] else float("inf")
    if best_individual["valid"]:
        meter.record(best_energy)

    for gen in range(generations):
        if clock.over():
            break
        # Sort by fitness descending
        population.sort(key=lambda ind: ind["fitness"], reverse=True)

        if population[0]["valid"]:
            current_best_e = energy(instance, population[0]["coords"])
            if current_best_e < best_energy:
                best_energy = current_best_e
                best_individual = population[0]
                meter.record(best_energy)

        # Elitism: retain top 2
        new_population = [population[0], population[1]]

        while len(new_population) < pop_size:
            meter.count()

            # Tournament selection for parent 1
            cand1 = rng.sample(population, tournament_k)
            parent1 = max(cand1, key=lambda ind: ind["fitness"])["chrom"]

            # Tournament selection for parent 2
            cand2 = rng.sample(population, tournament_k)
            parent2 = max(cand2, key=lambda ind: ind["fitness"])["chrom"]

            # Crossover
            if rng.random() < crossover_prob and num_moves > 1:
                cx_point = rng.randint(1, num_moves - 1)
                child = parent1[:cx_point] + parent2[cx_point:]
            else:
                child = list(parent1)

            # Mutation
            for i in range(num_moves):
                if rng.random() < mutation_prob:
                    child[i] = rng.choice(RELATIVE_MOVES)

            fit, coords, valid = evaluate_chromosome(child)
            if not valid:
                meter.prune()

            new_population.append({"chrom": child, "fitness": fit, "coords": coords, "valid": valid})

        population = new_population

    final_best = max(population, key=lambda ind: ind["fitness"])
    final_coords = final_best["coords"] if final_best["valid"] else None
    survivors = [ind["coords"] for ind in population if ind["valid"]]   # valid folds of the last generation
    return make_result("genetic_algorithm", instance, final_coords, counts, clock, final_population=survivors)
