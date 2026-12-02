"""Core algorithms for Protein Structure Prediction in the 2D HP Lattice Model.

Implemented Algorithms:
1. baseline: Random Search over valid self-avoiding walks.
2. beam_search: width-limited level-by-level tree search (heuristic, fast, no optimality guarantee).
3. branch_and_bound: exact depth-first B&B with an admissible parity/degree bound, warm-started by
   beam search; proves optimality when it finishes within its node budget.
4. simulated_annealing: Metropolis-Hastings local search using Madras-Sokal pivot moves and corner flips.
5. genetic_algorithm: Evolutionary search with relative move chromosomes, tournament selection, crossover & mutation.
6. hybrid_memetic: Combined GA exploration followed by SA local polishing.

Every algorithm takes (instance, meter). The instance dict holds:
- "hp"           the H/P sequence (required)
- "params"       energy parameters {"contact": -1.0, "collision": 1000.0, "compactness": 0.0}  (optional)
- "constraints"  structural constraints {"max_side": k}: the fold must fit in a k x k box  (optional)
- "time_limit"   maximum seconds for the run; the algorithm stops early and returns its best fold (optional)
- "seed"         random seed for the stochastic algorithms (optional, default 42)

All algorithms:
- Count explored states with meter.count() and pruned/rejected states with meter.prune()
- Track convergence with meter.record(best_energy)
- Return "valid_configs" / "invalid_configs": how many generated configurations (complete or partial)
  were valid, and how many overlapped or broke a constraint and were rejected
"""

from __future__ import annotations

import math
import random
import time
from typing import Any, Dict, List, Optional, Tuple

import lattice

RELATIVE_MOVES = ["F", "L", "R"]
DEFAULT_PARAMS = {"contact": -1.0, "collision": 1000.0, "compactness": 0.0}

Coords = List[Tuple[int, int]]


# ============================================================================
# Energy, constraints, time limit
# ============================================================================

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


def _result(name: str, instance: dict, coords: Optional[Coords], counts: dict, clock: Clock, **extra) -> dict:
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


# ============================================================================
# Helper Functions
# ============================================================================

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


def relative_moves_to_coords(moves: List[str]) -> Coords:
    """Convert relative move string or list to 2D coordinates."""
    return lattice.relative_to_coordinates("".join(moves))


# ============================================================================
# 1. Baseline Algorithm: Random Sampling
# ============================================================================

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

    return _result("baseline", instance, best_coords, counts, clock)


# ============================================================================
# Shared helpers for the systematic (tree) searches
# ============================================================================

def _new_contacts(hp: str, k: int, pos: Tuple[int, int], index: Dict[Tuple[int, int], int]) -> int:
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


def future_contact_capacity(hp: str) -> List[int]:
    """future[k] = upper bound on the contacts residues k+1 .. n-1 can still add.

    Admissible (never underestimates), so pruning with it never removes the optimum:
    - residue j (counted as the later end of a contact) has 4 lattice neighbours; one is j-1
      and, unless j is the last residue, one is j+1, so it can touch at most 2 (3 if j = n-1)
      earlier residues;
    - bipartite parity: j can only touch earlier H residues i with |i - j| odd and i <= j-3,
      so the capacity is also capped by how many such H residues exist.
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


def _grow_box(box: Tuple[int, int, int, int], pos: Tuple[int, int]) -> Tuple[int, int, int, int]:
    """Bounding box (min_x, max_x, min_y, max_y) after adding pos. A partial fold's box only grows,
    so a partial fold that is already too wide can be pruned safely."""
    return (min(box[0], pos[0]), max(box[1], pos[0]), min(box[2], pos[1]), max(box[3], pos[1]))


def _box_ok(box: Tuple[int, int, int, int], side: Optional[int]) -> bool:
    return side is None or (box[1] - box[0] < side and box[3] - box[2] < side)


# ============================================================================
# 2. Algorithm 1: Beam Search (systematic, width-limited, NOT exact)
# ============================================================================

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
        return _result("beam_search", instance, coords, counts, clock, **stats)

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
                new_box = _grow_box(box, pos)
                if not _box_ok(new_box, side):
                    stats["pruned_constraint"] += 1
                    counts["invalid"] += 1
                    meter.prune()
                    continue
                counts["valid"] += 1
                new_contacts = contacts + _new_contacts(hp, k, pos, index)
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
    return _result("beam_search", instance, coords, counts, clock, contacts_found=contacts,
                   final_beam=final, **stats)


# ============================================================================
# 3. Algorithm 2: Exact Branch & Bound (depth-first, admissible bound)
# ============================================================================

def branch_and_bound(instance: dict, meter, node_limit: int = 300_000) -> dict:
    """Exact depth-first Branch & Bound, warm-started with the Beam Search solution.

    1. Incumbent: Beam Search runs first, so the bound can prune from the very first node.
    2. Branch: place the next residue with a relative move F/L/R; branches are ordered by the
       contacts they gain right away (best first), so good folds are found early.
    3. Bound: contacts_so_far + future[k] (see future_contact_capacity), also capped by the global
       parity bound. If that cannot beat the incumbent, the whole subtree is cut ("pruned_bound").
    4. Symmetry, collisions and the box constraint are cut as in Beam Search.
    5. Stop early when the incumbent reaches the global upper bound (it is then optimal).

    B&B maximises the number of H-H contacts, i.e. it minimises E_interaction (exact for any
    contact < 0). With a compactness weight > 0 the total energy also has a structure term the
    bound does not cover, so `proven_optimal` is then only claimed for the interaction term
    (reported as False for the total).
    If the search finishes within `node_limit` nodes (and the time limit) the answer is PROVEN
    optimal. Otherwise it is an anytime result: the best fold found so far.
    Worst case time O(3^(n-2)) nodes (O(1) work per node), space O(n) (recursion path).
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
        return _result("branch_and_bound", instance, best_coords, counts, clock,
                       proven_optimal=exact_total, nodes=0, **stats)

    future = future_contact_capacity(hp)
    global_cap = -lattice.theoretical_energy_lower_bound(hp)
    nodes = 0
    complete = True

    coords = [(0, 0), (1, 0)]
    index = {(0, 0): 0, (1, 0): 1}

    def dfs(k: int, contacts: int, direction: Tuple[int, int], turned: bool, box) -> None:
        nonlocal best_contacts, best_coords, nodes, complete
        if k == n:
            if contacts > best_contacts:
                best_contacts = contacts
                best_coords = list(coords)
                meter.record(energy(instance, best_coords))
            return
        last = coords[-1]
        children = []
        for turn in RELATIVE_MOVES:
            if turn == "R" and not turned:
                stats["pruned_symmetry"] += 1
                meter.prune()
                continue
            ndir = lattice.RELATIVE_TURNS[turn](*direction)
            pos = (last[0] + ndir[0], last[1] + ndir[1])
            if pos in index:
                stats["pruned_collision"] += 1
                counts["invalid"] += 1
                meter.prune()
                continue
            new_box = _grow_box(box, pos)
            if not _box_ok(new_box, side):
                stats["pruned_constraint"] += 1
                counts["invalid"] += 1
                meter.prune()
                continue
            counts["valid"] += 1
            children.append((_new_contacts(hp, k, pos, index), pos, ndir, turned or turn != "F", new_box))
        children.sort(key=lambda c: c[0], reverse=True)      # branch ordering: greedy first
        for gained, pos, ndir, now_turned, new_box in children:
            if best_contacts >= global_cap:                  # incumbent is already optimal
                return
            if nodes >= node_limit or (nodes % 256 == 0 and clock.over()):
                complete = False
                return
            optimistic = min(contacts + gained + future[k], global_cap)
            if optimistic <= best_contacts:                  # bound: cannot beat the incumbent
                stats["pruned_bound"] += 1
                meter.prune()
                continue
            nodes += 1
            meter.count()
            coords.append(pos)
            index[pos] = k
            dfs(k + 1, contacts + gained, ndir, now_turned, new_box)
            coords.pop()
            del index[pos]

    dfs(2, 0, (1, 0), False, (0, 1, 0, 0))

    proven = (complete or best_contacts >= global_cap) and exact_total
    return _result("branch_and_bound", instance, best_coords, counts, clock,
                   proven_optimal=proven, nodes=nodes, **stats)


# ============================================================================
# 4. Algorithm 3: Simulated Annealing (Metropolis-Hastings Local Search)
# ============================================================================

def _anneal(instance: dict, meter, start: Coords, rng: random.Random, counts: dict, clock: Clock,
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


def _valid_start(instance: dict, rng: random.Random, attempts: int = 50) -> Optional[Coords]:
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

    start = _valid_start(instance, rng)
    if start is None:
        return _result("simulated_annealing", instance, None, counts, clock)
    best, _ = _anneal(instance, meter, start, rng, counts, clock, t_start, t_min, alpha,
                      steps_per_temp, pivot_prob=pivot_prob, record_start=True, pull_prob=pull_prob)
    return _result("simulated_annealing", instance, best, counts, clock)


# ============================================================================
# 5. Algorithm 4: Genetic Algorithm (Evolutionary Metaheuristic)
# ============================================================================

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
    return _result("genetic_algorithm", instance, final_coords, counts, clock, final_population=survivors)


# ============================================================================
# 6. Algorithm 5 (Advanced): Hybrid pipeline  GA -> Beam Search -> Simulated Annealing
# ============================================================================

def hybrid_memetic(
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
        start = _valid_start(instance, rng)
        if start is None:
            return _result("hybrid_memetic", instance, None, counts, clock)
        pool = [start]
    pool.sort(key=lambda c: energy(instance, c))
    starts = pool[:k]

    steps_per_temp = 30
    temps = max(1, sa_budget // len(starts) // steps_per_temp)
    alpha = (0.05 / t_start) ** (1 / temps)            # cooling that spends exactly the budget
    best, best_e = None, float("inf")
    for start in starts:
        coords, e = _anneal(instance, meter, start, rng, counts, clock, t_start=t_start, t_min=0.05,
                            alpha=alpha, steps_per_temp=steps_per_temp, pivot_prob=0.35,
                            record_start=best is None, pull_prob=0.50)
        if e < best_e:
            best, best_e = coords, e
    return _result("hybrid_memetic", instance, best, counts, clock, candidates=len(pool))


# ============================================================================
# Registration & Scoring
# ============================================================================

ALGORITHMS = {
    "baseline": baseline,
    "beam_search": beam_search,
    "branch_and_bound": branch_and_bound,
    "simulated_annealing": simulated_annealing,
    "genetic_algorithm": genetic_algorithm,
    "hybrid_memetic": hybrid_memetic,
}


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
