"""Search algorithms for 2D HP protein folding, one file per algorithm.

    baseline.py             random sampling (the bar to beat)
    beam_search.py          Beam Search (fast, heuristic)
    branch_and_bound.py     exact Branch & Bound (proves the optimum)
    simulated_annealing.py  Simulated Annealing with pivot, pull and corner moves
    genetic_algorithm.py    Genetic Algorithm
    hybrid.py               Hybrid: GA -> Beam Search -> SA
    common.py               energy function, constraints, time limit, result format

Every algorithm is a function algorithm(instance, meter) -> result dict. The instance holds
"hp" (the H/P sequence) and optionally "params" (energy), "constraints", "time_limit", "seed".
The result holds "coords", "energy", "valid", "valid_configs", "invalid_configs", "timed_out".
"""

from .baseline import baseline
from .beam_search import beam_search
from .branch_and_bound import branch_and_bound, future_contact_capacity
from .common import (DEFAULT_PARAMS, RELATIVE_MOVES, Clock, energy, fits, generate_random_valid_walk,
                     is_valid, params_of, score)
from .genetic_algorithm import genetic_algorithm
from .hybrid import hybrid
from .simulated_annealing import simulated_annealing

ALGORITHMS = {
    "baseline": baseline,
    "beam_search": beam_search,
    "branch_and_bound": branch_and_bound,
    "simulated_annealing": simulated_annealing,
    "genetic_algorithm": genetic_algorithm,
    "hybrid": hybrid,
}

__all__ = ["ALGORITHMS", "DEFAULT_PARAMS", "RELATIVE_MOVES", "Clock", "baseline", "beam_search", "branch_and_bound",
           "energy", "fits", "future_contact_capacity", "generate_random_valid_walk", "genetic_algorithm", "hybrid",
           "is_valid", "params_of", "score", "simulated_annealing"]
