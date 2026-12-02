"""Tests for core search algorithms."""

import itertools
import random

import pytest
from vsi.measure import Meter

import generator
import algorithms
import lattice


@pytest.fixture
def small_instance():
    return generator.make_instance("small", seed=42)


@pytest.mark.parametrize(
    "algo_name",
    [
        "baseline",
        "beam_search",
        "branch_and_bound",
        "simulated_annealing",
        "genetic_algorithm",
        "hybrid_memetic",
    ],
)
def test_all_algorithms_run_and_valid(algo_name, small_instance):
    meter = Meter()
    algo_fn = algorithms.ALGORITHMS[algo_name]
    result = algo_fn(small_instance, meter)

    assert result is not None
    assert "coords" in result
    assert result["coords"] is not None
    assert len(result["coords"]) == small_instance["length"]
    assert result["valid"] is True
    assert lattice.is_valid_walk(result["coords"])

    # Verify meter tracked steps
    assert meter.evaluated > 0

    # Verify score function
    scored = algorithms.score(small_instance, result)
    assert scored["valid"] is True
    assert scored["energy"] <= 0


# ---------------------------------------------------------------------------
# Branch & Bound: exactness and the bound really pruning
# ---------------------------------------------------------------------------

def _brute_force_best_contacts(hp: str) -> int:
    """Enumerate every relative-move fold (3^(n-2)) and return the maximum number of H-H contacts."""
    best = 0
    for moves in itertools.product("FLR", repeat=len(hp) - 2):
        coords = lattice.relative_to_coordinates("".join(moves))
        if lattice.is_valid_walk(coords):
            best = max(best, len(lattice.hp_contacts(hp, coords)))
    return best


def _instance(hp: str) -> dict:
    return {"hp": hp, "length": len(hp), "theoretical_lower_bound": lattice.theoretical_energy_lower_bound(hp)}


def test_branch_and_bound_matches_brute_force():
    rng = random.Random(7)
    for _ in range(15):
        hp = "".join(rng.choice("HP") for _ in range(rng.randint(6, 11)))
        result = algorithms.branch_and_bound(_instance(hp), Meter())
        assert result["proven_optimal"] is True
        assert -result["energy"] == _brute_force_best_contacts(hp), hp


def test_future_capacity_is_admissible():
    """The bound may never be lower than what the rest of an optimal fold really adds."""
    rng = random.Random(3)
    for _ in range(10):
        hp = "".join(rng.choice("HP") for _ in range(rng.randint(6, 10)))
        future = algorithms.future_contact_capacity(hp)
        for moves in itertools.product("FLR", repeat=len(hp) - 2):
            coords = lattice.relative_to_coordinates("".join(moves))
            if not lattice.is_valid_walk(coords):
                continue
            contacts = lattice.hp_contacts(hp, coords)
            for k in range(len(hp)):
                added_later = sum(1 for i, j in contacts if j > k)
                assert added_later <= future[k]


def test_bound_prunes_and_finds_known_optimum():
    """n = 24 benchmark: known optimum is -9; Beam Search alone only reaches -8."""
    inst = generator.make_instance("n24", seed=0)
    beam = algorithms.beam_search(inst, Meter())
    bnb = algorithms.branch_and_bound(inst, Meter())
    assert bnb["pruned_bound"] > 0
    assert bnb["energy"] <= beam["energy"]
    assert bnb["energy"] == -9.0


def test_branch_and_bound_proves_n18():
    inst = generator.make_instance("n18", seed=0)
    result = algorithms.branch_and_bound(inst, Meter())
    assert result["proven_optimal"] is True
    assert result["energy"] == -8.0


def test_hybrid_never_worse_than_beam_search():
    for size in ("n18", "n24", "n36"):
        inst = generator.make_instance(size, seed=0)
        beam = algorithms.beam_search(inst, Meter())
        for seed in range(3):
            hybrid = algorithms.hybrid_memetic(dict(inst, seed=seed), Meter())
            assert hybrid["valid"] and hybrid["energy"] <= beam["energy"]
