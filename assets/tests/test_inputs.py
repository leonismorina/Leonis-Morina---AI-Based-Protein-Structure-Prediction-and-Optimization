"""Tests for the program inputs (energy parameters, time limit, constraints) and outputs."""

import time

import pytest
from vsi.measure import Meter

import algorithms
import fold
import generator
import lattice


def _inst(hp, **extra):
    return {"hp": hp, "length": len(hp), "theoretical_lower_bound": lattice.theoretical_energy_lower_bound(hp),
            "seed": 0, **extra}


def test_energy_terms_add_up():
    hp = "HPPH"
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    terms = lattice.energy_terms(hp, square, contact=-2.0, collision=500.0, compactness=1.0)
    assert terms["interaction"] == -2.0                      # one H-H contact
    assert terms["collision"] == 0.0
    assert terms["structure"] == pytest.approx(0.5)          # Rg^2 of a unit square
    assert terms["total"] == pytest.approx(-1.5)
    overlap = [(0, 0), (1, 0), (1, 1), (0, 0)]
    assert lattice.energy_terms(hp, overlap, collision=500.0)["total"] == 500.0


def test_energy_parameters_are_used():
    inst = _inst("HPHPPHHPHPPH", params={"contact": -3.0})
    result = algorithms.branch_and_bound(inst, Meter())
    assert result["energy"] == -15.0                         # 5 contacts * -3


def test_invalid_energy_parameters_rejected():
    with pytest.raises(ValueError):
        algorithms.params_of({"params": {"contact": 1.0}})


@pytest.mark.parametrize("name", list(algorithms.ALGORITHMS))
def test_counts_valid_and_invalid_configurations(name):
    inst = generator.make_instance("n24", seed=0)
    result = algorithms.ALGORITHMS[name](dict(inst, seed=0), Meter())
    assert result["valid_configs"] > 0
    assert result["invalid_configs"] >= 0
    assert result["valid"]


@pytest.mark.parametrize("name", list(algorithms.ALGORITHMS))
def test_time_limit_is_respected(name):
    hp = generator.to_hp(generator.make_instance("n50", seed=0)["sequence"])
    inst = _inst(hp, time_limit=0.3)
    start = time.perf_counter()
    result = algorithms.ALGORITHMS[name](inst, Meter())
    assert time.perf_counter() - start < 1.5                 # stops close to the limit
    assert result["valid"]                                   # and still returns a full fold


@pytest.mark.parametrize("name", ["beam_search", "branch_and_bound", "simulated_annealing", "hybrid_memetic"])
def test_box_constraint_is_respected(name):
    inst = _inst("HPHPPHHPHPPHPHHPPH", constraints={"max_side": 5}, time_limit=2)
    result = algorithms.ALGORITHMS[name](inst, Meter())
    assert result["valid"]
    w, h = lattice.bounding_box_sides(result["coords"])
    assert w <= 5 and h <= 5


def test_fold_command_end_to_end(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rows = fold.main(["--sequence", "ACDEFGHIKLMNPQRSTVWY", "--algorithm", "branch_and_bound", "--no-png"])
    row = rows[0]
    assert row["valid"] and row["proven_optimal"] is True
    assert row["energy"] == -7.0
    assert row["valid_configs"] > 0 and row["explored"] > 0
    assert (tmp_path / "results" / "fold_summary.csv").exists()


def test_fold_command_rejects_bad_input():
    with pytest.raises(SystemExit):
        fold.main(["--sequence", "ACDXZ", "--no-png"])
    with pytest.raises(SystemExit):
        fold.main(["--hp", "HPHP", "--length", "7", "--no-png"])
