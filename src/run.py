"""Run every algorithm on proteins of increasing length, several seeds each.

Outputs (read by `python tasks.py plots` and `python tasks.py report`):
- results/runs.csv     one row per (instance, algorithm, seed): the raw measurements
- results/metrics.csv  one row per (instance, algorithm): mean over seeds, plus best / std of the energy
- results/history.csv  convergence (best energy over time) of the first seed

The protein sequence of an instance is fixed (seed 0); only the algorithms' random seed changes,
so the spread across seeds measures the algorithm, not the input. Beam Search and Branch & Bound
are deterministic, so they run once per instance.
"""

from __future__ import annotations

import argparse
import csv
import statistics
from pathlib import Path

from vsi.measure import Meter

import generator
from algorithms import ALGORITHMS, score

DETERMINISTIC = {"beam_search", "branch_and_bound"}
DEFAULT_SIZES = ["n12", "n18", "n24", "n36", "n50"]
RESULTS = Path("results")


def _write(path: Path, rows: list[dict]) -> None:
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _summary(inst_name: str, algo: str, runs: list[dict]) -> dict:
    def mean(key: str) -> float:
        return round(statistics.fmean(r[key] for r in runs), 4)

    energies = [r["energy"] for r in runs]
    return {
        "instance": inst_name,
        "algorithm": algo,
        "seconds": mean("seconds"),
        "peak_mb": mean("peak_mb"),
        "evaluated": round(mean("evaluated")),
        "pruned": round(mean("pruned")),
        "pruned_pct": round(mean("pruned_pct"), 2),
        "energy": round(statistics.fmean(energies), 2),           # mean energy over seeds
        "energy_best": min(energies),
        "energy_std": round(statistics.pstdev(energies), 2),
        "valid": f"{sum(r['valid'] for r in runs)}/{len(runs)}",
        "contacts": round(mean("contacts"), 2),
        "compactness": round(mean("compactness"), 2),
        "bound_gap": round(mean("bound_gap"), 2),
        "valid_configs": round(mean("valid_configs")),
        "invalid_configs": round(mean("invalid_configs")),
        "proven_optimal": all(r.get("proven_optimal") is True for r in runs),
        "pruned_bound": round(mean("pruned_bound")),
        "pruned_collision": round(mean("pruned_collision")),
        "pruned_beam": round(mean("pruned_beam")),
    }


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sizes", nargs="*", default=DEFAULT_SIZES, choices=list(generator.SIZES))
    parser.add_argument("--seeds", type=int, default=5, help="random seeds per stochastic algorithm")
    args = parser.parse_args(argv)

    runs, summary, history = [], [], []
    for size in args.sizes:
        instance = generator.make_instance(size, seed=0)
        for algo_name, algo in ALGORITHMS.items():
            seeds = [0] if algo_name in DETERMINISTIC else list(range(args.seeds))
            algo_runs = []
            for seed in seeds:
                inst = dict(instance, seed=seed)
                with Meter() as meter:
                    result = algo(inst, meter)
                row = {"instance": size, "algorithm": algo_name, "seed": seed, **meter.report(),
                       **score(inst, result)}
                row["proven_optimal"] = result.get("proven_optimal", "")
                for key in ("valid_configs", "invalid_configs", "pruned_bound", "pruned_collision", "pruned_beam"):
                    row[key] = result.get(key, 0)
                algo_runs.append(row)
                if seed == seeds[0]:
                    history += [{"instance": size, "algorithm": algo_name, "seconds": t, "evaluated": e, "value": v}
                                for t, e, v in meter.history]
            runs += algo_runs
            summary.append(_summary(size, algo_name, algo_runs))
            s = summary[-1]
            print(f"{size:4} {algo_name:20} E mean {s['energy']:7} best {s['energy_best']:6} "
                  f"std {s['energy_std']:5}  {s['seconds']:8}s  proven={s['proven_optimal']}")

    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "fronts.json").unlink(missing_ok=True)
    _write(RESULTS / "runs.csv", runs)
    _write(RESULTS / "metrics.csv", summary)
    _write(RESULTS / "history.csv", history)


if __name__ == "__main__":
    main()
