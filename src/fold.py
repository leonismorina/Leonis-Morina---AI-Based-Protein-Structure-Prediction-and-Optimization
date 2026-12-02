"""Fold one protein: the program's main input -> output interface.

Input
    --sequence   amino-acid sequence, e.g. ACDEFGHIKLMNPQRSTVWY (mapped to H/P: AVILMFWC are H)
    --hp         or an H/P sequence directly, e.g. HPHPPHHPHPPH
    --length     protein length: checks the sequence length, or (without a sequence) generates a
                 random sequence of that length (--seed)
    --contact / --collision / --compactness
                 energy parameters: E(S) = contact * #H-H contacts + collision * #overlaps
                                         + compactness * Rg^2
    --time-limit maximum seconds per algorithm (the computational budget)
    --max-side   optional structural constraint: the fold must fit in a k x k box
    --algorithm  one algorithm name, or "all" (default) to compare them

Output (per algorithm): the predicted structure (ASCII + PNG), the final energy and its terms,
configurations explored, valid and invalid configurations, pruned %, time, memory, and a
comparison table of all algorithms. Also saved to results/fold_summary.csv.

Examples
    python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY
    python tasks.py fold --hp HPHPPHHPHPPHPHHPPH --algorithm branch_and_bound --time-limit 5
    python tasks.py fold --length 40 --seed 3 --compactness 0.2 --max-side 8
"""

from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

from vsi.measure import Meter

import algorithms
import generator
import lattice

RESULTS = Path("results")


def build_instance(args: argparse.Namespace) -> dict:
    if args.sequence and args.hp:
        raise SystemExit("Give either --sequence or --hp, not both.")
    if args.sequence:
        seq = args.sequence.strip().upper()
        bad = sorted(set(seq) - set(generator.AMINO_ACIDS))
        if bad:
            raise SystemExit(f"Unknown amino-acid letters: {''.join(bad)} (allowed: {generator.AMINO_ACIDS})")
        hp = generator.to_hp(seq)
    elif args.hp:
        hp = args.hp.strip().upper()
        if set(hp) - {"H", "P"}:
            raise SystemExit("--hp may only contain the letters H and P.")
        seq = hp
    elif args.length:
        rng = random.Random(args.seed)
        seq = "".join(rng.choice(generator.AMINO_ACIDS) for _ in range(args.length))
        hp = generator.to_hp(seq)
    else:
        raise SystemExit("Give a protein: --sequence, --hp, or --length (random sequence).")
    if args.length and len(hp) != args.length:
        raise SystemExit(f"--length {args.length} does not match the sequence length {len(hp)}.")
    if len(hp) < 3:
        raise SystemExit("The protein needs at least 3 residues.")
    if args.max_side is not None and args.max_side * args.max_side < len(hp):
        raise SystemExit(f"A {args.max_side}x{args.max_side} box has fewer cells than {len(hp)} residues.")

    instance = {
        "sequence": seq,
        "hp": hp,
        "length": len(hp),
        "theoretical_lower_bound": lattice.theoretical_energy_lower_bound(hp),
        "params": {"contact": args.contact, "collision": args.collision, "compactness": args.compactness},
        "constraints": {"max_side": args.max_side} if args.max_side else {},
        "time_limit": args.time_limit,
        "seed": args.seed,
    }
    try:
        algorithms.params_of(instance)
    except ValueError as err:
        raise SystemExit(str(err))
    return instance


def run_one(name: str, instance: dict) -> dict:
    with Meter() as meter:
        result = algorithms.ALGORITHMS[name](instance, meter)
    report = meter.report()
    row = {"algorithm": name, "valid": result["valid"]}
    if result["valid"]:
        terms = lattice.energy_terms(instance["hp"], result["coords"], **algorithms.params_of(instance))
        row.update({
            "energy": round(terms["total"], 4),
            "E_interaction": round(terms["interaction"], 4),
            "E_collision": round(terms["collision"], 4),
            "E_structure": round(terms["structure"], 4),
            "contacts": len(lattice.hp_contacts(instance["hp"], result["coords"])),
        })
    else:
        row.update({"energy": "", "E_interaction": "", "E_collision": "", "E_structure": "", "contacts": ""})
    row.update({
        "explored": report["evaluated"],
        "valid_configs": result["valid_configs"],
        "invalid_configs": result["invalid_configs"],
        "pruned": report["pruned"],
        "pruned_pct": report["pruned_pct"],
        "seconds": report["seconds"],
        "peak_mb": report["peak_mb"],
        "timed_out": result["timed_out"],
        "proven_optimal": result.get("proven_optimal", ""),
    })
    return {"row": row, "coords": result["coords"]}


def print_structure(instance: dict, name: str, out: dict) -> None:
    row = out["row"]
    print(f"\n=== {name} ===")
    if not row["valid"]:
        print("No valid structure found (try a larger --time-limit or a looser --max-side).")
    else:
        print(lattice.format_ascii_lattice(instance["hp"], out["coords"]))
        print(f"Energy E(S) = {row['energy']}  (interaction {row['E_interaction']}, collision "
              f"{row['E_collision']}, structure {row['E_structure']}), H-H contacts: {row['contacts']}")
        print("Coordinates: " + " ".join(f"{x},{y}" for x, y in out["coords"]))
    print(f"Configurations explored: {row['explored']}  |  valid: {row['valid_configs']}  |  invalid "
          f"(overlap / outside box): {row['invalid_configs']}  |  pruned: {row['pruned']} ({row['pruned_pct']}%)")
    extra = "  |  stopped by the time limit" if row["timed_out"] else ""
    if row["proven_optimal"] != "":
        extra += f"  |  proven optimal: {row['proven_optimal']}"
    print(f"Time: {row['seconds']} s  |  Peak memory: {row['peak_mb']} MB{extra}")


def print_table(rows: list[dict]) -> None:
    cols = ["algorithm", "energy", "contacts", "explored", "valid_configs", "invalid_configs",
            "pruned_pct", "seconds", "peak_mb", "proven_optimal"]
    widths = {c: max(len(c), *(len(str(r[c])) for r in rows)) for c in cols}
    print("\n=== Comparison ===")
    print("  ".join(c.ljust(widths[c]) for c in cols))
    for r in rows:
        print("  ".join(str(r[c]).ljust(widths[c]) for c in cols))


def main(argv=None) -> list[dict]:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sequence", help="amino-acid sequence (20-letter alphabet)")
    parser.add_argument("--hp", help="H/P sequence")
    parser.add_argument("--length", type=int, help="protein length (check, or random sequence)")
    parser.add_argument("--contact", type=float, default=-1.0, help="energy of one H-H contact (< 0), default -1")
    parser.add_argument("--collision", type=float, default=1000.0, help="penalty per overlap (> 0), default 1000")
    parser.add_argument("--compactness", type=float, default=0.0, help="weight of Rg^2 in the energy (>= 0), default 0")
    parser.add_argument("--time-limit", type=float, default=None, help="max seconds per algorithm")
    parser.add_argument("--max-side", type=int, default=None, help="constraint: fold must fit in a k x k box")
    parser.add_argument("--algorithm", default="all", choices=["all", *algorithms.ALGORITHMS])
    parser.add_argument("--seed", type=int, default=0, help="random seed (stochastic algorithms, random sequence)")
    parser.add_argument("--no-png", action="store_true", help="do not save PNG pictures")
    args = parser.parse_args(argv)

    instance = build_instance(args)
    names = list(algorithms.ALGORITHMS) if args.algorithm == "all" else [args.algorithm]
    print(f"Sequence: {instance['sequence']}")
    print(f"HP model: {instance['hp']}  (n = {instance['length']}, parity bound on contacts: "
          f"{-instance['theoretical_lower_bound']})")
    print(f"Energy:   E(S) = {args.contact} * contacts + {args.collision} * overlaps + {args.compactness} * Rg^2"
          + (f"   |  constraint: fits in {args.max_side}x{args.max_side}" if args.max_side else "")
          + (f"   |  time limit: {args.time_limit} s per algorithm" if args.time_limit else ""))

    RESULTS.mkdir(exist_ok=True)
    rows = []
    for name in names:
        out = run_one(name, instance)
        print_structure(instance, name, out)
        if out["row"]["valid"] and not args.no_png:
            import visualizer
            path = visualizer.plot_conformation(instance["hp"], out["coords"], title=f"{name} (n = {instance['length']})",
                                                output_path=str(RESULTS / f"fold_{name}.png"))
            print(f"Picture: {path}")
        rows.append(out["row"])

    if len(rows) > 1:
        print_table(rows)
    with (RESULTS / "fold_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nSaved: {RESULTS / 'fold_summary.csv'}")
    return rows


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass
    main()
