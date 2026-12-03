"""Protein sequences + HP-model helpers and benchmarks.

The HP model (hydrophobic / polar) is the classic simplified folding model: each amino acid is H or P;
a fold is a self-avoiding walk on a lattice; every pair of H residues that are lattice neighbours but not
consecutive in the chain contributes -1 to the energy.
"""

from __future__ import annotations

import random

import lattice

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
HYDROPHOBIC = set("AVILMFWC")  # Standard classification

# Experiment instances, named by chain length so charts read left -> right as n grows.
SIZES = {f"n{n}": n for n in (12, 18, 24, 36, 50)}

# Fixed HP test sequences (n = 50 has none: it is generated at random from the seed).
# The 24-mer is the classic Unger & Moult (1993) benchmark, whose known optimum is -9.
BENCHMARKS = {
    12: "HPHPPHHPHPPH",
    18: "HPHPPHHPHPPHPHHPPH",
    24: "HHPPHPPHPPHPPHPPHPPHPPHH",
    36: "PPPPPPHHPPHPPHPPHPPHPPHPPHHPPPPHPHHP",
}


def to_hp(sequence: str) -> str:
    """Convert amino acid sequence to HP string."""
    return "".join("H" if aa in HYDROPHOBIC else "P" for aa in sequence)


def make_instance(size: str, seed: int = 0) -> dict:
    """Generate an instance with protein sequence, HP representation, and size metadata."""
    length = SIZES[size]
    # If standard benchmark exists for this length, use it; otherwise generate random
    if length in BENCHMARKS:
        hp_seq = BENCHMARKS[length]
        # Reconstruct representative AA sequence matching the HP pattern
        rng = random.Random(seed)
        h_pool = list("AVILMFWC")
        p_pool = [aa for aa in AMINO_ACIDS if aa not in HYDROPHOBIC]
        seq = "".join(rng.choice(h_pool) if c == "H" else rng.choice(p_pool) for c in hp_seq)
    else:
        rng = random.Random(seed)
        seq = "".join(rng.choice(AMINO_ACIDS) for _ in range(length))
        hp_seq = to_hp(seq)

    theoretical_bound = lattice.theoretical_energy_lower_bound(hp_seq)
    return {
        "size": size,
        "length": length,
        "sequence": seq,
        "hp": hp_seq,
        "theoretical_lower_bound": theoretical_bound,
    }
