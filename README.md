# AI-Based Protein Structure Prediction and Optimization

Algorithm Design & Analysis project · Author: **Leonis Morina**

A protein is folded on a 2D grid so that its water-avoiding amino acids (**H**) touch each other as much as
possible. The number of possible folds grows exponentially, so the project designs, implements and compares
search algorithms that find good folds without trying them all.

**Main results**
- **Branch & Bound** finds and *proves* the best fold for short proteins ($n \le 18$), and finds the known
  optimum for the classic 24-residue benchmark.
- The **Hybrid** (Genetic Algorithm → Beam Search → Simulated Annealing) is the best heuristic overall: the best
  or tied-best mean energy at every protein length, with the same result on every random seed.
- **Pull moves** made Simulated Annealing much stronger on compact folds ($n = 50$: $-10.8 \to -12.4$).

Problem statement: [docs/PROBLEM.md](docs/PROBLEM.md) · Design decisions: [docs/DECISIONS.md](docs/DECISIONS.md) ·
Full results table: [docs/REPORT.md](docs/REPORT.md)

---

## Contents
1. [Quick start](#1-quick-start)
2. [Project structure](#2-project-structure)
3. [The problem and the model](#3-the-problem-and-the-model)
4. [Representation](#4-representation)
5. [Algorithms](#5-algorithms)
6. [Search-space reduction](#6-search-space-reduction)
7. [Local improvement moves](#7-local-improvement-moves)
8. [Using the program (input → output)](#8-using-the-program-input--output)
9. [Experiments](#9-experiments)
10. [Results](#10-results)
11. [Limitations](#11-limitations)
12. [Conclusions](#12-conclusions)

---

## 1. Quick start

Requires Python 3.10+.

```bash
python tasks.py setup      # install matplotlib + pytest
python tasks.py test       # run the 42 tests
python tasks.py demo       # guided tour on one small protein (start here)
python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY     # fold one protein with every algorithm
python tasks.py run        # all experiments: n = 12..50, 5 seeds (about 3 minutes)
python tasks.py plots      # charts -> docs/figures/, full table -> docs/REPORT.md
```

---

## 2. Project structure

```
src/
├── lattice.py                  the grid: coordinates, validity check, energy, moves (pivot, pull, corner)
├── generator.py                test proteins (H/P sequences)
├── algorithms/                 one file per algorithm
│   ├── common.py               energy function, constraints, time limit, result format
│   ├── tree.py                 the search tree shared by Beam Search and B&B (the F/L/R step)
│   ├── baseline.py             random sampling
│   ├── beam_search.py          Beam Search
│   ├── branch_and_bound.py     exact Branch & Bound
│   ├── simulated_annealing.py  Simulated Annealing
│   ├── genetic_algorithm.py    Genetic Algorithm
│   └── hybrid.py               GA → Beam Search → SA
├── fold.py                     the program: fold one protein you give it (section 8)
├── demo.py                     guided tour: model, search space, brute force vs B&B, moves, SA
├── run.py                      the experiments (section 9)
└── visualizer.py               picture of a fold (PNG)
tests/                          42 tests (correctness, optimality, limits, input/output)
docs/                           problem, decisions, results report, figures
results/                        raw experiment output (CSV, not committed)
assets/vsi/                     helper library (not written by me): time/memory measurement, charts, report table
tasks.py                        the commands from section 1
```

---

## 3. The problem and the model

We use the standard **HP model** (Dill, 1985):

- Each amino acid is either **H** (hydrophobic, avoids water) or **P** (polar, likes water).
  From a real sequence, `A V I L M F W C` become H and the rest become P.
- The protein is a chain placed on a **2D square grid**: consecutive amino acids sit in neighbouring cells,
  and **two amino acids can never share a cell**. Such a fold is called a self-avoiding walk.
- **Energy** (lower is better). Every pair of H residues that are grid neighbours but not neighbours in the
  chain is a *contact* worth $-1$. The full, configurable energy function is:

$$E(S) = \underbrace{c \cdot \#\text{H-H contacts}}_{E_{interaction}} + \underbrace{\lambda \cdot \#\text{overlaps}}_{E_{collision}} + \underbrace{w \cdot R_g^2}_{E_{structure}}$$

| Term | Meaning | Default |
|---|---|---|
| $E_{interaction}$ | attraction between H residues that touch | $c = -1$ |
| $E_{collision}$ | penalty for two residues in one cell; such a fold is **invalid** and is rejected (only the GA uses the penalty, to rank invalid chromosomes) | $\lambda = 1000$ |
| $E_{structure}$ | rewards compact folds ($R_g^2$ = squared radius of gyration) | $w = 0$ (pure HP model) |

All experiments use the defaults. The code is in [`lattice.energy_terms`](src/lattice.py).

**Why this is hard.** Finding the lowest-energy fold in the 2D HP model is **NP-complete** (Crescenzi et al.,
1998). A chain of length $n$ has about $3^{n-2}$ possible folds, e.g. $3^{34} \approx 1.7 \times 10^{16}$ for
$n = 36$, so trying all of them is impossible. Random folds also become invalid very quickly as $n$ grows.

![Best fold found for the 24-residue benchmark](docs/diagrams/best_folded_structure.png)

*The best fold for the 24-residue benchmark (energy $-9$, the known optimum). Red circles = H, blue squares = P,
dashed red lines = H-H contacts.*

---

## 4. Representation

A fold is stored in two equivalent ways ([`src/lattice.py`](src/lattice.py)):

- **Relative moves** `F` (forward), `L` (turn left), `R` (turn right), one per residue after the second.
  The first bond is always fixed to point right, so a fold that is only *rotated* is never counted twice, and the
  chain can never step straight back onto itself.
- **Coordinates**: a list of $(x, y)$ cells. A Python `set` / `dict` of occupied cells checks for overlaps and
  finds neighbours in $\mathcal{O}(1)$.

Invalid structures (two residues in one cell) are detected with `is_valid_walk` and are never accepted as
results.

**A small example** (`python tasks.py demo`, protein `PHPHPHPPHPHP`, $n = 12$): brute force checks all
$3^{10} = 59{,}049$ move sequences (30,073 of them valid) in 0.4 s and finds energy $-4$. Beam Search finds
only $-2$. Branch & Bound finds $-4$ and **proves** it after expanding just 163 nodes (0.006 s), because the
bound cuts 245 branches and overlaps cut 180.

---

## 5. Algorithms

Five search algorithms plus a random baseline, each in its own file in [`src/algorithms/`](src/algorithms/).

| Algorithm | Idea in one sentence | Finds the optimum? | Time |
|---|---|---|---|
| Baseline | Fold at random 200 times and keep the best. | no | $\mathcal{O}(S n)$ |
| Beam Search | Build the chain residue by residue, keep only the 40 best partial folds. | no | $\mathcal{O}(W n^2)$ |
| Branch & Bound | Try every branch, but cut a branch as soon as a bound *proves* it cannot win. | **yes** (if it finishes) | $\mathcal{O}(3^{n-2})$ worst case |
| Simulated Annealing | Change one fold step by step; early on also accept worse folds to escape traps. | no | $\mathcal{O}(K n)$ |
| Genetic Algorithm | Evolve a population of folds: select, cross over, mutate. | no | $\mathcal{O}(G P n)$ |
| Hybrid | GA and Beam Search find candidates, SA polishes the best three. | no | $\mathcal{O}(G P n + W n^2 + K n)$ |

$n$ = protein length, $S$ = samples, $W$ = beam width (40), $K$ = SA proposals (6840), $G$ = generations,
$P$ = population size.

### 5.1 Baseline: random sampling — [`baseline.py`](src/algorithms/baseline.py)
Grows 200 random self-avoiding walks and keeps the one with the lowest energy. It is the bar every other
algorithm must beat. Time $\mathcal{O}(S n)$, space $\mathcal{O}(n)$.

### 5.2 Beam Search — [`beam_search.py`](src/algorithms/beam_search.py)
Builds the chain one residue at a time. At each step every partial fold is extended with `F`, `L` and `R`;
extensions that overlap are dropped, and only the $W = 40$ best are kept, ranked by
$10 \cdot \text{contacts} - 0.1 \cdot R_g^2$ (contacts first, then compactness).

```text
Beam <- { first two residues }
for each next residue k:
    Children <- every fold in Beam extended by F, L or R that does not overlap
    Beam <- the 40 best Children
return the best fold in Beam
```

Fast and deterministic, but **not exact**: the cut to 40 can throw away the branch that leads to the optimum
(on $n = 18$ it finds $-6$; the optimum is $-8$). Time $\mathcal{O}(W n^2)$ (the extra $n$ is the $R_g^2$
ranking), space $\mathcal{O}(W n)$.

### 5.3 Exact Branch & Bound — [`branch_and_bound.py`](src/algorithms/branch_and_bound.py)
Depth-first search over the same tree, but a branch is cut **only with proof** that it cannot beat the best
fold found so far (the *incumbent*):

1. **Warm start:** Beam Search runs first; its fold is the first incumbent.
2. **Branch ordering:** children that gain contacts right away are tried first.
3. **Bound:** $UB = \text{contacts so far} + \sum_{j > k} \text{cap}(j)$, where $\text{cap}(j)$ is the most
   contacts residue $j$ can still make with earlier residues: 0 for P; for H at most 2 (3 for the last residue),
   because two of its four grid neighbours are its chain neighbours. Also, by parity (section 6), it can only
   touch earlier H residues at an odd distance. If $UB \le$ incumbent, the whole branch is cut.
4. **Stop early** when the incumbent reaches the global parity bound: it is then optimal.

```text
best <- BeamSearch()
DFS(fold, contacts):
    if fold is complete: keep it if it beats best; return
    for each non-overlapping next move, best-looking first:
        if contacts + gained + future[k] <= best.contacts: cut      # bound
        else DFS(fold + move, contacts + gained)
```

The bound never underestimates (each contact is counted once, at its later residue), so **the optimum is never
cut**. The tests check this against full enumeration. With a budget of 300,000 nodes, a search that finishes
returns `proven_optimal = True`. Time $\mathcal{O}(3^{n-2})$ in the worst case, space $\mathcal{O}(n)$.

### 5.4 Simulated Annealing — [`simulated_annealing.py`](src/algorithms/simulated_annealing.py)
Starts from a random valid fold and repeatedly proposes a small valid change (section 7: pivot 35%, pull 50%,
corner flip 15%). A better fold is always accepted; a worse one with probability $e^{-\Delta E / T}$. The
temperature $T$ falls from 5 to 0.05 ($T \leftarrow 0.98\,T$, 30 proposals per temperature, $K = 6840$ in
total). Early on, accepting worse folds lets the search escape local minima; at the end it only goes downhill.

```text
S <- random valid fold; T <- 5
while T > 0.05:
    repeat 30 times:
        S' <- pivot / pull / corner move of S          (skip if invalid)
        if E(S') <= E(S) or random() < exp(-(E(S') - E(S)) / T): S <- S'
    T <- 0.98 * T
return the best S seen
```

Time $\mathcal{O}(K n)$, space $\mathcal{O}(n)$.

### 5.5 Genetic Algorithm — [`genetic_algorithm.py`](src/algorithms/genetic_algorithm.py)
A population of $P = 50$ folds, each a string of moves `F/L/R`, evolves for $G = 60$ generations: tournament
selection ($k = 3$), one-point crossover ($p = 0.85$), mutation of each move ($p = 0.15$), and the 2 best are
kept unchanged (elitism). Fitness is $-E$; overlapping folds get $-1000 - 100 \cdot \text{overlaps}$, so every
valid fold ranks above every invalid one. Time $\mathcal{O}(G P n)$, space $\mathcal{O}(P n)$.

### 5.6 Hybrid: GA → Beam Search → SA — [`hybrid.py`](src/algorithms/hybrid.py)
The pipeline suggested in the brief:

```mermaid
flowchart LR
    GA["Genetic Algorithm<br/>diverse folds"] --> Pool
    Beam["Beam Search<br/>compact folds"] --> Pool
    Pool["Pool<br/>remove duplicates"] --> Top["Keep the 3<br/>strongest"]
    Top --> SA["Simulated Annealing<br/>from each of the 3"]
    SA --> Best["Best fold"]
```

The SA stage uses the **same total budget as plain SA** (6840 proposals), starting cooler ($T_0 = 2$) because
the candidates are already good. Since Beam Search's best fold is one of the starts, the hybrid is **never worse
than Beam Search**. Time $\mathcal{O}(G P n + W n^2 + K n)$, space $\mathcal{O}(P n + W n)$.

*Development note:* the first version (GA → a short SA with pivot moves only) was worse than plain SA. Its SA
stage was 8 times shorter, and pivot moves cannot change a compact fold. Adding Beam Search as a source of
candidates and pull moves to SA fixed both problems.

---

## 6. Search-space reduction

| Technique | Where | Effect |
|---|---|---|
| **Relative moves + fixed first bond** | all tree searches | removes the 4 rotations and the step back: $4^{n-1} \to 3^{n-2}$ folds |
| **Mirror symmetry** | Beam, B&B | the first turn that is not `F` must be `L` (an `R`-first fold is the mirror of an `L`-first one): the tree is halved |
| **Overlap pruning** | Beam, B&B | a step onto an occupied cell is cut at once, $\mathcal{O}(1)$ |
| **Parity bound** | B&B | the grid is a checkerboard: two residues can only touch if their distance in the chain is **odd**, which limits the possible contacts |
| **Bound pruning** | B&B | cuts every branch that cannot beat the incumbent; on $n = 24$: **473,709** branches cut |
| **Beam width** | Beam | keeps only 40 partial folds per level; fast, but *not* safe (may cut the optimum) |
| **Branch ordering** | B&B | tries promising moves first, so good incumbents are found early and the bound cuts more |

**Effect in practice:** on $n = 18$, B&B proves the optimum after only **32,305** nodes, out of about
$2.2 \times 10^7$ move sequences left after the symmetry reductions. The worst case is still exponential: from
$n = 24$ on, the parity bound is too loose, and B&B uses its full 300,000-node budget.

---

## 7. Local improvement moves

All moves keep the fold valid; a move that would create an overlap is rejected
([`src/lattice.py`](src/lattice.py)).

| Move | What it does | Good for |
|---|---|---|
| **Pivot** (Madras & Sokal) | rotates the whole tail of the chain by 90° or 180° around one residue | big jumps while the fold is open |
| **Pull** (Lesh, Mitzenmacher & Whitesides, 2003) | moves one residue to a free diagonal cell; the rest of the chain follows until it is connected again | changing **compact** folds, where almost every pivot collides; needs only two free cells |
| **Corner flip** | flips a residue at a right-angle corner to the opposite corner | small local adjustments |

Adding pull moves raised SA's mean energy from $-5.8$ to $-7.6$ on $n = 18$ and from $-10.8$ to $-12.4$ on
$n = 50$, with the same number of proposals.

---

## 8. Using the program (input → output)

```bash
python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY --time-limit 5
```

| Input | Option | Default |
|---|---|---|
| Amino-acid sequence | `--sequence ACDEF...`, or an H/P sequence with `--hp HPHPPH...` | — |
| Protein length | `--length N` (checks the length, or makes a random protein of length N) | sequence length |
| Energy parameters | `--contact`, `--collision`, `--compactness` (section 3) | -1, 1000, 0 |
| Maximum time | `--time-limit SECONDS` per algorithm | none |
| Structural constraint | `--max-side K`: the fold must fit in a K × K box | none |
| Algorithm | `--algorithm all` or one name, e.g. `branch_and_bound` | all |

**Output** for every algorithm: the structure (ASCII drawing, coordinates, PNG in `results/`), the energy split
into its three terms, the configurations explored, how many valid and invalid configurations were generated,
the time and the peak memory. At the end it prints a comparison table, also saved to
`results/fold_summary.csv`.

Example: the sequence from the brief (`ACDEFGHIKLMNPQRSTVWY` → `HHPPHPPHPHHPPPPPPHHP`):

```text
algorithm            energy  contacts  explored  valid_configs  invalid_configs  pruned_pct  seconds  proven_optimal
baseline             -4.0    4         200       200            0                0.0         0.07
beam_search          -6.0    6         1726      1395           331              39.25       0.15
branch_and_bound     -7.0    7         8826      20492          2526             63.44       0.38     True
simulated_annealing  -7.0    7         6840      2758           3730             37.37       0.42
genetic_algorithm    -4.0    4         2930      1430           1500             33.33       0.56
hybrid               -6.0    6         9936      4981           4603             36.49       0.73
```

*Explored* = states the algorithm expanded or evaluated. *Valid / invalid* = candidate configurations it
generated (for B&B this includes children the bound cut afterwards, so it can be larger than *explored*).

---

## 9. Experiments

| Protein | $n$ | H/P sequence | Best known energy |
|---|---|---|---|
| `n12` | 12 | `HPHPPHHPHPPH` | $-5$ (proven) |
| `n18` | 18 | `HPHPPHHPHPPHPHHPPH` | $-8$ (proven by our B&B) |
| `n24` | 24 | `HHPPHPPHPPHPPHPPHPPHPPHH` | $-9$ (Unger & Moult 1993 benchmark) |
| `n36` | 36 | `PPPPPPHHPPHPPHPPHPPHPPHPPHHPPPPHPHHP` | $-9$ (best found here) |
| `n50` | 50 | random sequence (seed 0) | $-13$ (best found here) |

- The random algorithms (Baseline, SA, GA, Hybrid) run with **5 seeds**; we report the mean, the best and the
  standard deviation. Beam Search and B&B are deterministic and run once.
- Budgets: Baseline 200 samples · Beam width 40 · B&B 300,000 nodes · SA 6840 proposals · GA 50 × 60 ·
  Hybrid GA 40 × 35 + Beam + 6840 SA proposals.
- Measured: energy, validity, explored / valid / invalid configurations, pruned (total and per technique),
  time, peak memory, convergence. Code: [`src/run.py`](src/run.py); every run is in `results/runs.csv`, and
  the full table is in [docs/REPORT.md](docs/REPORT.md).

---

## 10. Results

Mean energy over 5 seeds, best in brackets (lower is better). **Bold** = best on that protein; ✔ = proven optimal.

| | Baseline | Beam Search | Branch & Bound | Sim. Annealing | Genetic Alg. | Hybrid |
|---|---|---|---|---|---|---|
| $n=12$ | -3.6 (-4) | **-5** | **-5** ✔ | -4.8 (**-5**) | -4.8 (**-5**) | **-5.0** |
| $n=18$ | -5.0 (-6) | -6 | **-8** ✔ | -7.6 (**-8**) | -5.6 (-6) | **-8.0** |
| $n=24$ | -4.6 (-5) | -8 | **-9** | -8.0 (**-9**) | -6.4 (-8) | -8.0 |
| $n=36$ | -4.8 (-5) | **-9** | **-9** | -8.0 (-8) | -5.2 (-6) | **-9.0** |
| $n=50$ | -6.4 (-7) | **-13** | **-13** | -12.4 (**-13**) | -5.4 (-7) | **-13.0** |
| Time $n = 12 \to 50$ | 0.01 → 0.13 s | 0.03 → 0.40 s | 0.03 → 9.0 s | 0.14 → 0.41 s | 0.20 → 0.47 s | 0.31 → 0.83 s |
| Memory ($n = 50$) | 0.01 MB | 0.36 MB | 0.36 MB | 0.02 MB | 0.44 MB | 0.40 MB |

| Energy by protein length | Time by protein length |
|---|---|
| ![energy](docs/figures/quality_energy.png) | ![time](docs/figures/scaling_seconds.png) |
| **Convergence ($n = 18$)** | **Memory by protein length** |
| ![convergence](docs/figures/convergence_n18.png) | ![memory](docs/figures/scaling_peak_mb.png) |

**What the results show**
1. **Branch & Bound is the only method that proves the optimum** ($n = 12$ and $18$). On $n = 24$ it finds the
   known optimum $-9$, but cannot prove it within its budget. Its time grows exponentially, as the theory predicts.
2. **The Hybrid is the best heuristic:** its mean energy is the best (or tied best) on all five lengths, its
   standard deviation is 0, and it finds the optimum $-8$ on $n = 18$ in every run. The cost is about twice
   the time of plain SA.
3. **Beam Search** gives the best quality per second on long proteins; its time grows polynomially, fitting
   $\mathcal{O}(W n^2)$. But it misses the optimum on $n = 18$.
4. **Simulated Annealing** with pull moves is the strongest single random method, though the result still depends
   on the seed (on $n = 24$: from $-7$ to $-9$).
5. **The Genetic Algorithm scales worst:** on $n = 50$ about 93% of its children overlap and are invalid, and it
   is even worse than random sampling. In the hybrid it is only a source of diverse candidates.
6. **Memory stays below 0.5 MB** for every method: SA and B&B store one path, $\mathcal{O}(n)$; the population
   methods and Beam Search store $\mathcal{O}(P n)$ / $\mathcal{O}(W n)$.

---

## 11. Limitations

- **B&B on long proteins:** above $n \approx 20$ the parity bound is too loose to finish; a tighter bound would
  prune more.
- **Hybrid on long proteins:** for $n \ge 24$ its SA stage does not improve Beam Search's fold (a 4 times larger
  budget did not help either).
- **Model:** a 2D grid with two amino-acid types is a strong simplification of real 3D proteins. It could be
  extended to a 3D grid or a 20-letter energy matrix.

---

## 12. Conclusions

- The problem was modelled as a self-avoiding walk on a 2D grid with a configurable HP energy function; invalid
  structures are detected and rejected.
- Five search algorithms and a baseline were implemented and compared on proteins of 12 to 50 residues, with
  5 seeds, on quality, time, memory, explored and pruned states, and convergence.
- Symmetry breaking, overlap pruning and an admissible parity bound make exact search possible for short
  proteins; pull moves make local search work on compact folds.
- Exact Branch & Bound is best for short proteins (it proves the optimum); the GA → Beam Search → SA hybrid is the
  best heuristic for longer ones.

---

### Tools used
- **VSI** (https://github.com/andikuqi/vsi): measurement of time and memory, chart generation and the initial
  project template.
- **My own work:** the problem model, the algorithms, the bound and the search-space reductions, the moves,
  the experiments and this report.
