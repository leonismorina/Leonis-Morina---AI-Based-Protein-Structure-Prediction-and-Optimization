# Design decisions log

## 2026-11-19 — Relative Move Chain Representation & Self-Avoiding Walk Model
- **What**: Modeled 2D lattice protein folding using relative directional turns (`F`: Forward, `L`: Turn Left, `R`: Turn Right) rather than absolute directions (`U, D, L, R`).
- **Why**: Absolute direction encoding suffers from 4-fold rigid rotational symmetries in the plane (i.e. rotating the same conformation by 90°, 180°, or 270° yields identical energy but 4 distinct coordinate sequences). Relative moves eliminate rigid rotational degrees of freedom, instantly reducing the theoretical search space from $4^{n-1}$ down to $3^{n-2}$.
- **Complexity**: Time $\mathcal{O}(n)$ to generate coordinates and $\mathcal{O}(n)$ to verify self-avoiding collisions using hash sets. Space $\mathcal{O}(n)$.
- **Alternatives tried / rejected**: Absolute coordinate strings (`U, D, L, R`) were evaluated initially, but produced massive duplicate states and bloated tree branching factors in constructive search.

## 2026-11-19 — Energy Function with Topological H-H Contacts & Bipartite Parity Property
- **What**: Implemented standard Dill HP energy model: $E = -\sum_{(i, j) \in \text{contacts}} 1$, where non-consecutive Hydrophobic residues ($|i - j| > 1$) at Manhattan distance 1 contribute -1.0. Also derived theoretical lower bounds using the bipartite graph property of 2D square lattices (residues on even lattice parity can only contact residues on odd lattice parity).
- **Why**: Accurately reflects hydrophobic collapse, the primary driving force in globular protein folding. The bipartite parity bound provides an admissible heuristic for branch-and-bound pruning.
- **Complexity**: $\mathcal{O}(n)$ contact detection using a spatial hash map index. Parity bound calculation runs in $\mathcal{O}(n)$ time and $\mathcal{O}(1)$ auxiliary space.
- **Alternatives tried / rejected**: Pairwise all-pairs distance checking ($\mathcal{O}(n^2)$) was rejected in favor of coordinate hash indexing ($\mathcal{O}(n)$).

## 2026-11-19 — Algorithm 1: Beam Search
- **What**: Level-by-level tree search with relative moves, collision pruning, mirror symmetry breaking (first non-F turn must be L) and a beam of $W = 40$ partial folds ranked by contacts, then compactness.
- **Why**: Fast and deterministic, with polynomial time; a good fold for long chains and a warm start for B&B.
- **Complexity**: Time $\mathcal{O}(W n^2)$ (the ranking computes $R_g^2$ in $\mathcal{O}(n)$); Space $\mathcal{O}(W \cdot n)$.
- **Limitation**: The beam cut is not a safe reduction. On $n = 18$ it reaches $-6$, while the proven optimum is $-8$.

## 2026-12-02 — Algorithm 2: Exact Branch & Bound (replaces the "pruned beam search" that was labelled B&B)
- **What was wrong**: The first version called the beam search "Branch & Bound", but its bound check could never fire: the incumbent only existed after the last level, so `pruned_bound` was always 0. All of its pruning came from collisions and the beam cut. The report claimed the parity bound pruned 39.4%, which was not true.
- **What**: Depth-first B&B, warm-started with the Beam Search fold as the incumbent. Children are ordered by the contacts they gain right away. The bound is `contacts so far + future[k]`, capped by the global parity bound, where `future[k]` sums, over the remaining residues $j$, the most contacts $j$ can make with earlier residues (2, or 3 for the last residue, and never more than the earlier opposite-parity H residues at $i \le j-3$). There is a node budget of 300,000, and the result has a `proven_optimal` flag.
- **Why**: It is the only method that can *prove* optimality. The bound is admissible (each contact is counted once, at its later residue), and this is checked against full enumeration in `test_future_capacity_is_admissible` and `test_branch_and_bound_matches_brute_force`.
- **Effect**: Proves $-8$ on $n = 18$ in 32,305 nodes (1.0 s). Reaches the known optimum $-9$ on $n = 24$ (Beam Search: $-8$), with 473,709 subtrees cut by the bound.
- **Complexity**: Worst case $\mathcal{O}(3^{n-2})$ nodes with $\mathcal{O}(1)$ work each; Space $\mathcal{O}(n)$ recursion plus the $\mathcal{O}(W n)$ warm start.
- **Alternatives rejected**: Bound `2 × remaining H` alone (looser: it ignores parity and the last-residue case). No warm start (the bound cannot prune until the first complete fold is found deep in the tree).

## 2026-12-02 — Experiments: 5 seeds and 5 chain lengths
- **What**: $n = 12, 18, 24, 36, 50$; the stochastic algorithms run with seeds 0–4 (mean, best and std reported); the deterministic ones run once. The protein sequence is fixed per instance, so only the algorithm's randomness varies.
- **Why**: A single seed made the SA/GA/Hybrid comparison depend on luck. For example, SA on $n = 50$ ranges from $-9$ to $-12$. Three sizes were too few points for a scaling chart.

## 2026-11-19 — Algorithm 3: Simulated Annealing with Pivot Moves & Corner Flips (move mix updated 2026-12-02, see "Pull moves" below)
- **What**: Stochastic local search using the Metropolis-Hastings criterion ($P(\text{accept}) = e^{-\Delta E / T}$) with 70% Madras-Sokal Pivot moves and 30% local corner flips (crankshaft moves).
- **Why**: Pivot moves provide large ergodic jumps across folding conformational space, preventing the search from getting trapped in shallow local minima, while corner flips perform fine-grained local compactification.
- **Complexity**: Time $\mathcal{O}(K \cdot n)$ where $K$ is total temperature steps; Space $\mathcal{O}(n)$ to store current and candidate coordinates.
- **Alternatives tried / rejected**: Single-locus point mutations on relative move strings frequently break self-avoiding walk validity; pivot moves rotate entire subchains while preserving interior chain topology.

## 2026-11-19 — Algorithm 4: Genetic Algorithm with Elitism & Tournament Selection
- **What**: Population-based metaheuristic maintaining 50 candidate chromosomes, 1-point crossover, direction mutations, and elitism of the top 2 solutions.
- **Why**: Explores multiple distinct basins of attraction simultaneously through recombination of partially folded hydrophobic motifs.
- **Complexity**: Time $\mathcal{O}(G \cdot P \cdot n)$ where $G$ is generations and $P$ is population size; Space $\mathcal{O}(P \cdot n)$.
- **Alternatives tried / rejected**: Pure random walk GA without collision penalties resulted in invalid conformations. Adding heavy collision penalty allowed smooth gradient guidance toward valid compact states.

## 2026-11-19 — Algorithm 5: Hybrid Memetic Algorithm (GA + SA Local Polish) (replaced 2026-12-02 by GA → Beam → SA, see below)
- **What**: Combined multi-stage pipeline: GA executes broad global exploration across generations to locate optimal topological basins, followed by a low-temperature Simulated Annealing quenching phase that polishes the structure to local optimality.
- **Why**: Directly addresses the exploration vs exploitation trade-off: GA provides robust exploration without premature stagnation, while SA guarantees rapid local descent.
- **Complexity**: Time $\mathcal{O}(G_{eff} \cdot P \cdot n + K_{sa} \cdot n)$; Space $\mathcal{O}(P \cdot n)$.
- **Alternatives tried / rejected**: Pure local search alone often gets stuck in early sub-optimal compact folds with trapped polar residues.

## 2026-12-02 — Program interface: input parameters, time limit, constraints, valid/invalid counts
- **What**: `python tasks.py fold` (src/fold.py) takes a sequence (`--sequence`, `--hp` or `--length`), the energy parameters (`--contact`, `--collision`, `--compactness`), a time limit per algorithm (`--time-limit`) and an optional box constraint (`--max-side K`). It prints and saves the structure, the energy terms, explored / valid / invalid configurations, time, memory and a comparison table.
- **Energy**: $E(S) = \epsilon_c \cdot \#HH + \lambda \cdot \#overlaps + w \cdot R_g^2$ (`lattice.energy_terms`). The defaults (-1, 1000, 0) are the classic HP model, so all earlier experiments are unchanged (checked: identical energies, states and pruning counts).
- **Time limit**: each algorithm checks a wall clock and returns its best valid fold so far. Beam Search finishes the remaining levels with width 1, so it always returns a complete fold. B&B then reports `proven_optimal = False`. The hybrid gives at most 60% of the time to its GA stage.
- **Constraint**: a partial fold's bounding box only grows, so Beam Search and B&B can prune a too-wide partial fold safely (`pruned_constraint`). SA, GA and the hybrid treat a fold outside the box as an invalid configuration.
- **Valid / invalid counts**: every generated candidate is counted: tree children, SA proposals, GA chromosomes, baseline samples. A corner flip at a residue that is not a corner creates no configuration, so it is not counted.
- **Limitation**: with `compactness > 0`, B&B's bound covers only the contact term, so optimality is not claimed.

## 2026-12-02 — Pull moves in SA, and the hybrid rebuilt as GA → Beam Search → SA
- **Problem**: the first hybrid (GA → short SA with pivots) was worse than plain SA (n = 50: -7.4 vs -10.8). There were two causes. Its SA phase was about 8 times shorter. And pivot moves cannot change a compact fold: almost every tail rotation collides. A test confirmed this: giving SA 30,000 proposals from Beam Search's fold still never improved it.
- **Pull moves** (Lesh, Mitzenmacher & Whitesides 2003): residue i moves to a free cell L next to p[i+1] and diagonal to p[i]; residue i-1 moves to the fourth corner C of that square; earlier residues follow the chain until it is connected again (both directions). Only two cells must be free, so the move works inside compact folds. `lattice.apply_pull_move`, fuzz-tested for validity. SA now uses 35% pivot / 50% pull / 15% corner. Plain SA improved: n = 18 from -5.8 to -7.6, n = 50 from -10.8 to -12.4 (same 6840 proposals).
- **New hybrid** (the pipeline the brief suggests): GA (P 40, G 35) → Beam Search (W 40) → pool, deduplicate, keep the 3 lowest-energy folds → SA from each with pull moves, T0 = 2, the same total SA budget as plain SA. The result is never worse than Beam Search (its best fold is a start; a test checks this).
- **Effect**: best (or tied-best) mean energy among the heuristics on all 5 lengths, std 0 across seeds; the optimum -8 on n = 18 in every seed. Cost: about twice plain SA's time.
- **Variants tried**: k = 1, 3, 5 starts; T0 = 1, 2, 5; SA budget 6840 vs 30,000. k = 3 with T0 = 2 was the most robust; k = 1 found -14 once on n = 50 but did worse on n = 18.
- **Limitation**: on n ≥ 24 the SA phase does not improve Beam Search's fold.

## 2026-12-03 — Project reorganised and simplified
- **Code**: `src/algorithms.py` (about 750 lines) was split into the package `src/algorithms/`, one file per algorithm plus `common.py` (energy, constraints, time limit, result format). The hybrid is now simply called `hybrid`. Unused helpers were removed. The results are identical to before (checked run by run).
- **Folders**: the tests moved from `assets/tests` to `tests/`. The generic VSI template files that did not describe this project (template diagrams such as Greedy and Dijkstra, AI-agent instruction files, the generic plan and prompts) were removed. `tasks.py` now has only the commands this project uses.
- **README**: rewritten to explain only how the project works and what was done. The defense Q&A section was removed, and the full automatic results table moved to `docs/REPORT.md`.

## 2026-12-03 — Shared search tree and a guided demo
- **What**: the branching step that Beam Search and Branch & Bound both used (extend a fold by F/L/R; cut mirror copies, overlaps and folds outside the box) was written twice. It now lives once, in `src/algorithms/tree.py` (`children()`). Both algorithms are shorter, and it is visible that they search the same tree and differ only in what they keep (the best 40 per level vs. everything the bound cannot rule out). The results are identical to before (checked run by run, including B&B on n = 24).
- **Demo**: `python tasks.py demo` walks through the project on the 12-residue protein `PHPHPHPPHPHP`: the model, the size of the search space, brute force (59,049 sequences) vs Beam Search (-2) vs B&B (-4, proven, 163 nodes), the three local moves on a real fold, and SA's temperature schedule.

## 2026-12-03 — Unused helper files removed
- **What**: `assets/vsi` came with the whole VSI toolkit: the problem statements of 17 other course projects, starter templates for other project types, AI-agent instruction files, and modules this project never calls (project catalog, CLI, ESA data download, diagram templates, Pareto fronts, the generic experiment runner). They were removed. What is left is only what the project uses: `measure.py` (the `Meter`: time, memory, counts), `plots.py` and `report.py` (charts and `docs/REPORT.md`), `check.py` with `progress.py` and `data.py` (the requirements checklist).
- **Also**: `.gitignore` lost entries for files this project never creates (`CONTEXT.md`, `data/`, `official/`). Nothing in `src/` or `tests/` changed; all tests pass and every `tasks.py` command still runs.


## 2026-12-07 — Easier-to-read charts
- **Problem**: in the charts the legend covered bars and lines (e.g. Branch & Bound and SA on n = 18), the names were code names (`beam_search`), and the convergence chart for the hybrid went *up* from -8 to -7, because each of its SA restarts records its own improvements.
- **Change** (`assets/vsi/plots.py`): the legend is placed outside the plot, algorithms and axes have readable names ("lower is better"), and the convergence line is the running best with a dot at the final value (so Beam Search, which records one value, is visible). The data did not change; only the drawing did.
