# AI-Based Protein Structure Prediction and Optimization

Algorithm Design & Analysis university project, built with [VSI](https://github.com/andikuqi/vsi).  
Author: **Leonis Morina**  
Problem statement: [docs/PROBLEM.md](docs/PROBLEM.md) · Design Decisions: [docs/DECISIONS.md](docs/DECISIONS.md) · Architecture: [docs/DIAGRAMS.md](docs/DIAGRAMS.md)

<!-- vsi:status:start -->
**Progress / Progresi:** `████████████████ 100%  (19/19)`  
**All requirements done / Të gjitha kërkesat u kryen.**
<!-- vsi:status:end -->

---

## Quick Start

```bash
# Run tests (must stay green)
python tasks.py test

# Fold YOUR protein with every algorithm and compare them (see 'Using the program' below)
python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY --time-limit 5

# Run all algorithms on n = 12, 18, 24, 36, 50 with 5 seeds (about 3 minutes)
python tasks.py run

# Generate all performance and scaling charts
python tasks.py plots

# Generate lattice folding visualizations and diagrams
python tasks.py visualize

# Refresh automatic report metrics and verify checklist progress
python tasks.py report
python tasks.py check
```

---

## Using the program (Input → Output)

`python tasks.py fold` (code: [`src/fold.py`](src/fold.py)) folds one protein you give it.

**Input**

| Brief | Option | Default |
|---|---|---|
| 1. Amino-acid sequence | `--sequence ACDEFGHIKLMNPQRSTVWY` (mapped to H/P: `AVILMFWC` → H) or `--hp HPHPPH...` | — |
| 2. Protein length | `--length N`: checks the sequence length, or generates a random sequence of length N (`--seed`) | sequence length |
| 3. Energy / interaction parameters | `--contact` (H-H attraction, < 0), `--collision` (overlap penalty, > 0), `--compactness` (weight of $R_g^2$, ≥ 0) | -1, 1000, 0 |
| 4. Maximum execution time | `--time-limit SECONDS` per algorithm; each algorithm stops and returns its best valid fold | none |
| 5. Optional structural constraints | `--max-side K`: the fold must fit in a K × K box | none |
| Algorithm choice | `--algorithm all` (compare all) or one name, e.g. `branch_and_bound` | all |

**Output** (printed, plus `results/fold_summary.csv` and `results/fold_<algorithm>.png`)

1. The predicted structure: an ASCII drawing, the coordinates and a PNG picture.
2. The final energy, split into $E_{interaction}$, $E_{collision}$ and $E_{structure}$.
3. Configurations explored.
4. Valid and invalid configurations encountered (invalid = overlapping, or outside the box).
5. Execution time. 6. Peak memory. 7. Visualization (ASCII + PNG). 8. A comparison table of all algorithms.

Example: the brief's own sequence (`ACDEFGHIKLMNPQRSTVWY` → `HHPPHPPHPHHPPPPPPHHP`):

```text
algorithm            energy  contacts  explored  valid_configs  invalid_configs  pruned_pct  seconds  proven_optimal
baseline             -4.0    4         200       200            0                0.0         0.07
beam_search          -6.0    6         1726      1395           331              39.25       0.15
branch_and_bound     -7.0    7         8826      20492          2526             63.44       0.38     True
simulated_annealing  -7.0    7         6840      2758           3730             37.37       0.42
genetic_algorithm    -4.0    4         2930      1430           1500             33.33       0.56
hybrid_memetic       -6.0    6         9936      4981           4603             36.49       0.73
```

```

*Explored* is the number of states each algorithm expanded or evaluated (Meter). *Valid / invalid* counts every candidate configuration the algorithm **generated**: for the tree searches these are the child nodes, including children that the bound later cuts, so for B&B valid + invalid can be larger than explored. For SA it is every proposed move, and for the GA every chromosome.

More examples:

```bash
python tasks.py fold --hp HPHPPHHPHPPHPHHPPH --algorithm branch_and_bound          # proves -8
python tasks.py fold --length 60 --seed 3 --time-limit 0.5                           # 0.5 s budget each
python tasks.py fold --hp HHPPHPPHPPHPPHPPHPPHPPHH --max-side 5 --time-limit 5       # confined to 5x5
python tasks.py fold --hp HPHPPHHPHPPHPHHPPH --compactness 0.5 --contact -2          # other energy
```

---

## Report

### 1. Problem Definition

Protein structure prediction is one of the grand challenge problems in computational biology and computer science. Given a linear sequence of amino acids (primary structure), the objective is to determine its optimal 3D spatial conformation (tertiary structure), which determines its biological function.

In this project, we study the canonical **HP Model (Hydrophobic-Polar Lattice Model)** introduced by Ken Dill (1985):
- The 20 natural amino acids are partitioned into two fundamental thermodynamic classes:
  - **Hydrophobic ($H$):** Non-polar residues (e.g., Alanine, Valine, Isoleucine, Leucine, Methionine, Phenylalanine, Tryptophan, Cysteine) that prefer to be buried in the interior core away from solvent water.
  - **Polar ($P$):** Hydrophilic or charged residues that readily interact with aqueous solvent on the exterior surface.
- Conformations are modeled as **Self-Avoiding Walks (SAW)** on a 2D square lattice ($\mathbb{Z}^2$).
- **Chain Connectivity Constraint:** Adjacent residues in the sequence must occupy neighboring lattice vertices:
  $$\| \mathbf{p}_{i+1} - \mathbf{p}_i \|_1 = |x_{i+1} - x_i| + |y_{i+1} - y_i| = 1, \quad \forall i \in \{0, \dots, n-2\}$$
- **Self-Avoiding (Volume Exclusion) Constraint:** No two residues may occupy the same lattice site:
  $$\mathbf{p}_i \neq \mathbf{p}_j, \quad \forall i \neq j$$
- **Objective Function (Hydrophobic Energy Minimization):**
  A non-covalent topological contact occurs when two non-consecutive $H$ residues ($|i - j| > 1$) are placed on adjacent lattice sites ($\|\mathbf{p}_i - \mathbf{p}_j\|_1 = 1$). Each contact lowers the free energy by $\epsilon = -1.0$:
  $$E(S) = - \sum_{i < j, \, j > i+1} \mathbb{I}[s_i = 'H' \land s_j = 'H'] \cdot \mathbb{I}[\|\mathbf{p}_i - \mathbf{p}_j\|_1 = 1]$$
  Optimal folding corresponds to finding a valid conformation $S^*$ that minimizes $E(S)$ (maximizes hydrophobic contacts).
- **General energy function (all terms configurable, [`lattice.energy_terms`](src/lattice.py)):**
  $$E(S) = \underbrace{\epsilon_{c} \cdot \#\text{HH contacts}}_{E_{interaction}} + \underbrace{\lambda \cdot \#\text{overlaps}}_{E_{collision}} + \underbrace{w \cdot R_g^2}_{E_{structure}}$$
  - $E_{interaction}$: attraction between non-consecutive H residues that are lattice neighbours ($\epsilon_c = -1$ by default).
  - $E_{collision}$: repulsion / overlap. Two residues on one cell make the fold **invalid**. The penalty $\lambda = 1000$ only guides the Genetic Algorithm away from invalid chromosomes; every other algorithm rejects overlaps outright.
  - $E_{structure}$: compactness. $R_g^2$ is the squared radius of gyration. With $w > 0$, folds that are compact overall are preferred, even beyond their H-H contacts. The default is $w = 0$ (pure HP model), which is used in all experiments below.
  - Branch & Bound optimises $E_{interaction}$ exactly. When $w > 0$ it still returns a good fold, but it no longer claims `proven_optimal`, because its bound does not cover the $R_g^2$ term.

![Protein Conformation](docs/diagrams/best_folded_structure.png)

---

### 2. Complexity of the Problem

1. **NP-Completeness:**
   Crescenzi et al. (1998) proved that finding a minimum-energy fold in the 2D HP lattice model is **NP-complete**; Berger and Leighton (1998) proved the same for the 3D cubic lattice.
2. **Levinthal's Paradox & Exponential Search Space:**
   A chain of length $n$ on a 2D square lattice with 4 cardinal directions ($U, D, L, R$) has an unconstrained search space of $4^{n-1}$. Even when eliminating backward steps ($180^\circ$ immediate collisions), the branching factor remains $3$, leading to:
   $$|\Omega_{walks}| \approx 3^{n-1}$$
   For a modest protein of length $n = 36$, $3^{35} \approx 5 \times 10^{16}$ configurations exist. An exhaustive search is computationally infeasible.
3. **Flory Self-Avoiding Walk Exponent:**
   The fraction of randomly generated walks that remain self-avoiding decays exponentially with chain length:
   $$P_{\text{valid}}(n) \propto \mu^n n^{\gamma - 1}$$
   where connective constant $\mu \approx 2.638$ in 2D. Hence, naive random sampling gets exponentially trapped in self-collisions as $n$ grows. Intelligent search-space pruning, bounding heuristics, and validity-preserving local moves are required.

---

### 3. Data Structures

The project uses clean, mathematically sound representations in [`src/lattice.py`](src/lattice.py):
- **Relative Move Representation:** The chain is encoded as relative directional turns:
  - `'F'` (Forward: maintain current orientation)
  - `'L'` (Left: rotate direction by $+90^\circ$: $(dx, dy) \to (-dy, dx)$)
  - `'R'` (Right: rotate direction by $-90^\circ$: $(dx, dy) \to (dy, -dx)$)
  *Advantage:* Eliminates rigid rotational symmetries (a $4\times$ reduction in 2D space) and prevents immediate $180^\circ$ self-reversals.
- **Coordinate List & Spatial Hash Sets:** Residue positions are stored as lists of integer pairs $[(x_0, y_0), \dots, (x_{n-1}, y_{n-1})]$. Fast $\mathcal{O}(1)$ collision checking and neighborhood queries use Python `set` and dictionary indices.
- **Bipartite Parity Partitions:** On $\mathbb{Z}^2$, nodes alternate $(x + y) \pmod 2$. Residues are partitioned into even-index and odd-index sets to compute admissible upper bounds.

---

### 4. Algorithms

We designed, implemented, and compared **five search algorithms plus a random baseline** in [`src/algorithms.py`](src/algorithms.py):

#### 4.1. Baseline: Monte Carlo Random Sampling
- **Idea:** Sample valid self-avoiding walks uniformly by incremental randomized extension with backtracking on traps, evaluating the best HP energy found over a fixed sample budget.
- **Role:** Establishes the empirical baseline that any heuristic or metaheuristic must surpass.
- **Complexity:** Time $\mathcal{O}(S \cdot n)$, Space $\mathcal{O}(n)$.

#### 4.2. Algorithm 1: Beam Search (systematic, width-limited, heuristic)
- **Idea:** Build the chain residue by residue, level by level. At each level, expand every partial fold with the turns $\{F, L, R\}$, then keep only the $W = 40$ best children.
  1. **Collision pruning:** a step onto an occupied cell is cut immediately ($\mathcal{O}(1)$ hash lookup).
  2. **Mirror symmetry:** the first turn that is not $F$ must be $L$ (every fold that starts with $R$ is the mirror image of one that starts with $L$).
  3. **Ranking:** $10 \cdot \text{contacts} - 0.1 \cdot R_g^2$ (contacts first, then compactness).
  4. **Beam cut:** all children except the best $W$ are dropped.
- **Guarantee:** none. The beam cut can drop the branch that leads to the optimum. On $n = 18$ Beam Search stops at $-6$, while the optimum (proven by B&B) is $-8$.
- **Complexity:** each level creates at most $3W$ children, and ranking one child costs $\mathcal{O}(n)$ for $R_g^2$, so time is $\mathcal{O}(n \cdot W \cdot n) = \mathcal{O}(W n^2)$ and space is $\mathcal{O}(W \cdot n)$. Measured time grows from 0.12 s ($n=12$) to 0.84 s ($n=50$).

```text
Algorithm: BeamSearch(s, W)
Beam <- { [(0,0), (1,0)] }                       # first bond fixed: removes rotations
for k = 2 .. n-1:
    Children <- []
    for each partial fold P in Beam:
        for turn in {F, L, R}:
            if turn = R and P has not turned yet: continue        # mirror symmetry
            pos <- next cell of P after turn
            if pos is occupied in P: continue                       # collision pruning
            c <- contacts(P) + new H-H contacts of residue k at pos
            Children.append( P + [pos], rank = 10*c - 0.1*Rg2 )
    Beam <- the W children with the highest rank                    # beam cut
return the fold in Beam with the most contacts
```

#### 4.3. Algorithm 2: Exact Branch & Bound (depth-first, admissible bound)
- **Idea:** Depth-first search over the same tree, but **nothing is dropped without proof**. A subtree is cut only when an optimistic bound shows that it cannot beat the best fold found so far (the *incumbent*).
  1. **Warm start:** Beam Search runs first. Its fold becomes the incumbent, so the bound can prune from the first node.
  2. **Branch ordering:** the children of a node are tried in order of the contacts they gain right away, best first, so good folds (and tight incumbents) are found early.
  3. **Bound** for a partial fold with residues $0..k$ placed:
     $$UB = \min\Big(\text{contacts}_{0..k} + \sum_{j > k} \text{cap}(j),\ \ UB_{\text{parity}}\Big)$$
     where $\text{cap}(j)$ is the most contacts residue $j$ can make with **earlier** residues: 0 for $P$; for $H$ it is at most 2 (3 for the last residue), because 2 of its 4 lattice neighbours are chain neighbours, and at most the number of earlier $H$ residues $i \le j-3$ with $|i-j|$ odd (parity). $UB_{\text{parity}}$ is the global bound from Section 5. If $UB \le$ incumbent, the subtree is pruned.
  4. **Collision pruning** and **mirror symmetry** as in Beam Search.
  5. **Early stop:** if the incumbent reaches $UB_{\text{parity}}$, it is optimal and the search stops.
- **Admissibility:** every contact is counted once, at its later residue, so the bound never underestimates what is still reachable. Pruning therefore never loses the optimum. This is tested in `test_future_capacity_is_admissible` against full enumeration.
- **Node budget:** at most 300,000 nodes. If the search ends inside the budget, the answer is **proven optimal** (`proven_optimal = True`). Otherwise it is an *anytime* result: the best fold found so far, which is never worse than Beam Search.
- **Complexity:** worst case $\mathcal{O}(3^{n-2})$ nodes with $\mathcal{O}(1)$ work each (the contact update checks 4 neighbours). Space is $\mathcal{O}(n)$ for the recursion path plus the Beam Search warm start, $\mathcal{O}(W n)$. The bound does not change the worst case, but in practice it cuts most of the tree. See Section 8.

```text
Algorithm: BranchAndBound(s, nodeLimit)
best <- BeamSearch(s, 40)                         # incumbent (warm start)
UBglobal <- parity bound of s
DFS(k = 2, fold = [(0,0),(1,0)], contacts = 0)

procedure DFS(k, fold, contacts):
    if k = n: if contacts > best.contacts: best <- fold; return
    children <- legal turns (no collision, mirror rule), sorted by gained contacts desc
    for each child (pos, gained):
        if best.contacts = UBglobal: return                          # already optimal
        if nodes >= nodeLimit: mark "not proven"; return
        if min(contacts + gained + future[k], UBglobal) <= best.contacts:
            continue                                                 # bound pruning
        DFS(k+1, fold + [pos], contacts + gained)
return best, proven = (search finished) or (best.contacts = UBglobal)
```

#### 4.4. Algorithm 3: Simulated Annealing (Metropolis-Hastings Local Search)
- **Idea:** Stochastic trajectory optimization that explores the combinatorial energy landscape while avoiding premature entrapment in local minima:
  - **Madras-Sokal Pivot Move (35% probability):** Select a residue $k$ and rotate the whole tail $\{k+1, \dots, n-1\}$ by $90^\circ$ or $180^\circ$ around $\mathbf{p}_k$. Reject if any tail residue collides with the prefix. These are big jumps, which work well while the fold is still open.
  - **Pull Move (50% probability, Lesh, Mitzenmacher & Whitesides 2003):** Move residue $i$ to a free cell $L$ next to $\mathbf{p}_{i+1}$ and diagonal to $\mathbf{p}_i$. Residue $i-1$ moves to the fourth corner $C$ of that square, and the residues before it follow the chain (each takes the old place of the residue two ahead) until the chain is connected again. The move works in either direction along the chain. Only two cells need to be free, so pull moves still work **inside compact folds**, where almost every pivot collides.
  - **Corner Flip / Crankshaft Move (15% probability):** If residues $(i-1, i, i+1)$ form an orthogonal corner, flip residue $i$ to the diagonally opposite position $\mathbf{p}_{i-1} + \mathbf{p}_{i+1} - \mathbf{p}_i$.
  - **Metropolis Criterion:** Accept move if $\Delta E \le 0$; if $\Delta E > 0$, accept with probability:
    $$P_{\text{accept}} = \exp\left(-\frac{\Delta E}{T}\right)$$
  - **Geometric Cooling:** $T_{k+1} = \alpha T_k$ with $\alpha = 0.98, T_{\text{start}} = 5.0, T_{\text{min}} = 0.05$. That gives 228 temperatures × 30 proposals = $K = 6840$ proposals.
- **Time Complexity:** $\mathcal{O}(K \cdot n)$ where $K$ is the number of proposals; Space Complexity: $\mathcal{O}(n)$.

```text
Algorithm: SimulatedAnnealing(s)
S <- random self-avoiding walk; best <- S; T <- 5.0
while T > 0.05:
    repeat 30 times:
        S' <- pivot(S) w.p. 0.35, pullMove(S) w.p. 0.5, else cornerFlip(S)
        if S' is invalid: continue
        dE <- E(S') - E(S)
        if dE <= 0 or random() < exp(-dE / T): S <- S'
        if E(S) < E(best): best <- S
    T <- 0.98 * T
return best
```

#### 4.5. Algorithm 4: Genetic Algorithm (Evolutionary Metaheuristic)
- **Idea:** Population-based search over relative move chromosomes (length $n-2$):
  - **Fitness Function:** $f(\mathbf{c}) = -E(\mathbf{c})$ for valid folds; $f(\mathbf{c}) = -1000 - 100 \cdot \text{collisions}$ for invalid ones, so valid folds always rank higher.
  - **Selection:** Tournament selection ($k = 3$).
  - **Crossover:** Single-point crossover ($p_c = 0.85$) recombining folding sub-motifs.
  - **Mutation:** Per-gene random direction change ($p_m = 0.15$).
  - **Elitism:** The 2 fittest individuals are copied unchanged into the next generation.
- **Time Complexity:** $\mathcal{O}(G \cdot P \cdot n)$ where $G$ is generations ($60$) and $P$ is population size ($50$); Space Complexity: $\mathcal{O}(P \cdot n)$.

```text
Algorithm: GeneticAlgorithm(s, P = 50, G = 60)
Pop <- P random chromosomes over {F, L, R}^(n-2)
repeat G times:
    New <- the 2 best of Pop                                        # elitism
    while |New| < P:
        a <- tournament(Pop, 3); b <- tournament(Pop, 3)
        child <- onePointCrossover(a, b) with prob. 0.85, else copy of a
        mutate each gene of child with prob. 0.15
        New.append(child)
    Pop <- New
return best valid chromosome in Pop
```

#### 4.6. Algorithm 5: Hybrid Pipeline (GA → Beam Search → Simulated Annealing)
- **Idea:** This is the pipeline suggested in the brief: *GA → candidate structures → Beam Search → keep strongest → SA → final structure*.
  1. **Explore (GA):** $P = 40$, $G = 35$. Its valid survivors are candidate structures from many different basins.
  2. **Construct (Beam Search):** $W = 40$. It adds its final beam: compact, contact-rich folds.
  3. **Select:** pool both, remove duplicates, and keep the $k = 3$ lowest-energy candidates.
  4. **Exploit (SA):** run SA from each of the 3 candidates, with pivot, **pull** and corner moves and a cooler start ($T_0 = 2$, because the candidates are already good). All three share the **same budget as plain SA** (6840 proposals in total).
- **Property:** the result is never worse than Beam Search, because Beam's best fold is one of the starts and SA keeps the best fold it has seen. A test checks this.
- **Time Complexity:** $\mathcal{O}(G P n + W n^2 + K n)$; Space Complexity: $\mathcal{O}(P n + W n)$.

```text
Algorithm: HybridPipeline(s, k = 3)
Pool <- valid survivors of GeneticAlgorithm(s, P = 40, G = 35)
Pool <- Pool + final beam of BeamSearch(s, W = 40)
Starts <- the k lowest-energy distinct folds in Pool
return the best of SimulatedAnnealing(start, T0 = 2, budget = 6840 / k) over all starts
```

**Why the first hybrid did not work, and what changed.** The first version (GA → short SA with pivots only) was *worse* than plain SA. There were two reasons. Its SA phase was about 8 times shorter, and pivot moves cannot change a compact fold: almost every rotation of a tail collides. Two fixes followed. Beam Search was added as a source of strong starting folds, and pull moves were added so that SA can still improve compact folds. Pull moves also improved plain SA (on $n = 50$: $-10.8 \to -12.4$).

---

### 5. Search-Space Reduction & Optimisations

Each reduction is counted separately in `results/metrics.csv` (`pruned_collision`, `pruned_beam`, `pruned_bound`), so its effect can be measured on its own.

1. **Elimination of Rotational Invariance (Relative Encoding):**
   Using relative turns $(F, L, R)$ and fixing the first bond removes the 4 planar rotations and the immediate $180^\circ$ reversal: $4^{n-1} \to 3^{n-2}$ sequences.
2. **Mirror Symmetry Breaking:**
   In Beam Search and B&B, the first turn that is not $F$ must be $L$. Every fold whose first turn is $R$ is the mirror image of one whose first turn is $L$, with the same energy. This halves the tree (for $n = 24$: $3^{22} \approx 3.1 \times 10^{10} \to \approx 1.6 \times 10^{10}$).
3. **Bipartite Lattice Parity Bound:**
   The 2D square lattice is bipartite: every step changes the parity of $x + y$. So two residues can only be neighbours if $|i - j|$ is **odd**. This gives a global upper bound on the number of contacts:
   $$\text{MaxContacts} \le \min\left( \sum_{i \in H_{\text{even}}} \text{cap}(i), \sum_{j \in H_{\text{odd}}} \text{cap}(j) \right)$$
   B&B uses it twice: as the global cap $UB_{\text{parity}}$ (stop as soon as it is reached), and inside the per-residue capacity $\text{cap}(j)$ of the remaining residues (Section 4.3).
4. **Bound Pruning (B&B):**
   On $n = 24$ the bound cut **473,709** subtrees, against 126,624 collision cuts. Because each bound cut removes a whole subtree, this is what makes B&B able to finish $n = 18$ exactly (proven optimum $-8$ after only 32,305 nodes, out of $3^{16}/2 \approx 2.2 \times 10^{7}$ move sequences left after the symmetry reductions).
5. **Collision Detection via Spatial Hash Sets:**
   Rejecting a step onto an occupied cell in $\mathcal{O}(1)$ avoids expanding dead-end subtrees. In Beam Search it cuts 13–21% of the generated children (for example 361 of 2,206 on $n = 24$). Most of Beam Search's pruning (about 75% of its cuts) comes from the beam cut, which is a heuristic and **not** a safe reduction.

---

### 6. Experimental Methodology

- **Test Platform:** Windows 11 / Python 3.14.
- **Benchmark Instances** (the protein sequence of each instance is fixed):

  | Instance | $n$ | HP sequence | Parity bound | Best known |
  |---|---|---|---|---|
  | `n12` | 12 | `HPHPPHHPHPPH` | $-5$ | $-5$ (proven: reaches the bound) |
  | `n18` | 18 | `HPHPPHHPHPPHPHHPPH` | $-9$ | $-8$ (proven by our B&B) |
  | `n24` | 24 | `HHPPHPPHPPHPPHPPHPPHPPHH` | $-11$ | $-9$ (literature benchmark, Unger & Moult 1993) |
  | `n36` | 36 | `PPPPPPHHPPHPPHPPHPPHPPHPPHHPPPPHPHHP` | $-12$ | $-9$ (best found here) |
  | `n50` | 50 | random sequence (seed 0) | $-16$ | $-13$ (best found here) |

- **Repetitions:** the stochastic algorithms (Baseline, SA, GA, Hybrid) run with **5 random seeds** (0–4). The table reports the mean, the best and the standard deviation of the energy. Beam Search and B&B are deterministic, so they run once.
- **Budgets:** Baseline 200 samples; SA 6840 proposals; GA 60 × 50; Hybrid GA 35 × 40 + Beam ($W = 40$) + 6840 SA proposals; Beam width $W = 40$; B&B 300,000 nodes.
- **Measured Metrics:**
  - Solution Quality: energy $E(S)$ (mean / best / std), contacts, compactness ($R_g^2$), gap to the parity bound, `proven_optimal`.
  - Computational Efficiency: time (s), peak memory (MB), states evaluated, **valid and invalid configurations generated** (`valid_configs`, `invalid_configs`), states pruned (in total and by reason), pruning percentage.
  - Search Dynamics: convergence curves (best energy over time, seed 0).
- **Files:** `results/runs.csv` (every single run), `results/metrics.csv` (summary per instance and algorithm). Run it again with `python tasks.py run` (about 3 minutes).

---

### 7. Results

The table below is the summary over 5 seeds (mean energy, plus `energy_best` and `energy_std`); every single run is in `results/runs.csv`:

<!-- vsi:results:start -->
_Generated by VSI on 2026-12-02 from `results/metrics.csv`._

| instance | algorithm | seconds | peak_mb | evaluated | pruned | pruned_pct | energy | energy_best | energy_std | valid | contacts | compactness | bound_gap | valid_configs | invalid_configs | proven_optimal | pruned_bound | pruned_collision | pruned_beam |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n12 | baseline | 0.0372 | 0.0056 | 200 | 0 | 0 | -3.6 | -4 | 0.49 | 5/5 | 3.6 | 2.17 | 1.4 | 200 | 0 | False | 0 | 0 | 0 |
| n12 | beam_search | 0.0642 | 0.167 | 766 | 475 | 38.28 | -5 | -5 | 0 | 1/1 | 5 | 1.83 | 0 | 669 | 97 | False | 0 | 97 | 373 |
| n12 | branch_and_bound | 0.0627 | 0.123 | 766 | 476 | 38.33 | -5 | -5 | 0 | 1/1 | 5 | 1.83 | 0 | 671 | 97 | True | 0 | 97 | 373 |
| n12 | simulated_annealing | 0.3477 | 0.0056 | 6840 | 3873 | 36.15 | -4.8 | -5 | 0.4 | 5/5 | 4.8 | 1.98 | 0.2 | 2967 | 3592 | False | 0 | 0 | 0 |
| n12 | genetic_algorithm | 0.4621 | 0.0616 | 2930 | 692 | 19.1 | -4.8 | -5 | 0.4 | 5/5 | 4.8 | 2.05 | 0.2 | 2217 | 713 | False | 0 | 0 | 0 |
| n12 | hybrid_memetic | 0.5832 | 0.1228 | 8976 | 4784 | 34.77 | -5 | -5 | 0 | 5/5 | 5 | 1.83 | 0 | 4554 | 4152 | False | 0 | 0 | 0 |
| n18 | baseline | 0.0543 | 0.004 | 200 | 0 | 0 | -5 | -6 | 0.63 | 5/5 | 5 | 3.64 | 4 | 200 | 0 | False | 0 | 0 | 0 |
| n18 | beam_search | 0.1058 | 0.116 | 1486 | 955 | 39.12 | -6 | -6 | 0 | 1/1 | 6 | 2.92 | 3 | 1250 | 236 | False | 0 | 236 | 714 |
| n18 | branch_and_bound | 1.271 | 0.116 | 33791 | 65562 | 65.99 | -8 | -8 | 0 | 1/1 | 8 | 3.2 | 1 | 84697 | 13689 | True | 51142 | 13689 | 714 |
| n18 | simulated_annealing | 0.3728 | 0.006 | 6840 | 4152 | 37.77 | -7.6 | -8 | 0.49 | 5/5 | 7.6 | 3.34 | 1.4 | 2688 | 3906 | False | 0 | 0 | 0 |
| n18 | genetic_algorithm | 0.4921 | 0.0714 | 2930 | 1182 | 28.74 | -5.6 | -6 | 0.49 | 5/5 | 5.6 | 3.72 | 3.4 | 1711 | 1219 | False | 0 | 0 | 0 |
| n18 | hybrid_memetic | 0.6831 | 0.127 | 9696 | 5858 | 37.66 | -8 | -8 | 0 | 5/5 | 8 | 3.18 | 1 | 4527 | 4909 | False | 0 | 0 | 0 |
| n24 | baseline | 0.0736 | 0.006 | 200 | 0 | 0 | -4.6 | -5 | 0.49 | 5/5 | 4.6 | 6.28 | 6.4 | 200 | 0 | False | 0 | 0 | 0 |
| n24 | beam_search | 0.1718 | 0.197 | 2206 | 1435 | 39.41 | -8 | -8 | 0 | 1/1 | 8 | 4.58 | 3 | 1845 | 361 | False | 0 | 361 | 1069 |
| n24 | branch_and_bound | 10.36 | 0.197 | 302206 | 601422 | 66.56 | -9 | -9 | 0 | 1/1 | 9 | 4.05 | 2 | 775567 | 126624 | False | 473709 | 126624 | 1069 |
| n24 | simulated_annealing | 0.435 | 0.0098 | 6840 | 4127 | 37.63 | -8 | -9 | 0.63 | 5/5 | 8 | 5.33 | 3 | 2713 | 3803 | False | 0 | 0 | 0 |
| n24 | genetic_algorithm | 0.5263 | 0.0952 | 2930 | 1685 | 36.49 | -6.4 | -8 | 1.02 | 5/5 | 6.4 | 6.25 | 4.6 | 1203 | 1727 | False | 0 | 0 | 0 |
| n24 | hybrid_memetic | 0.8539 | 0.2112 | 10416 | 6473 | 38.33 | -8 | -8 | 0 | 5/5 | 8 | 4.58 | 3 | 4983 | 5134 | False | 0 | 0 | 0 |
| n36 | baseline | 0.1137 | 0.0062 | 200 | 0 | 0.1 | -4.8 | -5 | 0.4 | 5/5 | 4.8 | 9.33 | 7.2 | 200 | 0 | False | 0 | 0 | 0 |
| n36 | beam_search | 0.3139 | 0.213 | 3646 | 2395 | 39.65 | -9 | -9 | 0 | 1/1 | 9 | 6.48 | 3 | 2925 | 721 | False | 0 | 721 | 1669 |
| n36 | branch_and_bound | 10.87 | 0.213 | 303646 | 602371 | 66.49 | -9 | -9 | 0 | 1/1 | 9 | 6.48 | 3 | 780229 | 123396 | False | 477277 | 123396 | 1669 |
| n36 | simulated_annealing | 0.4787 | 0.0108 | 6840 | 4192 | 37.99 | -8 | -8 | 0 | 5/5 | 8 | 11.67 | 4 | 2648 | 3848 | False | 0 | 0 | 0 |
| n36 | genetic_algorithm | 0.6043 | 0.204 | 2930 | 2301 | 43.97 | -5.2 | -6 | 0.4 | 5/5 | 5.2 | 12.5 | 6.8 | 581 | 2349 | False | 0 | 0 | 0 |
| n36 | hybrid_memetic | 1.185 | 0.26 | 11856 | 7750 | 39.53 | -9 | -9 | 0 | 5/5 | 9 | 6.48 | 3 | 5741 | 5788 | False | 0 | 0 | 0 |
| n50 | baseline | 0.18 | 0.0084 | 200 | 1 | 0.69 | -6.4 | -7 | 0.49 | 5/5 | 6.4 | 12.81 | 9.6 | 199 | 1 | False | 0 | 0 | 0 |
| n50 | beam_search | 0.6015 | 0.36 | 5326 | 3515 | 39.76 | -13 | -13 | 0 | 1/1 | 13 | 8.71 | 3 | 4196 | 1130 | False | 0 | 1130 | 2380 |
| n50 | branch_and_bound | 13 | 0.361 | 305326 | 603474 | 66.4 | -13 | -13 | 0 | 1/1 | 13 | 8.71 | 3 | 777419 | 127872 | False | 473179 | 127872 | 2380 |
| n50 | simulated_annealing | 0.6996 | 0.015 | 6840 | 4324 | 38.73 | -12.4 | -13 | 0.49 | 5/5 | 12.4 | 13.19 | 3.6 | 2516 | 3976 | False | 0 | 0 | 0 |
| n50 | genetic_algorithm | 0.7923 | 0.444 | 2930 | 2670 | 47.68 | -5.4 | -7 | 0.8 | 5/5 | 5.4 | 31.87 | 10.6 | 210 | 2720 | False | 0 | 0 | 0 |
| n50 | hybrid_memetic | 1.65 | 0.4042 | 13536 | 9115 | 40.24 | -13 | -13 | 0 | 5/5 | 13 | 8.71 | 3 | 6766 | 6440 | False | 0 | 0 | 0 |

![convergence_n12](docs/figures/convergence_n12.png)
![convergence_n18](docs/figures/convergence_n18.png)
![convergence_n24](docs/figures/convergence_n24.png)
![convergence_n36](docs/figures/convergence_n36.png)
![convergence_n50](docs/figures/convergence_n50.png)
![quality_bound_gap](docs/figures/quality_bound_gap.png)
![quality_compactness](docs/figures/quality_compactness.png)
![quality_contacts](docs/figures/quality_contacts.png)
![quality_energy](docs/figures/quality_energy.png)
![quality_energy_best](docs/figures/quality_energy_best.png)
![quality_energy_std](docs/figures/quality_energy_std.png)
![quality_invalid_configs](docs/figures/quality_invalid_configs.png)
![quality_pruned_beam](docs/figures/quality_pruned_beam.png)
![quality_pruned_bound](docs/figures/quality_pruned_bound.png)
![quality_pruned_collision](docs/figures/quality_pruned_collision.png)
![quality_valid_configs](docs/figures/quality_valid_configs.png)
![scaling_evaluated](docs/figures/scaling_evaluated.png)
![scaling_peak_mb](docs/figures/scaling_peak_mb.png)
![scaling_pruned](docs/figures/scaling_pruned.png)
![scaling_pruned_pct](docs/figures/scaling_pruned_pct.png)
![scaling_seconds](docs/figures/scaling_seconds.png)
<!-- vsi:results:end -->

---

### 8. Comparison & Scalability: Theory vs Measured

Energy: mean over 5 seeds (best in brackets) for the stochastic algorithms; a single run for the deterministic ones. **Bold** = best energy on that instance; ✔ = proven optimal.

| Metric | Baseline | Beam Search | Branch & Bound | Simulated Annealing | Genetic Algorithm | Hybrid (GA→Beam→SA) |
|---|---|---|---|---|---|---|
| **Guarantee** | None | None (beam cut) | Exact if it finishes in budget | None (asymptotic only) | None | Never worse than Beam |
| **$n=12$** | -3.6 (-4) | **-5** | **-5** ✔ | -4.8 (**-5**) | -4.8 (**-5**) | **-5.0** (**-5**) |
| **$n=18$** | -5.0 (-6) | -6 | **-8** ✔ | -7.6 (**-8**) | -5.6 (-6) | **-8.0** (**-8**) |
| **$n=24$** | -4.6 (-5) | -8 | **-9** (= known optimum) | -8.0 (**-9**) | -6.4 (-8) | -8.0 (-8) |
| **$n=36$** | -4.8 (-5) | **-9** | **-9** | -8.0 (-8) | -5.2 (-6) | **-9.0** (**-9**) |
| **$n=50$** | -6.4 (-7) | **-13** | **-13** | -12.4 (**-13**) | -5.4 (-7) | **-13.0** (**-13**) |
| **Std of energy ($n=50$)** | 0.49 | 0 | 0 | 0.49 | 0.80 | 0 |
| **Time $n=12 \to 50$ (s)** | 0.04 → 0.18 | 0.06 → 0.60 | 0.06 → 13.0 | 0.35 → 0.70 | 0.46 → 0.79 | 0.58 → 1.65 |
| **Peak memory $n=50$ (MB)** | 0.008 | 0.36 | 0.36 | 0.015 | 0.44 | 0.40 |
| **Theoretical time** | $\mathcal{O}(S n)$ | $\mathcal{O}(W n^2)$ | $\mathcal{O}(3^{n-2})$ worst case | $\mathcal{O}(K n)$ | $\mathcal{O}(G P n)$ | $\mathcal{O}(G P n + W n^2 + K n)$ |

#### Key Insights
1. **Branch & Bound is the only method that proves optimality.**
   It proves the optimum for $n = 12$ (it reaches the parity bound, so 0 extra nodes are needed) and for $n = 18$ ($-8$ in 1.0 s, 32,305 nodes). On $n = 18$, Beam Search and the GA stop at $-6$. SA reaches $-8$ in 2 of 5 runs, and only the Hybrid reaches it in every run.
2. **The bound is what makes exact search possible.**
   B&B evaluates only 32,305 nodes on $n = 18$, out of about $2.2 \times 10^7$ move sequences. On $n = 24$ it reaches the known optimum $-9$ (one better than every other method) but cannot prove it within the 300,000-node budget, because the parity bound ($-11$) is 2 contacts too optimistic. From $n = 24$ on, B&B always uses its full budget (10–16 s): this is the exponential worst case $\mathcal{O}(3^{n-2})$ showing up in practice.
3. **Beam Search gives the best quality per second on long chains.**
   It is deterministic, its time grows polynomially (0.12 s → 0.84 s from $n = 12$ to $n = 50$, which fits $\mathcal{O}(W n^2)$), and it found the best energy on $n = 36$ and $n = 50$. Its weakness is shown by $n = 18$: the beam cut threw away the branch that leads to the optimum.
4. **The Hybrid is the best heuristic on every length** (mean energy), with **zero variance across seeds**. On all five lengths its mean energy is the best among the heuristics (ties included). On $n = 24$ all three of Beam, SA and the Hybrid average $-8$, but SA reached $-9$ in one of its 5 seeds. It never does better than Beam Search on $n \ge 24$: there the SA phase could not improve Beam's compact fold within its budget. The price is time: about 2.4 times plain SA (1.65 s vs 0.70 s on $n = 50$), because it runs a GA and a Beam Search before its SA phase. So the hybrid **does** improve on its components in quality and stability, at a moderate cost in time and memory.
5. **Pull moves made SA much stronger.** With pivots and corner flips only, SA averaged $-5.8$ on $n = 18$ and $-10.8$ on $n = 50$. With pull moves it averages $-7.6$ and $-12.4$, with the same number of proposals. The seed still matters (on $n = 24$: from $-7$ to $-9$), which is why 5 seeds are reported.
   **The GA scales worst.** On $n = 50$ it (mean $-5.4$) is even worse than random sampling (mean $-6.4$). One-point crossover and mutation on relative moves rarely keep a long chain self-avoiding: about 93% of its children on $n = 50$ are invalid (2,720 of 2,930). Inside the hybrid it is only useful as a source of diverse starting folds.
6. **Memory stays small for every method** (< 0.5 MB). The population methods and Beam Search store $\mathcal{O}(P n)$ / $\mathcal{O}(W n)$ coordinates; SA and B&B only store one path ($\mathcal{O}(n)$). B&B's measured peak comes from its Beam Search warm start.

---

### 9. Limitations & Future Work

1. **B&B on long chains:** above $n \approx 20$ the parity bound is too loose to finish inside the budget. A tighter bound (for example counting the free lattice neighbours that are really left around each placed $H$) would prune more.
2. **Long chains:** on $n \ge 24$ the hybrid's SA phase does not improve Beam Search's fold. A larger SA budget alone did not help in our tests (30,000 proposals: still $-13$ on $n = 50$). Replica exchange (parallel tempering), or a GA crossover that keeps folds valid, are the next things to try.
3. **Lattice Discretization:**
   The 2D square lattice discretizes bond angles to $90^\circ$ and $180^\circ$. Real proteins fold in continuous 3D space with continuous dihedral angles $(\phi, \psi, \omega)$.
4. **Extended Amino Acid Alphabets:**
   The binary HP model captures hydrophobic collapse, but real proteins also have salt bridges, hydrogen bonds and disulfide bridges ($C-C$). The model can be extended with the 20-letter Miyazawa-Jernigan contact matrix.
5. **3D Cubic Lattice Extension:**
   Extending the lattice to 3D ($\pm x, \pm y, \pm z$) raises the coordination number from 4 to 6, which allows richer tertiary motifs.

---

### 10. Conclusions

In this project, we designed and analyzed an end-to-end algorithmic framework for Protein Structure Prediction in the HP lattice model:
- Implemented the relative move encoding, the self-avoiding walk validity check and the Dill HP contact energy.
- Designed and compared five search algorithms (Beam Search, exact Branch & Bound, Simulated Annealing, Genetic Algorithm, and a GA → Beam Search → SA hybrid) against a Monte Carlo baseline, on 5 chain lengths ($n = 12 \dots 50$) and 5 seeds.
- Reduced the search space with rotation removal, mirror symmetry breaking, collision pruning, and an admissible parity/degree bound. The bound is verified against full enumeration in the tests, and its effect is measured separately (`pruned_bound`).
- Found that exact B&B proves optimal folds up to $n = 18$ and reaches the known optimum on $n = 24$; that Beam Search is the most efficient method on long chains; that pull moves are essential for local search on compact folds; and that the GA → Beam → SA hybrid is the best heuristic overall (best or tied-best mean energy on all 5 lengths, zero variance), at about 2.4 times the time of plain SA.

---

## Defense Preparation (Questions & Answers)

### Q1: Pse është problemi i palosjes së proteinave NP-complete dhe çfarë do të thotë kjo?
> **Përgjigje:** Crescenzi et al. (1998) provuan se gjetja e palosjes me energji minimale në modelin HP në rrjetë 2D është NP-complete. Berger dhe Leighton (1998) provuan të njëjtën gjë për rrjetën 3D kubike. Kjo do të thotë se, nëse P ≠ NP, nuk ekziston algoritëm me kohë polinomiale që gjen gjithmonë strukturën optimale. Prandaj kemi dy rrugë: kërkim ekzakt me krasitje (Branch & Bound), që funksionon për vargje të shkurtra, dhe heuristika (Beam Search, SA, GA) për vargje të gjata.

### Q2: Çfarë është vetia e paritetit në rrjetën 2D (Bipartite Parity Property) dhe si ndihmon ajo në reduktimin e hapësirës?
> **Përgjigje:** Rrjeta katrore 2D është graf bipartit: çdo pikë $(x, y)$ ka paritet $(x + y) \bmod 2$, dhe çdo hap i vargut e ndërron paritetin. Prandaj dy aminoacide mund të jenë fqinj vetëm nëse $|i - j|$ është **tek**. Dy mbetje H me diferencë indeksi çift nuk mund të krijojnë kontakt kurrë. Në Branch & Bound e përdorim këtë për kufirin e sipërm: (1) si kufi global, dhe nëse zgjidhja arrin këtë kufi, ndalojmë; (2) për çdo mbetje të mbetur $j$, numërojmë sa kontakte mund të bëjë me mbetjet H të mëparshme me paritet të kundërt (maksimumi 2, ose 3 për mbetjen e fundit). Nëse kontaktet aktuale plus këto kontakte optimiste nuk e kalojnë zgjidhjen më të mirë, e gjithë dega pritet.

### Q3: Pse përdorëm lëvizjet relative (F, L, R) në vend të lëvizjeve absolute (U, D, L, R)?
> **Përgjigje:** Lëvizjet absolute kanë simetri rrotulluese 4-fishe në plan ($0^\circ, 90^\circ, 180^\circ, 270^\circ$), pra 4 sekuenca të ndryshme për të njëjtën strukturë fizike. Me lëvizje relative dhe lidhjen e parë të fiksuar:
> 1. Simetria rrotulluese eliminohet (reduktim me faktor 4).
> 2. Kthimi i menjëhershëm mbrapa ($180^\circ$) bëhet i pamundur, kështu që faktori i degëzimit bie nga 4 në 3 ($3^{n-2}$ në vend të $4^{n-1}$).
> 3. Në Beam Search dhe B&B shtojmë edhe rregullin "kthesa e parë që nuk është F duhet të jetë L", që heq simetrinë pasqyrore (edhe një reduktim me faktor 2).

### Q4: Çfarë janë lëvizjet e pivot-it (Madras-Sokal) dhe pse janë më efektive se mutacioni i thjeshtë në varg?
> **Përgjigje:** Nëse ndryshojmë një lëvizje në mes të vargut, të gjitha koordinatat pasuese zhvendosen dhe shpesh përplasen me pjesën e parë të vargut. Lëvizja e pivot-it zgjedh një pikë dhe rrotullon të gjithë bishtin si një bllok të ngurtë me $90^\circ$ ose $180^\circ$. Kështu bëhen kërcime të mëdha nëpër hapësirën e konformacioneve pa e humbur vlefshmërinë, dhe kërkimi mund të dalë nga minimumet lokale. Por pivot-i ka një dobësi: brenda një palosjeje kompakte pothuajse çdo rrotullim përplaset. Për këtë shtuam edhe **pull moves** (Lesh et al. 2003): një mbetje kalon në një qelizë të lirë diagonale, dhe pjesa tjetër e zinxhirit e ndjek derisa zinxhiri lidhet përsëri. Mjaftojnë vetëm dy qeliza të lira. Me pull moves, SA te $n = 50$ u përmirësua nga $-10.8$ në $-12.4$, ndërsa GA (me crossover/mutacion në varg) mbetet te $-5.4$.

### Q5: Cili është ndryshimi mes Beam Search dhe Branch & Bound? A janë të dyja ekzakte?
> **Përgjigje:** Jo. **Beam Search** mban vetëm $W = 40$ degët më premtuese në çdo nivel dhe hedh të tjerat pa asnjë provë. Prandaj mund ta humbasë optimumin: te $n = 18$ gjen $-6$, ndërsa optimumi është $-8$. **Branch & Bound** pret një degë vetëm kur kufiri i sipërm (i pranueshëm/*admissible*) tregon se ajo degë nuk mund ta kalojë zgjidhjen më të mirë. Kur kërkimi përfundon brenda buxhetit, rezultati është **i provuar optimal**. B&B nis me zgjidhjen e Beam Search si "incumbent", që kufiri të presë që nga nyja e parë.

### Q6: Pse B&B nuk e provon optimumin për $n = 24$ edhe pse e gjen $-9$?
> **Përgjigje:** Për ta provuar optimalitetin, B&B duhet të tregojë që asnjë degë nuk arrin $-10$. Kufiri i paritetit për këtë varg është $-11$, pra 2 kontakte më optimist se e vërteta. Me një kufi kaq të lirshëm, shumë degë duken "premtuese" dhe nuk priten, kështu që 300,000 nyjet nuk mjaftojnë. Kjo është rritja eksponenciale $\mathcal{O}(3^{n-2})$ e rastit më të keq, e parë në praktikë. Kufi më i ngushtë = më shumë krasitje = prova për vargje më të gjata.

### Q7: Pse i ekzekutuam algoritmet me 5 seed?
> **Përgjigje:** SA, GA, Hybrid dhe Baseline janë algoritme të rastësishme, kështu që rezultati varet nga seed-i. Me një seed të vetëm mund të kemi fat ose fatkeqësi. Për shembull, GA te $n = 24$ jep nga $-5$ deri në $-8$ (devijim standard 1.02), dhe SA nga $-7$ deri në $-9$. Me 5 seed raportojmë mesataren, më të mirën dhe devijimin standard, kështu që krahasimi është i drejtë. Beam Search dhe B&B janë deterministë, prandaj mjafton një ekzekutim.

### Q8: Si i jep programit një proteinë tënden, dhe çfarë kthen?
> **Përgjigje:** `python tasks.py fold --sequence ACDEFGHIKLMNPQRSTVWY --time-limit 5`. Programi merr sekuencën (ose `--hp`, ose `--length` për varg të rastësishëm), parametrat e energjisë (`--contact`, `--collision`, `--compactness`), kohën maksimale për çdo algoritëm (`--time-limit`) dhe një kufizim opsional (`--max-side K`, palosja duhet të hyjë në një katror K×K). Për çdo algoritëm kthen: strukturën (ASCII, koordinatat dhe PNG), energjinë të ndarë në tre terma, konfigurimet e eksploruara, ato të vlefshme dhe të pavlefshme, kohën, memorien dhe një tabelë krahasuese. Për sekuencën e shembullit të profesorit, B&B gjen dhe **provon** energjinë optimale −7.

### Q9: A e përmirëson hibridi rezultatin, siç pyet profesori?
> **Përgjigje:** Po, por vetëm pas ridizajnimit. Versioni i parë (GA → SA e shkurtër) ishte **më keq** se SA e thjeshtë, sepse faza SA ishte 8 herë më e shkurtër dhe pivot-i nuk e lëviz dot një palosje kompakte. Versioni i ri ndjek pipeline-in e profesorit: **GA → Beam Search → zgjidhen 3 kandidatët më të fortë → SA me pull moves**, me të njëjtin buxhet SA si SA e thjeshtë. Rezultati: hibridi ka energjinë mesatare më të mirë ose të barabartë me më të mirën ndër heuristikat në të 5 gjatësitë, dhe devijim standard 0 (të njëjtin rezultat në çdo seed). Te $n = 18$ gjen gjithmonë optimumin $-8$. Kostoja është koha: rreth 2.4 herë sa SA, sepse ekzekuton edhe GA-në dhe Beam Search-in. Rezultati nuk është kurrë më i keq se ai i Beam Search-it, sepse zgjidhja e Beam-it është një nga pikënisjet.

---

### Tools Used
- **VSI** (https://github.com/andikuqi/vsi): Test automation, benchmark data runner, metrics extraction, matplotlib charting, and documentation skeleton.
- **My Own Work:** Algorithmic design of 2D lattice coordinates, bipartite parity bounding theory, Madras-Sokal pivot moves, pull moves, corner flips, Beam Search, exact Branch & Bound with an admissible bound, Genetic Algorithm, Simulated Annealing, GA → Beam Search → SA hybrid pipeline, empirical experiments, and comprehensive scientific report.
