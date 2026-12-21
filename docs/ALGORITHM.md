# Algorithm and implementation guide

## What is Fruit Fly Optimization?

Fruit Fly Optimization (FOA), commonly associated with Wen-Tsao Pan's 2012 work, is a swarm-inspired heuristic motivated by olfactory exploration and visual movement toward promising positions. A basic illustration uses fly coordinates, an odor-related fitness score, and relocation of the swarm center.

**Important distinction:** `FFOA_sub.m` is a historical *hybrid* optimizer, not a minimal implementation of the classical FOA procedure. Its main high-dimensional search resembles adaptive differential evolution (DE), with opposition-based changes. The separate two-dimensional smell loop is not used to evaluate or select the high-dimensional benchmark candidates.

## Conceptual illustration

```mermaid
flowchart TD
    A[Define objective and bounds] --> B[Initialize population]
    B --> C[Evaluate each candidate]
    C --> D[Record best-so-far]
    D --> E[Generate candidate moves]
    E --> F[Keep candidates inside bounds]
    F --> G[Evaluate trial candidates]
    G --> H[Greedy population replacement]
    H --> I[Update best-so-far]
    I --> J{Budget or stopping rule met?}
    J -- No --> E
    J -- Yes --> K[Report best solution and evaluation count]
```

## Actual legacy `FFOA_sub.m` workflow

1. Initializes `PS` solutions in `D` dimensions uniformly between `XVmin` and `XVmax`.
2. Evaluates all solutions with `feval(fhd,pop',varargin{:})`; callers should supply a vectorized evaluator returning one value per candidate.
3. Uses population variance/diversity to derive adaptive factors `F` and `CR`.
4. Builds trial solutions using terms such as `popold + F.*(best - popold) + F.*(pm1-pm2)` or `pm3 + F.*(pm1-pm2)`.
5. Applies crossover-like masks and an opposition-related coordinate operation.
6. Clips trials into the search bounds and evaluates the objective.
7. Replaces a population member when the trial is no worse, then updates the global best.
8. Separately simulates 2D fly movement using `smell = 3*(1/distance)^2 + 5`, but does **not** connect this smell value to the benchmark fitness. This inner loop iterates `itermax` times per outer generation, increasing computational cost without consuming the recorded benchmark evaluation budget.
9. Tries to write results at designated evaluation checkpoints.

## Evaluation convention

For a minimization objective `f(x)`, record the **best observed** value `f_best`. If and only if the evaluation suite defines a known optimum `f_star`, the benchmark error is `f_best - f_star` (often subject to numerical tolerances and suite-specific scoring rules). Never borrow optimum values from a different benchmark.

## Small reproducible implementation

`ffoa_demo.m` is an independent, clearly labeled **simplified FOA-inspired optimizer** for teaching and software smoke tests, rather than a faithful implementation of the legacy hybrid or a peer-reviewed reference method. It uses population perturbations around the current best, greedy best retention, bound clipping, a fixed objective evaluation budget and an optional RNG seed.

The algorithm is stochastic. A single successful toy test does not establish performance on CEC2013 or other benchmarks.

## Core terminology

| Term | Meaning |
| --- | --- |
| Candidate / fruit fly | One vector of decision variables |
| Population size | Number of candidates evaluated in each generation |
| Fitness / objective | Value to minimize; lower is better |
| Best-so-far | Lowest objective seen over all evaluated candidates |
| Bounds | Allowed lower and upper decision-variable values |
| FES | Number of objective function evaluations; includes initialization |
| Convergence history | Best-so-far values at evaluation checkpoints |
| Seed | RNG initialization used for repeatable experimentation |
