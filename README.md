# Fruit Fly Optimization Algorithm (FFOA)

MATLAB research prototype exploring population-based optimization and CEC2013-style experimental benchmarking.

> **Benchmark integrity:** The checked-in `cec13_func.m` is a seven-function educational substitute, **not the official 28-function CEC2013 suite**. Do not report results produced by that substitute as official CEC2013 performance.

## Quick start

Clone the repository, open its root in MATLAB, and run:

```matlab
run_smoke_test
```

This deterministic smoke test uses an explicitly identified toy Sphere objective and the new independent `ffoa_demo.m` teaching implementation. It checks finite fitness, bounds, exact objective-evaluation budget, non-increasing best-so-far history and reproducibility with a fixed random seed. A particular fitness outcome is **not** guaranteed.

For the historical optimizer, `test_FFOA_simple.m` runs a small exploratory test, but its benchmark data and reference optimum assumptions do not represent validated CEC2013 results. Review [benchmark guidance](docs/BENCHMARKS.md) before executing `main_FFOA_sub.m`.

## Documentation

| Resource | Description |
| --- | --- |
| [Algorithm guide](docs/ALGORITHM.md) | FOA concepts, flowchart, code-level hybrid behavior, terminology |
| [Benchmark guide](docs/BENCHMARKS.md) | Official CEC2013 vs. simplified surrogate, setup and experiment reporting |
| [Code review](docs/CODE_REVIEW.md) | Detailed static audit, defects and recommended remediation |

## Files

| File | Purpose |
| --- | --- |
| `FFOA_sub.m` | Historical hybrid optimizer with adaptive mutation/crossover, opposition and separate 2D smell simulation |
| `main_FFOA_sub.m` | Historical benchmark batch driver (28 function IDs; dimensions 10, 30, 50) |
| `test_FFOA_simple.m` | Historical quick exploratory script (not an official benchmark test) |
| `cec13_func.m` | Seven simple analytical functions cycled over IDs 1–28, **not CEC2013** |
| `cec13_func.cpp` | Historical CEC-related C++ MEX implementation needing audit |
| `cec13_func.mexw64` | Precompiled Windows 64-bit MEX; do not execute without provenance checks |
| `input_data.zip` | Archived benchmark-related data; verify and extract before use |
| `ffoa_demo.m` | Standalone FOA-inspired toy minimizer for teaching and automated checks |
| `run_smoke_test.m` | Self-contained reproducibility and numerical sanity checks |
| `All ppts/` | Historical presentations |

## Key research cautions

- The original `FFOA_sub.m` is **not a pure canonical FOA**. Its high-dimensional search resembles differential evolution, and its two-dimensional smell calculation is disconnected from the actual benchmark objective.
- The historical batch driver uses CEC2013 optimal-value offsets, which are **incorrect when applied to the simplified MATLAB surrogate**.
- MATLAB may prioritize a same-named platform-compatible MEX over the `.m` file. Run `which cec13_func -all` and verify which evaluator is loaded.
- The existing C++ includes Windows-specific headers and a suspicious `fscanf` format/type mismatch. A prebuilt binary alone does not prove validity.
- The legacy source has concerns around evaluation counting, checkpoint indexing, reproducible random seeds and experimental file output. See the [audit](docs/CODE_REVIEW.md).
- MATLAB is the intended environment; GNU Octave compatibility and official CEC2013 benchmark reproduction have **not** been verified.

## Methodology and reporting

For any research result, disclose the exact benchmark evaluator/version, function and dimension, bounds, seed, number of independent runs, function evaluations including initialization, stopping conditions, fitness definition and reference optimum. Report per-run results and meaningful aggregates; compare competing algorithms using identical evaluation budgets.

## License

[MIT License](LICENSE) covers repository material governed by that license. Confirm the provenance and licenses of independently sourced benchmark datasets and historical third-party artifacts before redistribution.
