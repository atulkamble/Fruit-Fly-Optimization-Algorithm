# Source audit — 2026-12-21

This is a **static source review**. MATLAB and the compiled Windows MEX were **not executed** as part of this audit. The following findings are grounded in the repository files and should be addressed before treating research results as validated.

| Severity | Source | Finding | Consequence / suggested action |
| --- | --- | --- | --- |
| Critical | `cec13_func.m` | Seven toy analytical functions are repeated across 28 IDs | Not equivalent to official CEC2013; use only for illustrative tests |
| Critical | `main_FFOA_sub.m` | Applies CEC2013 optimum offsets to the simplified evaluator when that evaluator is loaded | Reported benchmark errors are scientifically invalid in this mode |
| High | `cec13_func.cpp` | Contains `#include <WINDOWS.H>` and `fscanf(...,"%Lf",&M[i])` although `M` is `double*` | Portability concerns and a type/format mismatch; audit before compilation |
| High | `cec13_func.cpp` | Allocates `mxCreateDoubleMatrix(1,m,...)` for `m` candidates, while `m=mxGetN(prhs[0])`; this output dimension is correct, but other code assumes input data files exist | Explicitly verify archive extraction, expected file names and known-answer tests |
| High | `FFOA_sub.m` | Inner 2D smell search uses `itermax` iterations **inside** each outer iteration | Potentially expensive and unrelated to reported objective-call budget |
| High | `FFOA_sub.m` | Checkpoint index `cont` is incremented without explicit bounds checks; two threshold checks may both write | Could index beyond `Record_MaxFES`/the output matrix; refactor checkpoint capture |
| High | `FFOA_sub.m` | FES starts at `PS` but outer iteration count and `MaxFES=PS*itermax` are not a single source of truth | Stop based on actual FES, not only iteration count |
| Medium | `FFOA_sub.m` | `max_variance=max(variance_pop)` and subsequent divisions may encounter zero | Guard degenerate populations and ensure finite probabilities |
| Medium | `FFOA_sub.m` | `prob_opposition` formula can exceed 1; `opposition`, `tipoF` and `tipoCR` parameters are passed but not used as feature switches | Document and validate the intended method rather than assuming parameters control it |
| Medium | `FFOA_sub.m` | `rand('state',sum(100*clock))` re-seeds on entry | Prevents systematic per-run reproducibility; use controlled `rng(seed)` |
| Medium | `main_FFOA_sub.m` | Historical `save(fname)` with `.txt` extension and append-mode `fopen(...,'at')` | Results may not be ordinary text and reruns may duplicate records |
| Medium | `test_FFOA_simple.m` | Calculates `std` from one run; final summary uses partially filled matrices | Standard deviation is not meaningful for one trial; explicitly label single-run diagnostics |

## Non-destructive remediation strategy

Rather than rewrite an unverified historical research algorithm in place, this update:

1. Corrects public-facing scientific claims and adds source-specific caveats.
2. Adds a new, deterministic teaching/smoke-test implementation that does **not** pretend to reproduce the legacy algorithm or CEC2013.
3. Retains the historical `.m`, `.cpp`, `.mexw64`, `.zip` and presentation files unchanged for provenance.
4. Documents the steps needed to verify or replace the evaluator and fix FES/checkpoint logic before publishing benchmark conclusions.

## Recommended next engineering change

Create a separate modernized implementation with (a) unit tests for numerical bounds and evaluator output shape; (b) exact evaluation budgets; (c) reproducible RNG streams; (d) guaranteed one-time checkpoint writes; and (e) verified CEC2013 reference vectors. Compare its outputs with the historical implementation before removing or altering legacy paths.
