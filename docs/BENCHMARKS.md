# Benchmark integrity and execution

## Two distinct evaluators

| Attribute | `cec13_func.m` in this repo | Official CEC2013 evaluator |
| --- | --- | --- |
| Purpose | Lightweight demonstration | Published benchmark comparison |
| Functions | Seven analytical formulas, cycled over IDs 1–28 | 28 defined benchmark test functions |
| Shifts/rotations | Not the official suite | Suite-defined shift/rotation data |
| Optimum offsets | Not the CEC2013 biases | Function-specific reference optima |
| Results comparable to official CEC2013? | **No** | Only after independent validation |
| Prerequisites | MATLAB | Verified official evaluator + data files |

The simplified MATLAB function maps `func_num` to `mod(func_num-1,7)+1`. Thus function IDs 8, 15, 22 and so forth repeat earlier toy functions. This is useful as a quick test but **invalidates any claim of running 28 distinct CEC2013 functions** through this file.

The MATLAB function returns raw analytical values. In contrast, the historical main script initializes `foptimal=[-1400:100:-100 100:100:1400]` and computes `f_best - foptimal(i)`. Those targets only make sense with a correctly implemented, biased CEC2013 evaluator.

## Official-benchmark preparation

1. Obtain the CEC2013 suite and its authorized data files from a trustworthy source; verify provenance and any licensing terms.
2. Inspect `cec13_func.cpp` before use. The repository version has Windows-specific includes and concerns listed in [CODE_REVIEW.md](CODE_REVIEW.md). Prefer an independently verified implementation.
3. Check `which cec13_func -all`; the platform-specific MEX and `.m` fallback share a name. Explicitly ensure MATLAB calls the intended evaluator.
4. If using a MEX, compile it in your own trusted environment and verify the loaded binary architecture. Avoid blindly executing the checked-in `.mexw64` artifact.
5. Validate correct outputs on published reference vectors, including dimensions and multiple function IDs. Confirm the matrix orientation: `D x N` candidates in, `1 x N` values out.
6. Set a fixed seed for each independent run and establish a consistent maximum FES budget. Track all objective calls, including initialization.
7. Run a small controlled experiment and inspect checkpoint/error output before any full benchmark or paper submission.
8. Separate raw scores from reference-corrected errors, report all individual runs and aggregate statistics, and retain evaluator version and reproducible settings.

## Historical batch parameters

`main_FFOA_sub.m` requests 28 function IDs at dimensions 10, 30 and 50. It uses population sizes 50, 100 and 150, iteration parameters 2000, 3000 and 3333, respectively, and five repetitions. Its `MaxFES=pop_size*iter_max` formula does not by itself guarantee that actual objective calls match that value.

**Do not interpret historical result files as validated CEC2013 measurements until the evaluator and the FES accounting are corrected and verified.**

## Simple smoke test (no MEX)

```matlab
run_smoke_test
```

This tests a separate explicitly labeled toy objective with a known optimum at zero. It does not establish benchmark competitiveness.

## Suggestions for future formal experiments

- Include baseline algorithms using identical FES budgets and test instances.
- Report seeds, per-run raw fitness/error and timing methodology.
- Verify dimension support and suite-specific optimum values.
- Implement robust checkpoint logging and export CSV/JSON for analysis.
- Consider published CEC2013 rules for number of runs and stopping conditions; never infer compliance solely from the legacy script.
