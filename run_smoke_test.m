% Self-contained, reproducible numerical checks; no CEC2013 MEX required.
clear;
clc;
seed = 42;
D = 5;
PS = 20;
maxFES = 200;
sphere = @(x) sum(x.^2);
result = ffoa_demo(sphere, D, -5, 5, PS, maxFES, seed);

assert(result.evaluations == maxFES, 'Function evaluation count mismatch.');
assert(numel(result.bestPosition) == D, 'Unexpected solution dimension.');
assert(all(result.bestPosition >= -5 & result.bestPosition <= 5), 'Bounds violated.');
assert(isfinite(result.bestValue), 'Non-finite final fitness.');
assert(all(diff(result.bestHistory) <= 1e-12), 'Best-so-far worsened.');
assert(abs(result.bestHistory(end)-result.bestValue) < 1e-12, 'History mismatch.');

repeat = ffoa_demo(sphere,D,-5,5,PS,maxFES,seed);
assert(isequal(result.bestHistory,repeat.bestHistory), 'Seed not reproducible.');

fprintf('Smoke test passed | objective: Sphere (toy) | seed: %d | evaluations: %d | best: %.8g\n', ...
    seed, result.evaluations, result.bestValue);
