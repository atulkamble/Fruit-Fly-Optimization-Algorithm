function result = ffoa_demo(objective, dimension, lowerBound, upperBound, populationSize, maxEvaluations, seed)
%FFOA_DEMO Self-contained FOA-inspired demonstration, NOT official CEC2013.
%   RESULT = FFOA_DEMO(OBJECTIVE,D,LOWER,UPPER,POPULATION,MAXFES,SEED)
%   minimizes a scalar objective applied to a 1-by-D candidate vector.
%   The function uses local perturbations around the incumbent best.
%   It is intentionally distinct from the historical FFOA_sub hybrid.
%
%   result.bestPosition    1-by-D best candidate
%   result.bestValue       best observed objective (minimization)
%   result.evaluations     exact number of objective evaluations
%   result.bestHistory     monotone best-so-far trace including initial fly
%
%   This demonstration is not a canonical FOA research implementation.
    if nargin < 7
        seed = 42;
    end
    validateattributes(dimension, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(populationSize, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(maxEvaluations, {'numeric'}, {'scalar','integer','positive'});
    assert(isa(objective,'function_handle'), 'objective must be a function handle.');
    assert(maxEvaluations >= populationSize, 'Budget must cover initial population.');
    lb = expandBound(lowerBound, dimension);
    ub = expandBound(upperBound, dimension);
    assert(all(isfinite(lb)) && all(isfinite(ub)) && all(lb < ub), 'Invalid bounds.');
    rng(seed, 'twister');
    population = repmat(lb,populationSize,1) + rand(populationSize,dimension).*repmat(ub-lb,populationSize,1);
    bestValue = Inf;
    bestPosition = NaN(1,dimension);
    history = zeros(maxEvaluations,1);
    evaluations = 0;
    radius = 0.15*(ub-lb);
    for i = 1:populationSize
        value = evaluateOne(objective,population(i,:));
        evaluations = evaluations + 1;
        if value < bestValue
            bestValue = value;
            bestPosition = population(i,:);
        end
        history(evaluations) = bestValue;
    end
    while evaluations < maxEvaluations
        % Each generation samples flies around the best-known position.
        batch = min(populationSize,maxEvaluations-evaluations);
        for i = 1:batch
            candidate = bestPosition + (2*rand(1,dimension)-1).*radius;
            candidate = min(ub,max(lb,candidate));
            value = evaluateOne(objective,candidate);
            evaluations = evaluations + 1;
            if value < bestValue
                bestValue = value;
                bestPosition = candidate;
            end
            history(evaluations) = bestValue;
        end
        radius = max(radius * 0.97, 1e-6 * (ub-lb));
    end
    result = struct('bestPosition',bestPosition,'bestValue',bestValue, ...
                    'evaluations',evaluations,'bestHistory',history);
end

function vec = expandBound(bound,dimension)
    validateattributes(bound,{'numeric'},{'vector','real','nonempty'});
    if isscalar(bound)
        vec = repmat(double(bound),1,dimension);
    else
        assert(numel(bound)==dimension,'Bound vector must have D elements.');
        vec = reshape(double(bound),1,dimension);
    end
end

function value = evaluateOne(objective,position)
    value = objective(position);
    validateattributes(value,{'numeric'},{'scalar','real','finite'});
end
