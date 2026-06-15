function [bestx, Convergence_curve] = JSO(N, MaxFEs, lb, ub, dim, fobj)
% jSO adapted from ad/jSO.m to the local single-file MaxFEs framework.

dim = floor(dim);
MaxFEs = floor(MaxFEs);
if dim <= 0 || MaxFEs <= 0
    bestx = [];
    Convergence_curve = [];
    return;
end

lower = JSO_bound_vector(lb, dim);
upper = JSO_bound_vector(ub, dim);
if any(upper <= lower)
    error('JSO:InvalidBounds', 'Upper bounds must be greater than lower bounds.');
end

if MaxFEs < 4
    [bestx, Convergence_curve] = JSO_short_budget(MaxFEs, lower, upper, dim, fobj);
    return;
end

Pmax = 0.25;
Pmin = 0.125;
H = 5;
archiveRate = 2.1;
Ninit = min(max(4, round(N)), MaxFEs);
N = Ninit;
Nmin = min(4, Ninit);

MF = 0.3 * ones(H + 1, 1);
MCR = 0.8 * ones(H + 1, 1);
MF(H + 1) = 0.9;
MCR(H + 1) = 0.9;
Hidx = 1;
archive = [];

pop = repmat(lower, N, 1) + rand(N, dim) .* repmat(upper - lower, N, 1);
fit = zeros(N, 1);
FEs = 0;
for i = 1:N
    fit(i) = JSO_eval(fobj, pop(i, :));
    FEs = FEs + 1;
end

[bestfit, bestIndex] = min(fit);
bestx = pop(bestIndex, :);
Convergence_curve = bestfit;

while FEs < MaxFEs
    ratio = FEs / MaxFEs;
    targetN = round((Nmin - Ninit) / MaxFEs * FEs + Ninit);
    targetN = max(Nmin, min(N, targetN));
    pRate = Pmax + (Pmin - Pmax) * ratio;

    [fit, order] = sort(fit, 'ascend');
    pop = pop(order, :);
    oldpop = pop;
    oldfit = fit;

    Fpool = zeros(N, 1);
    CRpool = zeros(N, 1);
    for i = 1:N
        idx = randi(H + 1);
        F = MF(idx) + 0.1 * tan(pi * (rand - 0.5));
        while F <= 0
            F = MF(idx) + 0.1 * tan(pi * (rand - 0.5));
        end
        if F > 1
            F = 1;
        end
        if FEs < 0.6 * MaxFEs && F > 0.7
            F = 0.7;
        end

        CR = MCR(idx) + 0.1 * randn;
        CR = min(max(CR, 0), 1);
        if FEs < 0.25 * MaxFEs
            CR = max(CR, 0.7);
        elseif FEs < 0.5 * MaxFEs
            CR = max(CR, 0.6);
        end

        Fpool(i) = F;
        CRpool(i) = CR;
    end

    archiveSize = size(archive, 1);
    union = [pop; archive];
    trial = pop;
    pCount = max(round(pRate * N), 2);
    pCount = min(pCount, N);

    for i = 1:N
        pbestIndex = randi(pCount);
        x1 = JSO_sample_except(N, 1, [i, pbestIndex]);
        x2 = JSO_sample_except(N + archiveSize, 1, [i, pbestIndex, x1]);

        if ratio < 0.2
            w = 0.7;
        elseif ratio < 0.4
            w = 0.8;
        else
            w = 1.2;
        end

        mutant = pop(i, :) + ...
            w * Fpool(i) * (pop(pbestIndex, :) - pop(i, :)) + ...
            Fpool(i) * (pop(x1, :) - union(x2, :));
        mutant = JSO_bound_midpoint(mutant, pop(i, :), lower, upper);
        trial(i, :) = JSO_binomial_crossover(mutant, pop(i, :), CRpool(i));
        trial(i, :) = JSO_bound_midpoint(trial(i, :), pop(i, :), lower, upper);
    end

    evalCount = min(N, MaxFEs - FEs);
    trialfit = oldfit;
    for i = 1:evalCount
        trialfit(i) = JSO_eval(fobj, trial(i, :));
        FEs = FEs + 1;
    end

    replace = false(N, 1);
    replace(1:evalCount) = trialfit(1:evalCount) <= fit(1:evalCount);
    improved = false(N, 1);
    improved(1:evalCount) = trialfit(1:evalCount) < fit(1:evalCount);

    if any(replace)
        archive = [archive; oldpop(replace, :)];
        pop(replace, :) = trial(replace, :);
        fit(replace) = trialfit(replace);
    end

    if any(improved)
        diff = oldfit(improved) - trialfit(improved);
        weights = diff ./ sum(diff);
        SF = Fpool(improved);
        SCR = CRpool(improved);

        denomF = sum(weights .* SF);
        if denomF > 0
            MF(Hidx) = sum(weights .* SF .* SF) / denomF;
        end

        denomCR = sum(weights .* SCR);
        if denomCR > 0
            MCR(Hidx) = sum(weights .* SCR .* SCR) / denomCR;
        else
            MCR(Hidx) = 0;
        end
    else
        prev = mod(Hidx + H - 2, H) + 1;
        MF(Hidx) = MF(prev);
        MCR(Hidx) = MCR(prev);
    end
    Hidx = mod(Hidx, H) + 1;

    archiveMax = round(archiveRate * targetN);
    if size(archive, 1) > archiveMax
        archive = archive(randperm(size(archive, 1), archiveMax), :);
    end

    if N > targetN
        [fit, order] = sort(fit, 'ascend');
        pop = pop(order, :);
        pop(targetN + 1:end, :) = [];
        fit(targetN + 1:end) = [];
        N = targetN;
    end

    [currentBest, bestIndex] = min(fit);
    if currentBest < bestfit
        bestfit = currentBest;
        bestx = pop(bestIndex, :);
    end
    Convergence_curve(end + 1) = bestfit;
end
end

function value = JSO_eval(fobj, x)
value = fobj(x);
value = value(1);
end

function bounds = JSO_bound_vector(bound, dim)
if isscalar(bound)
    bounds = bound * ones(1, dim);
else
    bounds = reshape(bound, 1, []);
    if numel(bounds) ~= dim
        error('JSO:InvalidBounds', 'Bound vector length must match dim.');
    end
end
end

function [bestx, curve] = JSO_short_budget(MaxFEs, lower, upper, dim, fobj)
bestfit = inf;
bestx = lower;
curve = zeros(1, MaxFEs);
for i = 1:MaxFEs
    x = lower + rand(1, dim) .* (upper - lower);
    fx = JSO_eval(fobj, x);
    if fx < bestfit
        bestfit = fx;
        bestx = x;
    end
    curve(i) = bestfit;
end
end

function idx = JSO_sample_except(N, k, exclude)
pool = 1:N;
exclude = unique(exclude(exclude >= 1 & exclude <= N));
pool(exclude) = [];
if isempty(pool)
    pool = 1:N;
end
if numel(pool) >= k
    idx = pool(randperm(numel(pool), k));
else
    idx = pool(randi(numel(pool), 1, k));
end
end

function y = JSO_bound_midpoint(y, parent, lower, upper)
low = y < lower;
high = y > upper;
y(low) = (parent(low) + lower(low)) / 2;
y(high) = (parent(high) + upper(high)) / 2;
y = min(max(y, lower), upper);
end

function y = JSO_binomial_crossover(v, parent, CR)
dim = numel(parent);
mask = rand(1, dim) < CR;
mask(randi(dim)) = true;
y = parent;
y(mask) = v(mask);
end
