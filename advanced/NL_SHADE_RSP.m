function [bestx, Convergence_curve] = NL_SHADE_RSP(N, MaxFEs, lb, ub, dim, fobj)
% NL-SHADE-RSP adapted from ad/NL_SHADE_RSP.m to the local framework.

dim = floor(dim);
MaxFEs = floor(MaxFEs);
if dim <= 0 || MaxFEs <= 0
    bestx = [];
    Convergence_curve = [];
    return;
end

lower = NLSHADE_bound_vector(lb, dim);
upper = NLSHADE_bound_vector(ub, dim);
if any(upper <= lower)
    error('NL_SHADE_RSP:InvalidBounds', 'Upper bounds must be greater than lower bounds.');
end

if MaxFEs < 4
    [bestx, Convergence_curve] = NLSHADE_short_budget(MaxFEs, lower, upper, dim, fobj);
    return;
end

Pmax = 0.4;
Pmin = 0.2;
H = 5;
archiveRate = 2.1;
Ninit = min(max(4, round(N)), MaxFEs);
N = Ninit;
Nmin = min(4, Ninit);

MF = 0.5 * ones(H, 1);
MCR = 0.5 * ones(H, 1);
Hidx = 1;
archive = [];
pA = 0.5;

pop = repmat(lower, N, 1) + rand(N, dim) .* repmat(upper - lower, N, 1);
fit = zeros(N, 1);
FEs = 0;
for i = 1:N
    fit(i) = NLSHADE_eval(fobj, pop(i, :));
    FEs = FEs + 1;
end

[bestfit, bestIndex] = min(fit);
bestx = pop(bestIndex, :);
Convergence_curve = bestfit;

while FEs < MaxFEs
    ratio = FEs / MaxFEs;
    nonlinear = ratio ^ (1 - ratio);
    targetN = round((Nmin - Ninit) * nonlinear + Ninit);
    targetN = max(Nmin, min(N, targetN));
    pRate = Pmax + (Pmin - Pmax) * ratio;

    Fpool = zeros(N, 1);
    CRpool = zeros(N, 1);
    for i = 1:N
        idx = randi(H);
        F = MF(idx) + 0.1 * tan(pi * (rand - 0.5));
        while F <= 0
            F = MF(idx) + 0.1 * tan(pi * (rand - 0.5));
        end
        Fpool(i) = min(F, 1);

        CR = MCR(idx) + 0.1 * randn;
        CRpool(i) = min(max(CR, 0), 1);
    end

    [fit, order] = sort(fit, 'ascend');
    pop = pop(order, :);
    [CRpool, ~] = sort(CRpool, 'ascend');
    oldpop = pop;
    oldfit = fit;

    if ratio < 0.5
        CRb = 0;
    else
        CRb = 2 * (ratio - 0.5);
    end

    archiveSize = size(archive, 1);
    trial = pop;
    arcFlag = false(N, 1);
    pCount = max(round(pRate * N), 2);
    pCount = min(pCount, N);

    for i = 1:N
        pbestIndex = randi(pCount);
        x1 = NLSHADE_sample_except(N, 1, [i, pbestIndex]);

        if archiveSize > 0 && rand < pA
            arcFlag(i) = true;
            x2 = randi(archiveSize);
            mutant = pop(i, :) + ...
                Fpool(i) * (pop(pbestIndex, :) - pop(i, :)) + ...
                Fpool(i) * (pop(x1, :) - archive(x2, :));
        else
            x2 = NLSHADE_sample_except(N, 1, [i, pbestIndex, x1]);
            mutant = pop(i, :) + ...
                Fpool(i) * (pop(pbestIndex, :) - pop(i, :)) + ...
                Fpool(i) * (pop(x1, :) - pop(x2, :));
        end

        mutant = NLSHADE_bound_midpoint(mutant, pop(i, :), lower, upper);
        if rand < 0.5
            trial(i, :) = NLSHADE_binomial_crossover(mutant, pop(i, :), CRb);
        else
            trial(i, :) = NLSHADE_exponential_crossover(mutant, pop(i, :), CRpool(i));
        end
        trial(i, :) = NLSHADE_bound_midpoint(trial(i, :), pop(i, :), lower, upper);
    end

    evalCount = min(N, MaxFEs - FEs);
    trialfit = oldfit;
    for i = 1:evalCount
        trialfit(i) = NLSHADE_eval(fobj, trial(i, :));
        FEs = FEs + 1;
    end

    replace = false(N, 1);
    replace(1:evalCount) = trialfit(1:evalCount) <= fit(1:evalCount);
    improved = false(N, 1);
    improved(1:evalCount) = trialfit(1:evalCount) < fit(1:evalCount);

    arcImproved = improved & arcFlag;
    popImproved = improved & ~arcFlag;
    deltaArchive = NLSHADE_mean_positive(oldfit(arcImproved) - trialfit(arcImproved));
    deltaPop = NLSHADE_mean_positive(oldfit(popImproved) - trialfit(popImproved));
    if deltaArchive + deltaPop > 0
        pA = min(0.9, max(0.1, deltaArchive / (deltaArchive + deltaPop)));
    end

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
        MCR(Hidx) = sum(weights .* SCR);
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

function value = NLSHADE_eval(fobj, x)
value = fobj(x);
value = value(1);
end

function bounds = NLSHADE_bound_vector(bound, dim)
if isscalar(bound)
    bounds = bound * ones(1, dim);
else
    bounds = reshape(bound, 1, []);
    if numel(bounds) ~= dim
        error('NL_SHADE_RSP:InvalidBounds', 'Bound vector length must match dim.');
    end
end
end

function [bestx, curve] = NLSHADE_short_budget(MaxFEs, lower, upper, dim, fobj)
bestfit = inf;
bestx = lower;
curve = zeros(1, MaxFEs);
for i = 1:MaxFEs
    x = lower + rand(1, dim) .* (upper - lower);
    fx = NLSHADE_eval(fobj, x);
    if fx < bestfit
        bestfit = fx;
        bestx = x;
    end
    curve(i) = bestfit;
end
end

function idx = NLSHADE_sample_except(N, k, exclude)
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

function y = NLSHADE_bound_midpoint(y, parent, lower, upper)
low = y < lower;
high = y > upper;
y(low) = (parent(low) + lower(low)) / 2;
y(high) = (parent(high) + upper(high)) / 2;
y = min(max(y, lower), upper);
end

function y = NLSHADE_binomial_crossover(v, parent, CR)
dim = numel(parent);
mask = rand(1, dim) < CR;
mask(randi(dim)) = true;
y = parent;
y(mask) = v(mask);
end

function y = NLSHADE_exponential_crossover(v, parent, CR)
dim = numel(parent);
y = parent;
startLoc = randi(dim);
L = 1;
while L < dim && rand < CR
    L = L + 1;
end
idx = mod((startLoc - 1):(startLoc + L - 2), dim) + 1;
y(idx) = v(idx);
end

function value = NLSHADE_mean_positive(values)
values = values(values > 0);
if isempty(values)
    value = 0;
else
    value = mean(values);
end
end
