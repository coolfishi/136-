function [bestx, Convergence_curve] = IMODE(N, MaxFEs, lb, ub, dim, fobj)
% IMODE adapted to the local single-file MaxFEs framework.
% Original ad/IMODE.m is an operator subroutine; this file wraps the
% multi-operator DE logic as a complete optimizer.

dim = floor(dim);
MaxFEs = floor(MaxFEs);
if dim <= 0 || MaxFEs <= 0
    bestx = [];
    Convergence_curve = [];
    return;
end

lower = IMODE_bound_vector(lb, dim);
upper = IMODE_bound_vector(ub, dim);
if any(upper <= lower)
    error('IMODE:InvalidBounds', 'Upper bounds must be greater than lower bounds.');
end

if MaxFEs < 4
    [bestx, Convergence_curve] = IMODE_short_budget(MaxFEs, lower, upper, dim, fobj);
    return;
end

Ninit = min(max(4, round(N)), MaxFEs);
N = Ninit;
Nmin = min(4, Ninit);
memory_size = 5;
hist_pos = 1;
archive_rate = 2.6;
archive = [];
prob = ones(1, 3) / 3;
memory_f = 0.5 * ones(1, memory_size);
memory_cr = 0.5 * ones(1, memory_size);

pop = repmat(lower, N, 1) + rand(N, dim) .* repmat(upper - lower, N, 1);
fit = zeros(N, 1);
FEs = 0;
for i = 1:N
    fit(i) = IMODE_eval(fobj, pop(i, :));
    FEs = FEs + 1;
end

[bestfit, bestIndex] = min(fit);
bestx = pop(bestIndex, :);
Convergence_curve = bestfit;

while FEs < MaxFEs
    [fit, order] = sort(fit, 'ascend');
    pop = pop(order, :);
    oldpop = pop;
    oldfit = fit;

    trial = pop;
    Fpool = zeros(N, 1);
    CRpool = zeros(N, 1);
    opIndex = zeros(N, 1);
    popAll = [pop; archive];
    archiveSize = size(archive, 1);

    for i = 1:N
        memIndex = randi(memory_size);
        F = memory_f(memIndex) + 0.1 * tan(pi * (rand - 0.5));
        while F <= 0
            F = memory_f(memIndex) + 0.1 * tan(pi * (rand - 0.5));
        end
        F = min(F, 1);

        if memory_cr(memIndex) == -1
            CR = 0;
        else
            CR = memory_cr(memIndex) + 0.1 * randn;
            CR = min(max(CR, 0), 1);
        end

        op = find(rand <= cumsum(prob), 1, 'first');
        if isempty(op)
            op = 3;
        end
        opIndex(i) = op;
        Fpool(i) = F;
        CRpool(i) = CR;

        if op == 3
            pCount = max(round(0.5 * N), 2);
        else
            pCount = max(round(0.25 * N), 2);
        end
        pCount = min(pCount, N);
        pbest = pop(randi(pCount), :);

        r1 = IMODE_sample_except(N, 1, i);
        r3 = IMODE_sample_except(N, 1, [i, r1]);
        r2 = IMODE_sample_except(N + archiveSize, 1, [i, r1, r3]);

        switch op
            case 1
                v = pop(i, :) + F .* (pbest - pop(i, :) + pop(r1, :) - popAll(r2, :));
            case 2
                v = pop(i, :) + F .* (pbest - pop(i, :) + pop(r1, :) - pop(r3, :));
            otherwise
                v = F .* pop(r1, :) + F .* (pbest - pop(r3, :));
        end

        v = IMODE_bound_midpoint(v, pop(i, :), lower, upper);
        if rand < 0.4
            trial(i, :) = IMODE_binomial_crossover(v, pop(i, :), CR);
        else
            trial(i, :) = IMODE_exponential_crossover(v, pop(i, :), CR);
        end
    end

    evalCount = min(N, MaxFEs - FEs);
    trialfit = oldfit;
    for i = 1:evalCount
        trialfit(i) = IMODE_eval(fobj, trial(i, :));
        FEs = FEs + 1;
    end

    success = false(N, 1);
    success(1:evalCount) = trialfit(1:evalCount) < fit(1:evalCount);
    diff = abs(fit(success) - trialfit(success));
    if any(success)
        archive = [archive; oldpop(success, :)];
        pop(success, :) = trial(success, :);
        fit(success) = trialfit(success);

        opImprove = zeros(1, 3);
        relImprove = max(0, (oldfit(success) - trialfit(success)) ./ max(abs(oldfit(success)), eps));
        successOps = opIndex(success);
        for op = 1:3
            values = relImprove(successOps == op);
            if ~isempty(values)
                opImprove(op) = mean(values);
            end
        end
        if sum(opImprove) > 0
            prob = max(0.1, min(0.9, opImprove ./ sum(opImprove)));
            prob = prob ./ sum(prob);
        end

        goodF = Fpool(success);
        goodCR = CRpool(success);
        weights = diff ./ sum(diff);
        denomF = sum(weights .* goodF);
        if denomF > 0
            memory_f(hist_pos) = sum(weights .* goodF .* goodF) / denomF;
        end

        denomCR = sum(weights .* goodCR);
        if max(goodCR) == 0 || memory_cr(hist_pos) == -1
            memory_cr(hist_pos) = -1;
        elseif denomCR > 0
            memory_cr(hist_pos) = sum(weights .* goodCR .* goodCR) / denomCR;
        end

        hist_pos = hist_pos + 1;
        if hist_pos > memory_size
            hist_pos = 1;
        end
    else
        memory_f(hist_pos) = 0.5;
        memory_cr(hist_pos) = 0.5;
    end

    [currentBest, bestIndex] = min(fit);
    if currentBest < bestfit
        bestfit = currentBest;
        bestx = pop(bestIndex, :);
    end
    Convergence_curve(end + 1) = bestfit;

    targetN = round(((Nmin - Ninit) / MaxFEs) * FEs + Ninit);
    targetN = max(Nmin, min(N, targetN));
    if N > targetN
        [fit, order] = sort(fit, 'ascend');
        pop = pop(order, :);
        pop(targetN + 1:end, :) = [];
        fit(targetN + 1:end) = [];
        N = targetN;
    end

    archiveMax = round(archive_rate * N);
    if size(archive, 1) > archiveMax
        archive = archive(randperm(size(archive, 1), archiveMax), :);
    end
end
end

function value = IMODE_eval(fobj, x)
value = fobj(x);
value = value(1);
end

function bounds = IMODE_bound_vector(bound, dim)
if isscalar(bound)
    bounds = bound * ones(1, dim);
else
    bounds = reshape(bound, 1, []);
    if numel(bounds) ~= dim
        error('IMODE:InvalidBounds', 'Bound vector length must match dim.');
    end
end
end

function [bestx, curve] = IMODE_short_budget(MaxFEs, lower, upper, dim, fobj)
bestfit = inf;
bestx = lower;
curve = zeros(1, MaxFEs);
for i = 1:MaxFEs
    x = lower + rand(1, dim) .* (upper - lower);
    fx = IMODE_eval(fobj, x);
    if fx < bestfit
        bestfit = fx;
        bestx = x;
    end
    curve(i) = bestfit;
end
end

function idx = IMODE_sample_except(N, k, exclude)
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

function y = IMODE_bound_midpoint(y, parent, lower, upper)
low = y < lower;
high = y > upper;
y(low) = (parent(low) + lower(low)) / 2;
y(high) = (parent(high) + upper(high)) / 2;
y = min(max(y, lower), upper);
end

function y = IMODE_binomial_crossover(v, parent, CR)
dim = numel(parent);
mask = rand(1, dim) < CR;
mask(randi(dim)) = true;
y = parent;
y(mask) = v(mask);
end

function y = IMODE_exponential_crossover(v, parent, CR)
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
