function [bestx, Convergence_curve] = EA4eig(N, MaxFEs, lb, ub, dim, fobj)
% EA4eig adapted to the local single-file MaxFEs framework.
% Interface:
%   [bestx, Convergence_curve] = EA4eig(N, MaxFEs, lb, ub, dim, fobj)

dim = floor(dim);
MaxFEs = floor(MaxFEs);

if dim <= 0 || MaxFEs <= 0
    bestx = [];
    Convergence_curve = [];
    return;
end

lower = EA4eig_bound_vector(lb, dim);
upper = EA4eig_bound_vector(ub, dim);
if any(upper <= lower)
    error('EA4eig:InvalidBounds', 'Upper bounds must be greater than lower bounds.');
end

if MaxFEs < 5
    [bestx, Convergence_curve] = EA4eig_short_budget(MaxFEs, lower, upper, dim, fobj);
    return;
end

N_init = min(max(5, round(N)), MaxFEs);
N = N_init;
Nmin = max(5, min(10, N_init));

h = 4;
n0 = 2;
ni = n0 * ones(1, h);
delta = 1 / (5 * h);

P = zeros(N, dim + 1);
P(:, 1:dim) = repmat(lower, N, 1) + rand(N, dim) .* repmat(upper - lower, N, 1);
for i = 1:N
    P(i, dim + 1) = EA4eig_eval(fobj, P(i, 1:dim));
end
FEs = N;

[bestfit, bestIndex] = min(P(:, dim + 1));
bestx = P(bestIndex, 1:dim);
Convergence_curve = bestfit;

% IDE parameters.
gmax = max(1, round(MaxFEs / N_init));
T = max(1, gmax / 10);
GT = max(1, fix(gmax / 2));
gt = GT;
g = 0;
Tcurr = 0;

% CoBiDE/eigen crossover parameters.
CBps = 0.5;
peig = 0.4;
CBF = zeros(N, 1);
CBCR = zeros(N, 1);
for i = 1:N
    CBF(i) = EA4eig_new_cbf();
    CBCR(i) = EA4eig_new_cbcr();
end

% CMA-ES parameters.
sigma = mean(upper - lower) / 2;
oldPop = P(:, 1:dim)';
myeps = 1e-15;
[mu, weights, mueff, cc, cs, c1, cmu, damps] = EA4eig_cma_parameters(N, dim);
pc = zeros(dim, 1);
ps = zeros(dim, 1);
B = eye(dim);
cmaD = ones(dim, 1);
CC = eye(dim);
invsqrtC = eye(dim);
eigeneval = 0;
chiN = dim ^ 0.5 * (1 - 1 / (4 * dim) + 1 / (21 * dim ^ 2));

% jSO parameters.
Asize_max = round(N * 2.6);
Asize = 0;
A = [];
H = 5;
MF = 0.3 * ones(1, H);
MCR = 0.8 * ones(1, H);
MF(H) = 0.9;
MCR(H) = 0.9;
k = 1;
pmax = 0.25;
pmin = pmax / 2;

while FEs < MaxFEs
    [hh, p_min] = EA4eig_roulette(ni);
    if p_min < delta
        ni = n0 * ones(1, h);
    end

    switch hh
        case 1
            % One CoBiDE generation, optionally in eigenspace.
            evalCount = min(N, MaxFEs - FEs);
            Q = P;
            useEig = rand < peig;
            if useEig
                EigVect = EA4eig_eigvec(P, dim, N, CBps);
            end

            for i = 1:evalCount
                idx = EA4eig_sample_except(N, 3, i);
                r1 = P(idx(1), 1:dim);
                r2 = P(idx(2), 1:dim);
                r3 = P(idx(3), 1:dim);
                v = r1 + CBF(i) * (r2 - r3);
                v = EA4eig_reflect(v, lower, upper);

                y = P(i, 1:dim);
                change = find(rand(1, dim) < CBCR(i));
                if isempty(change)
                    change = 1 + fix(dim * rand(1));
                end

                if useEig
                    yeig = EigVect' * y';
                    veig = EigVect' * v';
                    yeig(change) = veig(change);
                    y = (EigVect * yeig)';
                else
                    y(change) = v(change);
                end

                y = EA4eig_reflect(y, lower, upper);
                Q(i, :) = [y, EA4eig_eval(fobj, y)];
                FEs = FEs + 1;
            end

            for i = 1:evalCount
                if Q(i, dim + 1) <= P(i, dim + 1)
                    P(i, :) = Q(i, :);
                    ni(hh) = ni(hh) + 1;
                else
                    CBF(i) = EA4eig_new_cbf();
                    CBCR(i) = EA4eig_new_cbcr();
                end
            end

        case 2
            % One IDE generation.
            [P, order] = sortrows(P, dim + 1);
            CBF = CBF(order);
            CBCR = CBCR(order);
            Q = P;
            IDEps = 0.1 + 0.9 * 10 ^ (5 * (g / gmax - 1));
            pd = 0.1 * IDEps;
            if g < gt
                SRT = 0;
            else
                SRT = 0.1;
            end

            for i = 1:N
                idx = EA4eig_sample_except(N, 4, i);
                o = idx(1);
                if g <= gt
                    o = i;
                end
                r1i = idx(2);
                r2i = idx(3);
                r3i = idx(4);

                xo = P(o, 1:dim);
                xr1 = P(r1i, 1:dim);
                xr2 = P(r2i, 1:dim);
                xr3 = P(r3i, 1:dim);

                indperturb = find(rand(1, dim) < pd);
                randomPoint = lower + rand(1, dim) .* (upper - lower);
                xr3(indperturb) = randomPoint(indperturb);

                Fo = o / N + 0.1 * randn(1);
                while Fo <= 0 || Fo > 1
                    Fo = o / N + 0.1 * randn(1);
                end

                high_ind_S = max(1, fix(IDEps * N));
                if o > high_ind_S && r1i > high_ind_S
                    candidates = setdiff(1:high_ind_S, [idx, i]);
                    if ~isempty(candidates)
                        r1i = candidates(1 + fix(rand(1) * numel(candidates)));
                        xr1 = P(r1i, 1:dim);
                    end
                end

                if (g > gt) && (rand < 0.5)
                    Q(i, 1:dim) = P(i, 1:dim) + Fo * (xr1 - xo) + Fo * (xr2 - xr3);
                else
                    Q(i, 1:dim) = xo + Fo * (xr1 - xo) + Fo * (xr2 - xr3);
                end
            end

            if rand < peig
                EigVect = EA4eig_eigvec(P, dim, N, CBps);
                for i = 1:N
                    y = P(i, 1:dim);
                    v = Q(i, 1:dim);
                    yeig = EigVect' * y';
                    veig = EigVect' * v';
                    change = find(rand(1, dim) < CBCR(i));
                    if isempty(change)
                        change = 1 + fix(dim * rand(1));
                    end
                    yeig(change) = veig(change);
                    Q(i, 1:dim) = EA4eig_reflect((EigVect * yeig)', lower, upper);
                end
            else
                for i = 1:N
                    CR = i / N + 0.1 * randn(1);
                    while CR < 0 || CR > 1
                        CR = i / N + 0.1 * randn(1);
                    end
                    jrand = 1 + fix(rand(1) * dim);
                    for j = 1:dim
                        if ~(rand(1) <= CR || j == jrand)
                            Q(i, j) = P(i, j);
                        end
                        if Q(i, j) < lower(j) || Q(i, j) > upper(j)
                            Q(i, j) = lower(j) + rand(1) * (upper(j) - lower(j));
                        end
                    end
                end
            end

            evalCount = min(N, MaxFEs - FEs);
            for i = 1:evalCount
                Q(i, dim + 1) = EA4eig_eval(fobj, Q(i, 1:dim));
                FEs = FEs + 1;
            end

            indsucc = find(Q(1:evalCount, dim + 1) <= P(1:evalCount, dim + 1));
            ni(hh) = ni(hh) + numel(indsucc);
            SR = numel(indsucc) / N;
            if g < gt
                if SR <= SRT
                    Tcurr = Tcurr + 1;
                else
                    Tcurr = 0;
                end
                if Tcurr >= T
                    gt = g;
                end
            end
            P(indsucc, :) = Q(indsucc, :);
            [P, order] = sortrows(P, dim + 1);
            CBF = CBF(order);
            CBCR = CBCR(order);
            g = g + 1;

        case 3
            % One CMA-ES generation.
            [P, order] = sortrows(P, dim + 1);
            CBF = CBF(order);
            CBCR = CBCR(order);

            xmean = P(1:mu, 1:dim)' * weights;
            sampleCount = min(N, MaxFEs - FEs);
            Pop = zeros(dim, sampleCount);
            PopFit = zeros(1, sampleCount);
            for kk = 1:sampleCount
                Pop(:, kk) = xmean + sigma * B * (cmaD .* randn(dim, 1));
                oldCol = min(kk, size(oldPop, 2));
                below = find(Pop(:, kk) < lower');
                Pop(below, kk) = (oldPop(below, oldCol) + lower(below)') / 2;
                above = find(Pop(:, kk) > upper');
                Pop(above, kk) = (oldPop(above, oldCol) + upper(above)') / 2;

                Pop(:, kk) = EA4eig_reflect(Pop(:, kk)', lower, upper)';
                PopFit(kk) = EA4eig_eval(fobj, Pop(:, kk)');
                FEs = FEs + 1;

                [worstFit, worstIndex] = max(P(:, dim + 1));
                if PopFit(kk) < worstFit
                    P(worstIndex, :) = [Pop(:, kk)', PopFit(kk)];
                    ni(hh) = ni(hh) + 1;
                end
            end

            if sampleCount > 0
                [PopFit, FitInd] = sort(PopFit);
                xold = xmean;
                muEff = min(mu, sampleCount);
                weightsEff = weights(1:muEff);
                weightsEff = weightsEff / sum(weightsEff);
                xmean = Pop(:, FitInd(1:muEff)) * weightsEff;
                oldPop = Pop;

                if sampleCount >= 2 && sigma > 0
                    ps = (1 - cs) * ps + sqrt(cs * (2 - cs) * mueff) * invsqrtC * (xmean - xold) / sigma;
                    hsig = sum(ps .^ 2) / (1 - (1 - cs) ^ (2 * FEs / N)) / dim < 2 + 4 / (dim + 1);
                    pc = (1 - cc) * pc + hsig * sqrt(cc * (2 - cc) * mueff) * (xmean - xold) / sigma;

                    artmp = (1 / sigma) * (Pop(:, FitInd(1:muEff)) - repmat(xold, 1, muEff));
                    CC = (1 - c1 - cmu) * CC + c1 * (pc * pc' + (1 - hsig) * cc * (2 - cc) * CC) + cmu * artmp * diag(weightsEff) * artmp';
                    sigma = sigma * exp((cs / damps) * (norm(ps) / chiN - 1));
                end

                if ~isfinite(sigma) || sigma > 1e300 || sigma < 1e-300 || PopFit(1) <= myeps
                    sigma = mean(upper - lower) / 2;
                end

                if FEs - eigeneval > N / max(c1 + cmu, eps) / dim / 10
                    eigeneval = FEs;
                    CC = triu(CC) + triu(CC, 1)';
                    if all(isfinite(CC(:)))
                        [Bnew, Dmat] = eig(CC);
                        Dnew = sqrt(max(diag(Dmat), realmin));
                        if all(isfinite(Dnew)) && min(Dnew) > 0 && max(Dnew) <= 1e7 * min(Dnew)
                            B = Bnew;
                            cmaD = Dnew;
                            invsqrtC = B * diag(cmaD .^ -1) * B';
                        else
                            B = eye(dim);
                            cmaD = ones(dim, 1);
                            CC = eye(dim);
                            invsqrtC = eye(dim);
                        end
                    end
                end
            end

        case 4
            % One jSO generation, optionally in eigenspace.
            Fpole = -1 * ones(1, N);
            CRpole = -1 * ones(1, N);
            SCR = [];
            SF = [];
            suc = 0;
            Q = P;
            deltafce = -1 * ones(1, N);
            pp = pmax - ((pmax - pmin) * (FEs / MaxFEs));
            useEig = rand < peig;
            if useEig
                EigVect = EA4eig_eigvec(P, dim, N, CBps);
            end

            sortedP = sortrows(P, dim + 1);
            for i = 1:N
                rr = EA4eig_sample_except(H, 1, []);
                CR = MCR(rr) + sqrt(0.1) * randn(1);
                CR = min(max(CR, 0), 1);
                if FEs < (0.25 * MaxFEs)
                    CR = max(CR, 0.7);
                elseif FEs < (0.5 * MaxFEs)
                    CR = max(CR, 0.6);
                end

                F = -1;
                while F <= 0
                    F = 0.1 * tan(rand * pi - pi / 2) + MF(rr);
                end
                F = min(F, 1);
                if (FEs < (0.6 * MaxFEs)) && (F > 0.7)
                    F = 0.7;
                end
                Fpole(i) = F;
                CRpole(i) = CR;

                p = max(2, ceil(pp * N));
                pbest = sortedP(1:p, 1:dim);
                xpbest = pbest(1 + fix(p * rand(1)), :);
                xi = P(i, 1:dim);

                r1i = EA4eig_sample_except(N, 1, i);
                r1 = P(r1i, 1:dim);
                joined = [P(:, 1:dim); A];
                r2i = EA4eig_sample_except(N + Asize, 1, [i, r1i]);
                r2 = joined(r2i, :);

                if FEs < 0.2 * MaxFEs
                    Fw = 0.7 * F;
                elseif FEs < 0.4 * MaxFEs
                    Fw = 0.8 * F;
                else
                    Fw = 1.2 * F;
                end

                v = xi + Fw * (xpbest - xi) + F * (r1 - r2);
                y = xi;
                if useEig
                    yeig = EigVect' * y';
                    veig = EigVect' * v';
                    change = find(rand(1, dim) < CBCR(i));
                    if isempty(change)
                        change = 1 + fix(dim * rand(1));
                    end
                    yeig(change) = veig(change);
                    y = (EigVect * yeig)';
                else
                    change = find(rand(1, dim) < CR);
                    if isempty(change)
                        change = 1 + fix(dim * rand(1));
                    end
                    y(change) = v(change);
                end
                Q(i, 1:dim) = EA4eig_reflect(y, lower, upper);
            end

            evalCount = min(N, MaxFEs - FEs);
            for i = 1:evalCount
                Q(i, dim + 1) = EA4eig_eval(fobj, Q(i, 1:dim));
                FEs = FEs + 1;

                if Q(i, dim + 1) < P(i, dim + 1)
                    deltafce(i) = P(i, dim + 1) - Q(i, dim + 1);
                    suc = suc + 1;
                    if Asize < Asize_max
                        A = [A; P(i, 1:dim)];
                        Asize = Asize + 1;
                    else
                        replaceIndex = EA4eig_sample_except(Asize, 1, []);
                        A(replaceIndex, :) = P(i, 1:dim);
                    end
                    SCR = [SCR, CRpole(i)];
                    SF = [SF, Fpole(i)];
                end
                if Q(i, dim + 1) <= P(i, dim + 1)
                    P(i, :) = Q(i, :);
                end
            end

            if suc > 0
                MCR_old = MCR(k);
                MF_old = MF(k);
                valid = find(deltafce ~= -1);
                deltas = deltafce(valid);
                weightsDelta = deltas / sum(deltas);

                if MCR(k) == -1 || max(SCR) == 0
                    MCR(k) = -1;
                else
                    denomCR = sum(weightsDelta .* SCR);
                    if denomCR > 0
                        MCR(k) = sum(weightsDelta .* SCR .* SCR) / denomCR;
                    end
                end
                denomF = sum(weightsDelta .* SF);
                if denomF > 0
                    MF(k) = sum(weightsDelta .* SF .* SF) / denomF;
                end
                MCR(k) = (MCR(k) + MCR_old) / 2;
                MF(k) = (MF(k) + MF_old) / 2;
                k = k + 1;
                if k > H
                    k = 1;
                end
            end
            ni(hh) = ni(hh) + suc;
    end

    [currentBest, bestIndex] = min(P(:, dim + 1));
    if currentBest < bestfit
        bestfit = currentBest;
        bestx = P(bestIndex, 1:dim);
    end
    Convergence_curve(end + 1) = bestfit;

    optN = round((((Nmin - N_init) / MaxFEs) * FEs) + N_init);
    optN = max(Nmin, min(N, optN));
    if N > optN
        diffPop = N - optN;
        if N - diffPop < Nmin
            diffPop = N - Nmin;
        end
        N = N - diffPop;
        [P, order] = sortrows(P, dim + 1);
        CBF = CBF(order);
        CBCR = CBCR(order);
        P(N + 1:end, :) = [];
        CBF(N + 1:end) = [];
        CBCR(N + 1:end) = [];

        Asize_max = round(N * 2.6);
        while Asize > Asize_max
            removeIndex = EA4eig_sample_except(Asize, 1, []);
            A(removeIndex, :) = [];
            Asize = Asize - 1;
        end

        [mu, weights, mueff, cc, cs, c1, cmu, damps] = EA4eig_cma_parameters(N, dim);
    end
end
end

function value = EA4eig_eval(fobj, x)
value = fobj(x);
value = value(1);
end

function bounds = EA4eig_bound_vector(bound, dim)
if isscalar(bound)
    bounds = bound * ones(1, dim);
else
    bounds = reshape(bound, 1, []);
    if numel(bounds) ~= dim
        error('EA4eig:InvalidBounds', 'Bound vector length must match dim.');
    end
end
end

function [bestx, curve] = EA4eig_short_budget(MaxFEs, lower, upper, dim, fobj)
bestfit = inf;
bestx = lower;
curve = zeros(1, MaxFEs);
for i = 1:MaxFEs
    x = lower + rand(1, dim) .* (upper - lower);
    fx = EA4eig_eval(fobj, x);
    if fx < bestfit
        bestfit = fx;
        bestx = x;
    end
    curve(i) = bestfit;
end
end

function y = EA4eig_reflect(y, lower, upper)
for j = 1:numel(y)
    guard = 0;
    while (y(j) < lower(j) || y(j) > upper(j)) && guard < 100
        if y(j) > upper(j)
            y(j) = 2 * upper(j) - y(j);
        elseif y(j) < lower(j)
            y(j) = 2 * lower(j) - y(j);
        end
        guard = guard + 1;
    end
    if y(j) < lower(j) || y(j) > upper(j)
        y(j) = lower(j) + rand(1) * (upper(j) - lower(j));
    end
end
end

function y = EA4eig_cauchy_rnd(x0, gamma)
y = x0 + gamma * tan(pi * (rand(1) - 1 / 2));
end

function value = EA4eig_new_cbf()
if rand < 0.5
    value = EA4eig_cauchy_rnd(0.65, 0.1);
else
    value = EA4eig_cauchy_rnd(1, 0.1);
end
while value < 0
    if rand < 0.5
        value = EA4eig_cauchy_rnd(0.65, 0.1);
    else
        value = EA4eig_cauchy_rnd(1, 0.1);
    end
end
value = min(value, 1);
end

function value = EA4eig_new_cbcr()
if rand < 0.5
    value = EA4eig_cauchy_rnd(0.1, 0.1);
else
    value = EA4eig_cauchy_rnd(0.95, 0.1);
end
value = min(max(value, 0), 1);
end

function idx = EA4eig_sample_except(N, k, exclude)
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

function [res, p_min] = EA4eig_roulette(cutpoints)
ss = sum(cutpoints);
p_min = min(cutpoints) / ss;
cp = cumsum(cutpoints) / ss;
res = 1 + fix(sum(cp < rand(1)));
end

function EigVect = EA4eig_eigvec(P, dim, N, CBps)
topCount = max(2, min(N, round(N * CBps)));
Psorted = sortrows(P, dim + 1);
sample = Psorted(1:topCount, 1:dim);
if dim == 1
    EigVect = 1;
    return;
end
covMat = cov(sample);
if any(~isfinite(covMat(:)))
    EigVect = eye(dim);
else
    [EigVect, ~] = eig(covMat);
end
end

function [mu, weights, mueff, cc, cs, c1, cmu, damps] = EA4eig_cma_parameters(N, dim)
mu = max(1, floor(N / 2));
weights = log(mu + 1 / 2) - log(1:mu)';
weights = weights / sum(weights);
mueff = sum(weights) ^ 2 / sum(weights .^ 2);
cc = (4 + mueff / dim) / (dim + 4 + 2 * mueff / dim);
cs = (mueff + 2) / (dim + mueff + 5);
c1 = 2 / ((dim + 1.3) ^ 2 + mueff);
cmu = min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((dim + 2) ^ 2 + mueff));
damps = 1 + 2 * max(0, sqrt((mueff - 1) / (dim + 1)) - 1) + cs;
end
