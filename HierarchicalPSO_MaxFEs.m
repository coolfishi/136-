% 总述：
%
% HierarchicalPSO：
% PSO + 分级机制 Hierarchical
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% 详述：
%
% 分级机制（Hierarchical）：
% 由三个策略（DNS、SRS、PDS）组成。
% 论文引自：A multi-swarm particle swarm optimization algorithm based on dynamical topology and purposeful detecting
% 
function [GBEST,cg_curve]=HierarchicalPSO_MaxFEs(N,MaxFEs,lb,ub,dim,fobj)
% special process for up boundary and low boundary
if (size(ub, 2)~=1)
    dim = size(ub, 2);
else
    lb = lb*ones(1,dim);
    ub = ub*ones(1,dim);
end
% Parameters of PSO
Vmax=6;
Vmin=-6;
noP=N;
c1=2;
c2=2;
c3=2;

% Parameters of MSPSO
fes = 0;
t = 0;
Stag = 0;

Nsub = 1;
Ssub = N;

% Initializations
pos=initialization(noP,dim,ub,lb);
SubSwarmIndex = randperm(N);
Swarm = zeros(Nsub, Ssub, dim);
k = 1;
for i = 1 : Nsub
    for j = 1 : Ssub
        Swarm(i, j, :) = pos(SubSwarmIndex(k), :);
        k = k + 1;
    end
end

vel=rand(Nsub, Ssub, dim) * (Vmax - Vmin) + Vmin;

pBestScore=ones(Nsub, Ssub)*inf;
pBest=zeros(Nsub, Ssub, dim);
gBestScore = ones(Nsub, 1)*inf;
gBestScore2 = ones(Nsub, 1)*inf;
gBest = zeros(Nsub, dim);
gBest2 = zeros(Nsub, dim);

cg_curve=[];
Objective_values = zeros(Nsub, Ssub);

% First time calculating the fitness of all particles
for i = 1 : Nsub
    for j = 1 : Ssub
        x = zeros(1, dim);
        for k = 1 : dim
            x(k) = Swarm(i, j, k);
        end
        
        fitness=fobj(x);
        fes = fes + 1;
        Objective_values(i, j) = fitness;

        if(pBestScore(i, j) > fitness)
            pBestScore(i, j) = fitness;
            pBest(i, j, :) = Swarm(i, j, :);
            if(gBestScore(i) > fitness)
                gBestScore(i) = fitness;
                gBest(i, :) = Swarm(i, j, :);
            elseif(fitness < gBestScore2(i) && fitness > gBestScore(i))
                gBestScore2(i) = fitness;
                gBest2(i, :) = Swarm(i, j, :);
            end
        end
    end
end
[GBESTSCORE, gBestIndex] = min(gBestScore);
GBEST = gBest(gBestIndex,:);
minGBestScoreL = GBESTSCORE;


    
while ( fes < MaxFEs )
    t = t + 1;
    
    display('HierarchicalPSO_MaxFEs');
    display(t);
    
    % Update the W of PSO
    %w=wMax-l*((wMax-wMin)/iter);
    w=1;
    
    for i = 1 : Nsub    
        % Update the Velocity and Position of particles
        for j = 1 : Ssub
            r1 = rand();
            r2 = rand();
            for k = 1 : dim
                vel(i, j, k) = w * vel(i, j, k) + c1*rand()*(pBest(i, j, k) - Swarm(i, j, k)) + c2*rand()*(gBest(i, k) - Swarm(i, j, k)) + c3*rand()*(gBest2(i, k) - Swarm(i, j, k));

                if(vel(i, j, k) > Vmax)
                    vel(i, j, k) = Vmax;
                end
                if(vel(i, j, k) < Vmin)
                    vel(i, j, k) = Vmin;
                end            
                Swarm(i, j, k) = Swarm(i, j, k) + vel(i, j, k);
            end
        end
        
        for j = 1 : Ssub
            % Return back the particles that go beyond the boundaries of the search
            % space
            x = zeros(1, dim);
            for k = 1 : dim
                x(k) = Swarm(i, j, k);
            end
            Flag4ub=x>ub;
            Flag4lb=x<lb;
            
            x=(x.*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
            Swarm(i, j, :) = x;
            
            % Calculate objective function for each particle
            fitness=fobj(x);
            fes = fes + 1;
            Objective_values(i, j) = fitness;

            if(pBestScore(i, j) > fitness)
                pBestScore(i, j) = fitness;
                pBest(i, j, :) = Swarm(i, j, :);
                if(gBestScore(i) > fitness)
                    gBestScore(i) = fitness;
                    gBest(i, :) = Swarm(i, j, :);
                elseif(fitness < gBestScore2(i) && fitness > gBestScore(i))
                    gBestScore2(i) = fitness;
                    gBest2(i, :) = Swarm(i, j, :);
                end
            end
        end
    end
    
    % update the GBEST and Stagbest
    if ( min(gBestScore) < GBESTSCORE )
        [GBESTSCORE, gBestIndex] = min(gBestScore);
        GBEST = gBest(gBestIndex,:);
    end
    if ( min(gBestScore) == minGBestScoreL )
        Stag = Stag + 1;
    else
        minGBestScoreL = min(gBestScore);
        Stag = 0;
    end
    
    cg_curve(t) = GBESTSCORE;
end

end