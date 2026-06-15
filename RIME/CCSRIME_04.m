function [Best_rime,Convergence_curve]=CCSRIME_04(N,MaxFEs,lb,ub,dim,fobj)
% Config 5: eps=0.05, tau1=0.40, tau2=0.80, eta=0.20

disp('RIME  is now tackling your problem')

% ---------------- init ----------------
Best_rime=zeros(1,dim);
Best_rime_rate=inf;
Rimepop=initialization(N,dim,ub,lb);
Lb = lb.*ones(1,dim);
Ub = ub.*ones(1,dim);
FEs=0;

VPosition=zeros(1,dim); VFitness=0;
S=zeros(N,N-1);

% SAGE 参数
F1=1.0; Cr1=0.1; U1Positions=zeros(1,dim); U1Fitness=0;
F2=0.8; Cr2=0.2; U2Positions=zeros(1,dim); U2Fitness=0;
F3=1.0; Cr3=0.9; U3Positions=zeros(1,dim); U3Fitness=0;
SAGE_Fmem=[F1,F2,F3];
SAGE_CRmem=[Cr1,Cr2,Cr3];
SAGE_weights=ones(1,3)/3;
SAGE_totalAttempts=eps*ones(1,3);
SAGE_totalSuccess=zeros(1,3);
SAGE_lr=0.2;
SAGE_beta=5;

Time = 1;
Convergence_curve=[];
Rime_rates=zeros(1,N);
newRime_rates=zeros(1,N);
W = 5;   % Soft-rime 参数

% ---- 初评�?----
for i=1:N
    Rime_rates(1,i)=fobj(Rimepop(i,:));
    FEs=FEs+1;
    if Rime_rates(1,i)<Best_rime_rate
        Best_rime_rate=Rime_rates(1,i);
        Best_rime=Rimepop(i,:);
    end
end

% ---------------- main loop ----------------
while FEs < MaxFEs
    % �?RIME 参数
    RimeFactor = (rand-0.5)*2*cos((pi*FEs/(MaxFEs/10)))*(1-round(FEs*W/MaxFEs)/W); % Eq.(3)(4)(5)
    E = sqrt(FEs/MaxFEs);     % Eq.(6)
    newRimepop = Rimepop;
    meanRimepop = mean(Rimepop,1);
    SAGE_epochAttempts=zeros(1,3);
    SAGE_epochSuccess=zeros(1,3);
    SAGE_epochSuccessDelta=cell(1,3);
    SAGE_epochSuccessF=cell(1,3);
    SAGE_epochSuccessCR=cell(1,3);

    % Hard-rime 概率向量
    if exist('normr','file') || exist('normr','builtin')
        normalized_rime_rates = normr(Rime_rates);
        normalized_rime_rates = max(0,min(1,normalized_rime_rates));
    else
        rr = Rime_rates; rmin=min(rr); rmax=max(rr);
        normalized_rime_rates = (rr - rmin) ./ max(eps,(rmax-rmin));
    end

    % 进度（决定三段式门控）
    prog = FEs/MaxFEs;

    % 排名（供 pbest 选择，中/后期用）
    [~,ord]=sort(Rime_rates,'ascend');

    % ---------- Stage-1: Diversity-gated candidates ----------
    rangeVec = max(Ub - Lb, eps);
    popStd = std(Rimepop,0,1);
    diversity = mean(popStd ./ rangeVec);
    divLow = 0.05;
    divHigh = 0.20;

    for i=1:N
        deviation = abs(Rimepop(i,:) - meanRimepop) ./ rangeVec;
        indSpread = mean(deviation);
        exploreFactor = max(0,min(1,1 - indSpread / max(divHigh, eps)));
        exploitFactor = 1 - exploreFactor;

        if diversity < divLow
            r=rand();
            rand_idx=randi(N);
            X_rand=Rimepop(rand_idx,:);
            if r < 0.5
                newRimepop(i,:) = X_rand - rand()*abs(X_rand - 2*rand(1,dim).*Rimepop(i,:));
            else
                newRimepop(i,:) = Best_rime(1,:) - meanRimepop - rand()*((Ub-Lb).*rand(1,dim) + Lb);
            end
        else
            if prog < 0.40
                scale = (0.02*(1-prog) + 0.005) .* (Ub - Lb);
                scale = scale .* (0.5 + 0.5*exploreFactor);
                step  = tan(pi*(rand(1,dim)-0.5)) .* scale;
                newRimepop(i,:) = Rimepop(i,:) + step;
            elseif prog < 0.80
                pFrac = 0.05 + 0.25*exploreFactor;
                topP = max(1, round(pFrac*N));
                pbest_idx = ord(randi(topP));
                pbest = Rimepop(pbest_idx,:);

                r1=i; while r1==i, r1=randi(N); end
                r2=i; while r2==i || r2==r1, r2=randi(N); end

                Fm = min(1.0, max(0.3, 0.4 + 0.6*exploreFactor + 0.1*randn()));
                newRimepop(i,:) = Rimepop(i,:) ...
                                 + Fm*(pbest - Rimepop(i,:)) ...
                                 + Fm*(Rimepop(r1,:) - Rimepop(r2,:));
            else
                softProb = min(1, E*(0.6 + 0.4*exploreFactor));
                hardProbBase = min(1, normalized_rime_rates(i)*(0.6 + 0.4*exploitFactor));
                for j=1:dim
                    if rand() < softProb
                        newRimepop(i,j)=Best_rime(1,j) + RimeFactor*((Ub(j)-Lb(j))*rand + Lb(j));
                    end
                    if rand() < hardProbBase
                        newRimepop(i,j)=Best_rime(1,j);
                    end
                end
            end
        end
    end

    % ---------- Stage-2：评�?+ 贪婪 ----------
    for i=1:N
        % 边界吸收
        xi = newRimepop(i,:);
        xi = min(max(xi, Lb), Ub);

        fi = fobj(xi); FEs=FEs+1;
        if fi < Rime_rates(1,i)
            Rime_rates(1,i) = fi;  Rimepop(i,:) = xi;
            if fi < Best_rime_rate, Best_rime_rate=fi; Best_rime=xi; end
        end

        S(i,:)=[1:i-1,i+1:N];

        % ---------- Stage-3：CMS（三候选差分，自适应参数�?----------
        currentFitness=Rime_rates(1,i);
        numSAGECandidates=3;
        candPositions=zeros(numSAGECandidates,dim);
        candFitness=inf(1,numSAGECandidates);

        for attempt=1:numSAGECandidates
            r=rand();
            cumW=cumsum(SAGE_weights);
            s=find(cumW>=r,1,'first');
            if isempty(s)
                s=3;
            end

            Fbase=SAGE_Fmem(1,s);
            CRbase=SAGE_CRmem(1,s);
            trialF=Fbase+0.1*tan(pi*(rand()-0.5));
            while trialF<=0
                trialF=Fbase+0.1*tan(pi*(rand()-0.5));
            end
            trialF=min(trialF,1.5);
            trialCR=CRbase+0.1*randn();
            trialCR=min(max(trialCR,0),1);

            trial=Rimepop(i,:);
            switch s
                case 1
                    idx=randperm(N-1,3); jrand=randi(dim);
                    for j=1:dim
                        if rand()<trialCR || j==jrand
                            trial(j)=Rimepop(S(i,idx(1)),j)+trialF*(Rimepop(S(i,idx(2)),j)-Rimepop(S(i,idx(3)),j));
                        end
                    end
                case 2
                    idx=randperm(N-1,5); jrand=randi(dim);
                    for j=1:dim
                        if rand()<trialCR || j==jrand
                            trial(j)=Rimepop(S(i,idx(1)),j)+trialF*(Rimepop(S(i,idx(2)),j)-Rimepop(S(i,idx(3)),j))...
                                                   +trialF*(Rimepop(S(i,idx(4)),j)-Rimepop(S(i,idx(5)),j));
                        end
                    end
                case 3
                    idx=randperm(N-1,3); jrand=randi(dim);
                    for j=1:dim
                        if rand()<trialCR || j==jrand
                            trial(j)=Rimepop(i,j)+rand()*(Rimepop(S(i,idx(1)),j)-Rimepop(i,j))...
                                                  +trialF*(Rimepop(S(i,idx(2)),j)-Rimepop(S(i,idx(3)),j));
                        end
                    end
            end

            Tp=trial>ub; Tm=trial<lb;
            trial=(trial.*(~(Tp+Tm)))+ub.*Tp+lb.*Tm;
            fTrial=fobj(trial); FEs=FEs+1;

            candPositions(attempt,:)=trial;
            candFitness(1,attempt)=fTrial;

            SAGE_epochAttempts(1,s)=SAGE_epochAttempts(1,s)+1;
            if fTrial<currentFitness
                SAGE_epochSuccess(1,s)=SAGE_epochSuccess(1,s)+1;
                SAGE_epochSuccessDelta{s}=[SAGE_epochSuccessDelta{s}, currentFitness-fTrial];
                SAGE_epochSuccessF{s}=[SAGE_epochSuccessF{s}, trialF];
                SAGE_epochSuccessCR{s}=[SAGE_epochSuccessCR{s}, trialCR];
            end
        end

        [VFitness,bestIdx]=min(candFitness);
        VPosition=candPositions(bestIdx,:);
        if VFitness<Rime_rates(1,i)
            Rimepop(i,:)=VPosition;  Rime_rates(1,i)=VFitness;
            if VFitness<Best_rime_rate, Best_rime=VPosition; Best_rime_rate=VFitness; end
        end
    end

    % Update SAGE memories and strategy weights
    for s=1:3
        if ~isempty(SAGE_epochSuccessDelta{s})
            delta=SAGE_epochSuccessDelta{s};
            sumDelta=sum(delta);
            if sumDelta>0
                weights=delta./sumDelta;
                Fvals=SAGE_epochSuccessF{s};
                CRvals=SAGE_epochSuccessCR{s};

                denom=sum(weights.*Fvals);
                if denom>0
                    lehmerF=sum(weights.*(Fvals.^2))/denom;
                    SAGE_Fmem(1,s)=(1-SAGE_lr)*SAGE_Fmem(1,s)+SAGE_lr*lehmerF;
                end

                meanCR=sum(weights.*CRvals);
                SAGE_CRmem(1,s)=(1-SAGE_lr)*SAGE_CRmem(1,s)+SAGE_lr*meanCR;
            end
        end

        SAGE_totalAttempts(1,s)=SAGE_totalAttempts(1,s)+SAGE_epochAttempts(1,s);
        SAGE_totalSuccess(1,s)=SAGE_totalSuccess(1,s)+SAGE_epochSuccess(1,s);

        SAGE_Fmem(1,s)=min(max(SAGE_Fmem(1,s),0.1),1.5);
        SAGE_CRmem(1,s)=min(max(SAGE_CRmem(1,s),0),1);
    end

    successRate=SAGE_totalSuccess./max(SAGE_totalAttempts,eps);
    centered=successRate-mean(successRate);
    expInput=SAGE_beta*(centered-max(centered));
    expw=exp(expInput);
    sumExp=sum(expw);
    if sumExp>0 && isfinite(sumExp)
        SAGE_weights=expw./sumExp;
    else
        SAGE_weights=ones(1,3)/3;
    end

    Convergence_curve(Time)=Best_rime_rate;
    Time=Time+1;
end
end

