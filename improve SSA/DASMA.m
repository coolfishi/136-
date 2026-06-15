% ------------------------------------------------------------------------------------------------------------
% 论文:
% Slime Mould Algorithm: A New Method for Stochastic Optimization
% Shimin Li, Huiling Chen, Mingjing Wang, Ali Asghar Heidari, Seyedali Mirjalili
% Future Generation Computer Systems, 
% DOI: https://
% https://www.sciencedirect.com/
% ------------------------------------------------------------------------------------------------------------
%
% 您可在 codeocean.com 在线运行该代码 https://
% 您可在这找到源代码 https://
% ------------------------------------------------------------------------------------------------------------
%
%  作者和编程者: Shimin Li,
%  e-Mail: simonlishimin@foxmail.com
% ------------------------------------------------------------------------------------------------------------
%  作者:
%             Huiling Chen(chenhuiling.jlu@gmail.com)
%             Mingjing Wang(wangmingjing.style@gmail.com)
%             Ali Asghar Heidari(aliasghar68@gmail.com)
%             Seyedali Mirjalili(ali.mirjalili@gmail.com)
% ------------------------------------------------------------------------------------------------------------
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [Fbest,Lbest,FE,MaxFEs,Convergence_curve,iter]=SOFSMA(fname,N,thdim,lb,ub,MaxFEs,Pxy,Iteration)

Fbest=-inf;
dim=thdim/2;
%Initialize the positions of salps
X=random_initialization(N,dim,ub,lb);
if MaxFEs==0
    MaxFEs=size(X,1)*(Iteration-1);
end
MAX=ub;
MIN=lb;
%初始化参数
bestPositions=zeros(1,2*dim);
Destination_fitness=-inf;%对于最大值问题将此改为-inf
% AllFitness = inf*ones(N,1);%记录所有黏菌的适应度值
weight = ones(N,2*dim);%黏菌的适应度值权重
Convergence_curve=[];%收敛曲线
FEs=0;   %当前评估次数
it=1;    %收敛曲线
lb=ones(1,2*dim).*lb; % 下边界 
ub=ones(1,2*dim).*ub; % 上边界
z=0.03; % 参数

% 主循环
while  FEs<MaxFEs || it<=Iteration
    
    %适应度值排序
    for i=1:N
        % 将超出边界的个体拉回搜索空间内
        Flag4ub=X(i,:)>ub;
        Flag4lb=X(i,:)<lb;
        X(i,:)=(X(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
        if FEs<=MaxFEs
             [AllFitness(1,i),FEs,X(i,:)] =sigle_evaluation(X(i,:),dim,thdim,fname,Pxy,FEs);
        else
            break;
        end
    end
    
    [SmellOrder,SmellIndex] = sort(AllFitness,'descend');  %Eq.(2.6)
    worstFitness = SmellOrder(N);
    bestFitness = SmellOrder(1);

    S=bestFitness-worstFitness+eps;  % 加eps以避免分母为0

    %计算每个黏菌的适应度值
    for i=1:N
        for j=1:size(X,2) 
            if i<=(N/2)    %Eq.(2.5)
                weight(SmellIndex(i),j) = 1+rand()*log10((bestFitness-SmellOrder(i))/(S)+1);
            else
                weight(SmellIndex(i),j) = 1-rand()*log10((bestFitness-SmellOrder(i))/(S)+1);
            end
        end
    end
    
    %更新最佳适应度值和最佳位置
    if bestFitness > Destination_fitness
        bestPositions=X(SmellIndex(1),:);
        Destination_fitness = bestFitness;
    end
    
    a = atanh(-(it/Iteration)+1); %Eq.(2.4)
    b = 1-it/Iteration; 
    % 更新每个搜索个体的位置
    for i=1:N
        if rand<z     %Eq.(2.7)
            X(i,:) = (ub-lb)*rand+lb;
        else
            p =tanh(abs(AllFitness(i)-Destination_fitness)); %Eq.(2.2)
            vb = unifrnd(-a,a,1,2*dim);  %Eq.(2.3)
             vc = unifrnd(-b,b,1,2*dim);
            for j=1:size(X,2) 
                r = rand();
                A = randi([1,N]);    % 从种群中随机挑选两个个体
                B = randi([1,N]);
                 if r<p          %Eq.(2.1)
                    X(i,j) = bestPositions(j)+ vb(j)*(weight(i,j)*X(A,j)-X(B,j));
                else
                     X(i,j) = vc(j)*X(i,j);
                end
            end
        end
    end
for i = 1 : size(X,1)
    %         FirstFit(i,:) = feval(S.Function_Name, point(i,:));
        Flag4ub=X(i,:)>ub;
        Flag4lb=X(i,:)<lb;
        X(i,:)=(X(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
        if FEs<=MaxFEs
             [FirstFit(1,i),FEs,X(i,:)] =sigle_evaluation(X(i,:),dim,thdim,fname,Pxy,FEs);
        else
            break;
        end
        if FirstFit(1,i)>=Destination_fitness
            Destination_fitness=FirstFit(1,i);
            bestPositions=X(i,:);
        end
    
end

%Starting Optimizer========================================================
    New_Point = [];%creating new point
    FitVector = [];%creating vector of fitness functions
    %diffusion process occurs for all points in the group
    for i = 1 : size(X,1)
        %creating new points based on diffusion process
        [NP, fit] = Diffusion_Process(X(i,:),FEs,bestPositions,ub,lb,dim,thdim,fname,Pxy);
        New_Point = [New_Point;NP];
        FitVector = [FitVector,fit];
    end
    %======================================================================
    
    %updating best point obtained by diffusion process
    BestFit = max(FitVector);
    BestPoint = New_Point(find(FitVector == BestFit),:);   
    fit = FitVector';
    [sortVal, sortIndex] =sort(fit,'descend');
    
  for i=1:1:N
        Pa(sortIndex(i)) = (N - i + 1) / N;
  end
    
    RandVec1 = randperm(N);
    RandVec2 = randperm(N);

    for i = 1 : N
        
         
        for j = 1 : size(New_Point,2) 
            if rand > Pa(i)
                P(i,j) = New_Point(i,j) -rand*Levy(1) * (New_Point(RandVec1(i),j) - New_Point(RandVec2(i),j));
            else
                 if i==N
                     P(i,j)=Levy(1)*(New_Point(i,j)+New_Point(1,j))/2;
                 else
                     P(i,j)=Levy(1)*(New_Point(i,j)+New_Point((i+1),j))/2;
                 end

            end
        end
    end
    for i=1:N
        % 将超出边界的个体拉回搜索空间内
        Flag4ub=P(i,:)>ub;
        Flag4lb=P(i,:)<lb;
        P(i,:)=(P(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
        if FEs<=MaxFEs
             [Fit_FirstProcess(1,i),FEs,P(i,:)] =sigle_evaluation(P(i,:),dim,thdim,fname,Pxy,FEs);
        else
            break;
        end
    end
    
    for i=1:N
        if Fit_FirstProcess(i)>FitVector(i)
            New_Point(i,:)=P(i,:);
            fit(i)=Fit_FirstProcess(i);
        end
        
        if fit(i)>FirstFit(i)
            X(i,:)=New_Point(i,:);
            FirstFit(i)=fit(i);
        end
    end
     [fitn,ff]=max(FirstFit);
%     [SortedFit,SortedIndex] = sort(fit, 'descend');
%    New_Point =  New_Point(SortedIndex,:);
%    BestPoint =  New_Point(1,:);%first point is the best
%     ff=SortedFit(1);
    if fitn > Destination_fitness
%         pbest = New_Point(1,:);
        bestPositions=X(ff,:); 
        Destination_fitness = fitn;
    end

    Convergence_curve(it)=Destination_fitness;
    if Fbest<Destination_fitness
         FE=FEs;
         iter=it;
    end
    Fbest=Destination_fitness;
    Lbest=bestPositions;
    it=it+1;
end

end

function [createPoint, fitness] = Diffusion_Process(Point,FEs,BestPoint,ub,lb,dim,thdim,fname,Pxy)
    %calculating the maximum diffusion for each point
    New_Point = Point;
    
    %Diffiusing Part*******************************************************
    for i = 1 : 2
        %consider which walks should be selected.
            GeneratePoint= normrnd(BestPoint, (log(FEs)/FEs)*(abs((Point - BestPoint))), [1 size(Point,2)]) + ...
                (randn*BestPoint - randn*Point);

         New_Point = [New_Point;GeneratePoint];
    end
    %check bounds of New Point
    for i=1:size(New_Point,1)
%             fitness = [];
        % 将超出边界的个体拉回搜索空间内
        Flag4ub=New_Point(i,:)>ub;
        Flag4lb=New_Point(i,:)<lb;
        New_Point(i,:)=(New_Point(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
%         if FEs<=MaxFEs
             [fitness(1,i),FEs,New_Point(i,:)] =sigle_evaluation(New_Point(i,:),dim,thdim,fname,Pxy,FEs);
%         else
%             break;
%         end
    end
    %sorting fitness
%     fitness = [];
%     for i = 1 : size(New_Point,1)
% %         fitness = [fitness;feval(S.Function_Name,New_Point(i,:))];
%         fitness = [fitness;fobj(New_Point(i,:))];
%         
% 
%     end

    [fit_value,fit_index] = sort(fitness, 'descend');
    fitness = fit_value(1);
    New_Point = New_Point(fit_index,:);
    createPoint = New_Point(1,:);
    %======================================================================
end

function o=Levy(d)
beta=3/2;
%Eq. (3.10)
sigma=(gamma(1+beta)*sin(pi*beta/2)/(gamma((1+beta)/2)*beta*2^((beta-1)/2)))^(1/beta);
u=randn(1,d)*sigma;
v=randn(1,d);
step=u./abs(v).^(1/beta);

% Eq. (3.9)
o=step;

end
