% function [FoodFitness,FoodPosition,Convergence_curve]=SSA(N,Max_iter,lb,ub,dim,fobj)
function [FoodPosition,Convergence_curve]=SDSSA(N,MaxFEs,lb1,ub1,dim,fobj)
%单纯性：alpha=4;beta = 3;(迭代前1/3)
%扩散机制(迭代后1/3)
alpha=4;
beta = 3;
gama=2;
ub=ones(dim,1).*ub1';
lb=ones(dim,1).*lb1';


Convergence_curve = [];
FEs=0;
%Initialize the positions of salps
SalpPositions=initialization(N,dim,ub,lb);


FoodPosition=zeros(1,dim);
FoodFitness=inf;
FoodPosition1=zeros(1,dim);
FoodFitness1=inf;

%calculate the fitness of initial salps

for i=1:size(SalpPositions,1)
    SalpFitness(1,i)=fobj(SalpPositions(i,:));
    FEs=FEs+1;
end

[sorted_salps_fitness,sorted_indexes]=sort(SalpFitness);%樽海鞘算法需要适应度最强的个体当领导者，所以需要排序；

for newindex=1:N
    Sorted_salps(newindex,:)=SalpPositions(sorted_indexes(newindex),:);
end

FoodPosition=Sorted_salps(1,:);
FoodFitness=sorted_salps_fitness(1);
FoodPosition1=Sorted_salps(2,:);
FoodFitness1=sorted_salps_fitness(2);

%Main loop
l=2; % start from the second iteration since the first iteration was dedicated to calculating the fitness of salps
while FEs<MaxFEs+2
    w = tanh(alpha*(1-(FEs/MaxFEs)));
    c1 = 2*exp(-(4*FEs/MaxFEs)^2); % Eq. (3.2) in the paper
%源代码中对每个搜索代理的更新：    
    for i=1:size(SalpPositions,1)
        
        SalpPositions= SalpPositions';
        
        if i<=N/2
            for j=1:1:dim
                c2=rand();
                c3=rand();
                %%%%%%%%%%%%% % Eq. (3.1) in the paper %%%%%%%%%%%%%%
                if c3<0.5 
                    SalpPositions(j,i)=FoodPosition(j)+c1*((ub(j)-lb(j))*c2+lb(j));
                else
                    SalpPositions(j,i)=FoodPosition(j)-c1*((ub(j)-lb(j))*c2+lb(j));
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            end
            %% NMS
            if(rand<w&&(FEs<MaxFEs/beta))
                [SalpPositions(i,:),SalpFitness(1,i),FEs] = SM(FoodPosition,FoodPosition1,SalpPositions(i,:),fobj,FEs);
            end
        elseif i>N/2 && i<N+1
            point1=SalpPositions(:,i-1);
            point2=SalpPositions(:,i);
            
            SalpPositions(:,i)=(point2+point1)/2; % % Eq. (3.4) in the paper
            %% NMS
            if(rand<w&&(FEs<MaxFEs/beta))
                [SalpPositions(i,:),SalpFitness(1,i),FEs] = SM(FoodPosition,FoodPosition1,SalpPositions(i,:),fobj,FEs);
            end
        end
        
        SalpPositions= SalpPositions';
    end
    
        lb1=lb1';ub1=ub1';
    for i=1:size(SalpPositions,1)
        
        Tp=SalpPositions(i,:)>ub1';Tm=SalpPositions(i,:)<lb1';SalpPositions(i,:)=(SalpPositions(i,:).*(~(Tp+Tm)))+ub1'.*Tp+lb1'.*Tm;
        
        SalpFitness(1,i)=fobj(SalpPositions(i,:));
            FEs=FEs+1;
        if SalpFitness(1,i)<FoodFitness
            FoodPosition1=FoodPosition;
            FoodFitness1=FoodFitness;
            FoodPosition=SalpPositions(i,:);
            FoodFitness=SalpFitness(1,i);
        elseif SalpFitness(1,i)<FoodFitness1
            FoodPosition1=SalpPositions(i,:);
            FoodFitness1=SalpFitness(1,i);
        end
    end

if FEs>((MaxFEs*gama)/beta)
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Diffusion %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Starting Optimizer========================================================
    New_Point = [];%creating new point
    FitVector = [];%creating vector of fitness functions
    %diffusion process occurs for all points in the group
    for i = 1 : size(SalpPositions,1)
        %creating new points based on diffusion process
        [NP, fit] = Diffusion_Process(SalpPositions(i,:),FEs,FoodPosition,ub1,lb1,dim,fobj);
        New_Point = [New_Point;NP];
        FitVector = [FitVector,fit];
    end
    %======================================================================
    
    %updating best point obtained by diffusion process
    BestFit = min(FitVector);
    BestPoint = New_Point(find(FitVector == BestFit),:);   
    fit = FitVector';
    [sortVal, sortIndex] =sort(fit);
    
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
        Flag4ub=P(i,:)>ub1;
        Flag4lb=P(i,:)<lb1;
        P(i,:)=(P(i,:).*(~(Flag4ub+Flag4lb)))+ub1.*Flag4ub+lb1.*Flag4lb;
        if FEs<=MaxFEs
            Fit_FirstProcess(1,i) = fobj(P(i,:));
            FEs = FEs+1;
%              [Fit_FirstProcess(1,i),FEs,P(i,:)] =sigle_evaluation(P(i,:),dim,thdim,fname,Pxy,FEs);
        else
            break;
        end
    end
    
    for i=1:N
        if Fit_FirstProcess(i)<FitVector(i)
            New_Point(i,:)=P(i,:);
            fit(i)=Fit_FirstProcess(i);
        end
        
        if fit(i)<SalpFitness(i)
            SalpPositions(i,:)=New_Point(i,:);
            SalpFitness(i)=fit(i);
        end
    end
     [fitn,ff]=min(SalpFitness);
%     [SortedFit,SortedIndex] = sort(fit, 'descend');
%    New_Point =  New_Point(SortedIndex,:);
%    BestPoint =  New_Point(1,:);%first point is the best
%     ff=SortedFit(1);
    if fitn < FoodFitness
%         pbest = New_Point(1,:);
        FoodPosition=SalpPositions(ff,:); 
        FoodFitness = fitn;
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Diffusion %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end
    
    %% 
    Convergence_curve(l-1)=FoodFitness;
    l = l + 1;
end
end

 
%% 初始化
function Positions=initialization(SearchAgents_no,dim,ub,lb)

Boundary_no= size(ub,1); % numnber of boundaries

% If the boundaries of all variables are equal and user enter a signle
% number for both ub and lb
if Boundary_no==1
    Positions=rand(SearchAgents_no,dim).*(ub-lb)+lb;
end

% If each variable has a different lb and ub
if Boundary_no>1
    for i=1:dim
        ub_i=ub(i);
        lb_i=lb(i);
        Positions(:,i)=rand(SearchAgents_no,1).*(ub_i-lb_i)+lb_i;
    end
end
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


function [createPoint, fitness] = Diffusion_Process(Point,FEs,BestPoint,ub,lb,dim,fobj)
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
        fitness(1,i) = fobj(New_Point(i,:));
        FEs = FEs + 1;
%              [fitness(1,i),FEs,New_Point(i,:)] =sigle_evaluation(New_Point(i,:),dim,thdim,fname,Pxy,FEs);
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

    [fit_value,fit_index] = sort(fitness);
    fitness = fit_value(1);
    New_Point = New_Point(fit_index,:);
    createPoint = New_Point(1,:);
    %======================================================================
end





