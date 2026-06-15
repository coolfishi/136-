% function [FoodFitness,FoodPosition,Convergence_curve]=SSA(N,Max_iter,lb,ub,dim,fobj)
function [FoodPosition,Convergence_curve]=ISLSSA(N,MaxFEs,lb1,ub1,dim,fobj)
%Iterative映射
%LEO:newNopar=0.9
%单纯性：alpha=4;
alpha=4;
beta = 4;

ub=ones(dim,1).*ub1';
lb=ones(dim,1).*lb1';


Convergence_curve = [];
FEs=0;
%Initialize the positions of salps
SalpPositions=initialization(N,dim,ub1,lb1);
newNopar=0.9;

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
FoodPosition1=zeros(1,dim);
FoodFitness1=inf;

%Main loop
l=2; % start from the second iteration since the first iteration was dedicated to calculating the fitness of salps
while FEs<MaxFEs+2
    w = tanh(alpha*(1-(FEs/MaxFEs)));
    c1 = 2*exp(-(4*FEs/MaxFEs)^2); % Eq. (3.2) in the paper
    
 
    for i=1:size(SalpPositions,1)
        
%         SalpPositions= SalpPositions';
        
        if i<=N/2
            for j=1:1:dim
                c2=rand();
                c3=rand();
                nn = size(ub1,2);
                %%%%%%%%%%%%% % Eq. (3.1) in the paper %%%%%%%%%%%%%%
                if c3<0.5 
                    if(nn == 1)
                        SalpPositions(i,j)=FoodPosition(j)+c1*((ub1-lb1)*c2+lb1);
                    else
                        SalpPositions(i,j)=FoodPosition(j)+c1*((ub1(j)-lb1(j))*c2+lb1(j));
                    end
                else
                    if(nn == 1)
                        SalpPositions(i,j)=FoodPosition(j)-c1*((ub1-lb1)*c2+lb1);
                    else
                        SalpPositions(i,j)=FoodPosition(j)-c1*((ub1(j)-lb1(j))*c2+lb1(j));
                    end
%                     SalpPositions(i,j)=FoodPosition(j)-c1*((ub(j)-lb(j))*c2+lb(j));
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            end
            %% NMS
            if(rand<w&&(FEs<MaxFEs/beta))
                [SalpPositions(i,:),SalpFitness(1,i),FEs] = SM(FoodPosition,FoodPosition1,SalpPositions(i,:),fobj,FEs);
            end
        elseif i>N/2 && i<N+1
            point1=SalpPositions(i-1,:);
            point2=SalpPositions(i,:);
            
            SalpPositions(i,:)=(point2+point1)/2; % % Eq. (3.4) in the paper
        end
        %% NMS
            if(rand<w&&(FEs<MaxFEs/beta))
                [SalpPositions(i,:),SalpFitness(1,i),FEs] = SM(FoodPosition,FoodPosition1,SalpPositions(i,:),fobj,FEs);
            end
%         SalpPositions= SalpPositions';
    end
    
    
    
%         lb1=lb1';ub1=ub1';
    for i=1:size(SalpPositions,1)
        
        Tp=SalpPositions(i,:)>ub1;Tm=SalpPositions(i,:)<lb1;SalpPositions(i,:)=(SalpPositions(i,:).*(~(Tp+Tm)))+ub1.*Tp+lb1.*Tm;
        
        SalpFitness(1,i)=fobj(SalpPositions(i,:));
            FEs=FEs+1;
        if SalpFitness(1,i)<FoodFitness
            FoodPosition=SalpPositions(i,:);
            FoodFitness=SalpFitness(1,i);
            
        end
    end
%     lb1=lb1';ub1=ub1';

    Convergence_curve(l-1)=FoodFitness;
    l = l + 1;
    
    %---------- LEO ------------    
	 	SalpFitness=SalpFitness';
		solutionsX=SalpPositions ;  
		solutionsY=SalpFitness;		
		
		% LEO creates solutions
		[newSolutions, orderY]=LEO(solutionsX,solutionsY,ceil(length(solutionsY)*newNopar),FEs,MaxFEs,lb,ub); 
		   
				 
		for noN=1: size(newSolutions,1) 
			whichOne=orderY(noN) ;	
			whichOneX=newSolutions(noN,:);			
							
			SalpPositions(whichOne,:)=whichOneX;  	 % LEO replaces worst solutions	 			
			
			Flag4ub=SalpPositions(whichOne,:)>ub1;     % boundary checking
			Flag4lb=SalpPositions(whichOne,:)<lb1;  
			SalpPositions(whichOne,:)=(SalpPositions(whichOne,:).*(~(Flag4ub+Flag4lb)))+ub1.*Flag4ub+lb1.*Flag4lb;
			 
		end	 
	 SalpFitness=SalpFitness';
	 %---------- LEO ------------  
    
end
end



%Iterative映射：
function Positions=initialization(SearchAgents_no,dim,ub,lb)

Boundary_no= size(ub,2); % numnber of boundaries
pi=3.1415926;

% If the boundaries of all variables are equal and user enter a signle
% number for both ub and lb
if Boundary_no==1
    Positions(1,:)=rand(1,dim).*(ub-lb)+lb;
    for i=2:SearchAgents_no
        for j=1:dim
                b=rand();
                Positions(i,j)=sin(b*pi/Positions(i-1,j));
        end
    end
end

% If each variable has a different lb and ub
if Boundary_no>1
    for j=1:SearchAgents_no
       if j==1
           for i=1:dim
                ub_i=ub(i);
                lb_i=lb(i);
                Positions(1,i)=rand().*(ub_i-lb_i)+lb_i;
           end
       else
           for i=1:dim
                b=rand();
                Positions(j,i)=sin(b*pi/Positions(j-1,i));
           end
       end
    end
end
    
end



