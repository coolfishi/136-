
function  [best_score,best_pos,time,Convergence_curve] = LCNMSE(popsize,MaxFES,lb,ub,dim,fobj)
display('LCNMSE');
T = cputime;
FES = 0;
beta=0.1;
fitcount=0;
% t = 0;
best_score = inf;
best_pos = zeros(1,dim);
if numel(lb)==1, lb=lb*ones(1,dim); ub=ub*ones(1,dim); end
X=initialization(popsize,dim,ub,lb);
for i = 1 : popsize
    fitnessX(i) = feval(fobj,X(i,:));
    FES  = FES +1;
    if fitnessX(i) < best_score
        best_score = fitnessX(i);
        best_pos = X(i,:);
    end
    fitnessX_new(i)=fitnessX(i);
    fitcount=fitcount+1;
    Convergence_curve(1,fitcount)=best_score;
end

% ------------------------------------------------------------------------------------------
while FES < MaxFES+1
    fitcount
    %k1=(1-FES*((-1)/MaxFES));
    for i=1:popsize
        offsprings(i,:)=SEA(X,fitnessX_new,4);
    end
    
    offsprings=BoundaryControl(offsprings,lb,ub);
    
    for i = 1:popsize
        fitnessX_new(i) = feval(fobj,offsprings(i,:));
        FES = FES + 1;
        if fitnessX_new(i) < fitnessX(i)
            fitnessX(i)=fitnessX_new(i);
            X(i,:)=offsprings(i,:);
        end
        if fitnessX_new(i) < best_score
            best_score = fitnessX_new(i);
            best_pos = offsprings(i,:);
        end
        fitcount=fitcount+1;
        Convergence_curve(1,fitcount)=best_score;
    end
    
%     t = t + 1;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%Lapulas%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [Leader_pos,Leader_score,gbestfit,FES,count]= Lapulas1(X,best_pos,best_score,lb,ub,dim,FES,beta,fobj);
    best_pos=Leader_pos;
    best_score=Leader_score;    
    Convergence_curve(:,fitcount + 1:fitcount + count) = gbestfit;
    fitcount = fitcount + count;
 
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%NMs%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    options = optimset('MaxFunEvals', floor(MaxFES * 0.1));
    [x, fval, ~, output]  = fminsearchbnd(fobj,best_pos,lb,ub,options);
    if fval < best_score
        best_score = fval;
        best_pos = x;
    end
    FES = FES + output.funcCount;
    Convergence_curve(:,fitcount + 1:fitcount + output.funcCount) = best_score;
    fitcount = fitcount + output.funcCount;
    
end
Convergence_curve=Convergence_curve(:,(fitcount-MaxFES+1):end);
time = cputime - T;
end

function pop=BoundaryControl(pop,low,up)
[popsize,dim]=size(pop);
for i=1:popsize
    for j=1:dim
        k=rand<rand; % you can change boundary-control strategy
        if pop(i,j)<low(j), if k, pop(i,j)=low(j); else pop(i,j)=rand*(up(j)-low(j))+low(j); end, end
        if pop(i,j)>up(j),  if k, pop(i,j)=up(j);  else pop(i,j)=rand*(up(j)-low(j))+low(j); end, end
    end
end
% return
end

function h=SEA(Positions,fitness,typ)
fitness=fitness';
N = size(Positions,1);
type=typ;
dim = size(Positions,2);
[~,index]=sort(fitness);

best_score=fitness(index(1),:);
best_pos=Positions(index(1),:);
worst_score=fitness(index(end),:);
worst_pos=Positions(index(end),:);
F=zeros(1,N);
for j=1:N
    F(index(j))=j/N+0.1*randn;
    if F(index(j))>1
        F(index(j))=1;
    elseif F(index(j))<0
        F(index(j))=j/N;
    end
    if dim>=10
        cc= randperm(5);
        paraDim(j)=5+cc(1);
    else
        paraDim(j)=3;
    end
    
end

for i=1:N
    
    kk=randperm(N);
    
    b=Positions(kk(1),:);
    f=Positions(kk(2),:);
    
    m=Positions(kk(3),:);
    n=Positions(kk(4),:);
    g=Positions(kk(5),:);
    
    t=worst_pos;
    
    a=best_pos;
    %    a=global_sss.position;
    h=Positions(i,:);
    
    pp2=randperm(dim);
    pp4=randperm(paraDim(i));
    %
    mm=pp4(1);
    pp3=sort(pp2(1:mm))  ;
    if worst_score==0
        w=1;
    else
        w=abs(best_score/worst_score)^2;
    end
    if length(pp3)==1
        
        s1= F(i)*HyperSphereTransform_1D(b,f,pp3);
        s2= F(i)*HyperSphereTransform_1D(m,n,pp3);
        s3= F(i)*HyperSphereTransform_1D(h,a,pp3);
        s4= F(i)*HyperSphereTransform_1D(t,a,pp3);
        
    elseif length(pp3)==2
        
        s1=  F(i)*HyperSphereTransform_2D(b,f,pp3);
        s2= F(i)*HyperSphereTransform_2D(m,n,pp3)  ;
        s3= F(i)*HyperSphereTransform_2D(h,a,pp3)  ;
        s4= F(i)*HyperSphereTransform_2D(t,a,pp3);
    else
        
        s1=  F(i)*HyperSphereTransform(b,f,pp3)  ;
        s2= F(i)*HyperSphereTransform(m,n,pp3)  ;
        s3= F(i)*HyperSphereTransform(h,a,pp3)  ;
        s4= F(i)*HyperSphereTransform(t,a,pp3);
    end
    
    switch type
        case 1%HE/current-to-best/1
            h(pp3)=h(pp3) + s3  +s2 ;
        case 2%HE/best/1
            h(pp3)=best_pos(pp3) +   s1  ;
        case 3%HE/best/2
            h(pp3)= best_pos(pp3) +   s1  + s2;
        case 4%HE/rand/1
            
            h(pp3)=g(pp3) +   s1;
        case 5%HE/rand/2
            h(pp3)=g(pp3) + s1  +s2;
            %                  h1(pp3)=g(pp3) +   s2 ;
            %                  h2(pp3)=g(pp3) + s1  ;
            %                  h3(pp3)=h(pp3)+s1;
            %                  h4(pp3)=h(pp3)+s2;
            %                  h5(pp3)= best_pos(pp3)+s1;
            %                  h6(pp3)= best_pos(pp3)+s2;
        case 6 %HE/current/1
            
            h(pp3)=h(pp3) + s1 ;
            
        case 7 %HE/current/2
            h(pp3)=h(pp3) + s1  +s2 ;
    end
    
end

end

function ss=HyperSphereTransform(c,d,pp)
D=length(pp);
A=c(pp)-d(pp);
R=norm(A,2);

O(D-1)=  2*pi*rand ;


for i=1:D-2
    O(i)=  rand*pi  ;
end

% ×ª»»Ö±½Ç×ø±ê
C(1)=R*prod(sin(O));
for i=2:D-1
    C(i)= R*cos(O(i-1)) *prod(sin(O(i:D-1)));
end
C(D)=R*cos(O(D-1));
ss=C;
end

function ss=HyperSphereTransform_1D(c,d,pp)
R=  abs(c(pp)-d(pp));
C = R*cos(2*pi*rand);
ss=C;
end

function ss=HyperSphereTransform_2D(c,d,pp)
A=c(pp)-d(pp);
R=norm(A,2);
o1=2*pi*rand;
C=zeros(1,2);
C(1) =R*sin(o1);
C(2) =R*cos(o1);
ss=C;
end