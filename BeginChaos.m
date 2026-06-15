%% 混沌初始化  并和原始种群作对比 取好的n个个体
%modified by chl 20190209
function [P,FES] = BeginChaos(X,N,fobj,FES)

x = rand();
while(~(x~= 0.25 && x~= 0.5 && x~=0.75))
    x = rand();
end
ch(1) = x;
for ant=1:(N-1)
    ch(ant+1)=4*ch(ant)*(1-ch(ant));
    PCh = ch(ant)*X; 
    PHe = [X;PCh];
    count=size(PHe,1);
    FitnessHe1=[];
    for i=1:count
        FES = FES+1;
        PHeLin=fobj(PHe(i,:));
        FitnessHe1 = [FitnessHe1 PHeLin];
    end
%     FitnessHe1=calculateFitness(ObjValHe1);
    [FitnessHe2,index] = sort(FitnessHe1);
    X = PHe(index,:);
    X = X(1:N,:);
end
P = X;
end