function [P,fes] = DEfunc(X,dim,fobj,lb,ub,fes)
% fes = 0;
%%%%***DE中的参数，按照该作者的设置***%%%
beta_min=0.2; % 缩放因子下界 Lower Bound of Scaling Factor
beta_max=0.8; % 缩放因子上界 Upper Bound of Scaling Factor
pCR=0.1; %  交叉概率 Crossover Probability
VarSize=[1,dim];
%%%%***DE中的参数，按照该作者的设置***%%%
%%*****Muation-Crossover****%%%
     for i=1:1:size(X,1) % 遍历每个个体
        x=X(i,:); % 提取个体位置
  
        % 随机选择三个个体以备变异使用
        A=randperm(size(X,1)); % 个体顺序重新随机排列
        A(A==i)=[]; % 当前个体所排位置腾空（产生变异中间体时当前个体不参与）
        a=A(1);
        b=A(2);
        c=A(3);
        % 变异操作 Mutation
        beta=unifrnd(beta_min,beta_max,VarSize); % 随机产生缩放因子
        y=X(a)+beta.*(X(b)-X(c)); % 产生中间体
        % 防止中间体越界
        y=max(y,lb);
		y=min(y,ub);
        % 交叉操作 Crossover
        z=zeros(size(x)); % 初始化一个新个体
        j0=randi([1,numel(x)]); % 产生一个伪随机数，即选取待交换维度编号？？？
      
        for j=1:numel(x) % 遍历每个维度
            if j==j0 || rand<=pCR % 如果当前维度是待交换维度或者随机概率小于交叉概率
                z(j)=y(j); % 新个体当前维度值等于中间体对应维度值
            else
                z(j)=x(j); % 新个体当前维度值等于当前个体对应维度值
            end
        end
       
        NewSol.Position=z; % 交叉操作之后得到新个体
        NewSol.Cost=fobj(NewSol.Position); % 新个体目标函数值
        fes = fes + 2;
		if NewSol.Cost<fobj(X(i,:)) % 如果新个体优于当前个体
           X(i,:)=NewSol.Position; % 更新当前个体
        end
     end   
    P = X;
%     pbest = min(fobj(P));
   %%*****Muation-Crossover****%%%