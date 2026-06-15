% function [ X,F ] = SM( Xg,Xb,Xs, fobj )
function [ X,F,FES] = SM( Xg,Xb,Xs, fobj ,FEs )
%单纯形算法，Xg种群最优解，Xb种群第二优解，Xs需要替代的解,fobj适应度函数，X单纯形优化后的解，F最优解的适应度值。
% 2021-12-8
alpha=1;
beta=0.5;
gamma=2;
%% 反射
Xc=(Xg+Xb)/2;
%% 扩展
Xr=Xc+alpha*(Xc-Xs);
if fobj(Xr)<fobj(Xg)
    Xe=Xc+gamma*(Xr-Xc);
    if fobj(Xe)<fobj(Xg)
        Xs=Xe;
    else 
        Xs=Xr;
    end
end
% FEs = FEs + 3;
%% 压缩
if fobj(Xr)>fobj(Xs)
    Xt=Xc+beta*(Xs-Xc);
    if fobj(Xt)<fobj(Xs)
        Xs=Xt;
    else
        Xs=Xr;
    end
end
% FEs = FEs + 2;
%% 收缩
if fobj(Xr)>fobj(Xg)&&fobj(Xr)<fobj(Xs)
    Xw=Xc-beta*(Xs-Xc);
    if fobj(Xw)<fobj(Xs)
        Xs=Xw;
    else
        Xs=Xr;
    end
end
% FEs = FEs + 2;
X=Xs;
F=fobj(X);
% FEs = FEs + 1;
FEs = FEs + 8;
FES = FEs;
end

