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
