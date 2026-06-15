function X = QI(Positions,fobj,Leader_score,Leader_pos,dim,M)
    r1 = randi([1,M]);
    r2 = randi([1,M]);
    y=Positions(r1,:);
    z=Positions(r2,:);
    fy=fobj(y);
    fz=fobj(z);
    x=Leader_pos;
    fx=Leader_score;
    for i=1:dim
        X(i)=((y(i)^2-z(i)^2)*fx+(z(i)^2-x(i)^2)*fy+(x(i)^2-y(i)^2)*fz)/((y(i)-z(i))*fx+(z(i)-x(i))*fy+(x(i)-y(i))*fz);
    end
    X=0.5.*X;
end