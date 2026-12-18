function fj_sensor_demo(c)
start=rng;cl=onCleanup(@()rng(start));rng(112017,'twister');
for j=1:3
    if j==1
        t=(0:1200)'*.005;X={[sin(t),.5*sin(8*t)]};
    elseif j==2
        X={randn(997,2),randn(1003,2),randn(1509,2),randn(1607,2)};
        X{3}(:,2)=round(X{3}(:,2)*2)/2;
    else
        t=(0:119999)'/200;
        X={[.0005*sin(15*t)+.0001*randn(size(t)), .00042*cos(13*t)+.0001*randn(size(t))]};
    end
    out=fullfile(c.record,'analytic','sensors',string(j));
    a=fj_sensor_test(X,64,c.margin,out);
    disp(a.meta.audit)
end
end
