function a=fj_value(cuts,z)
if isempty(cuts),a=zeros(size(z));return,end
x=cuts(:,1);v=cuts(:,2);
if isscalar(x)
    a=min(v,z*(v/x));return
end
a=interp1([0;x],[0;v],min(z,x(end)),'linear');
end
