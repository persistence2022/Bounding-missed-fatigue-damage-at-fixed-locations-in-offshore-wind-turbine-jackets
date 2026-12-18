function y=fj_eval(E,x)
if numel(E.x)==1,y=zeros(size(x));return,end
y=interp1(E.x,E.y,min(x,E.x(end)),'linear');
end
