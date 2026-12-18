function u=fj_turns(x)
assert(iscolumn(x)&&~isempty(x))
if numel(x)==2,u=x([1 1 2]);return,end
if numel(x)<=3,u=x;return,end
a=x(2:end-1);u=x([true; ~((a>x(1:end-2)&a<x(3:end))|(a<x(1:end-2)&a>x(3:end))); true]);
if numel(u)==2,u=x([1 2 end]);end
end
