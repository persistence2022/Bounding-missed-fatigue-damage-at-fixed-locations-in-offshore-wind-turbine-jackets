function B=fj_bank(S)
B=cell(size(S));
for i=1:numel(S)
    s=S{i};
    if isempty(s),B{i}=[];continue,end
    assert(all(s>0,'all'))
    [x,l]=sort(s(:,1).^2);v=s(l,2).*s(l,1).^3;
    k=[find(diff(x)>0);length(x)];
    a=cumsum(v.*x);b=flipud(cumsum(flipud(v)));
    B{i}=struct('z',x(k),'edges',[0;x(k);Inf],'v',[0;a(k)],...
        'u',[b(1);b(k(1:end-1)+1);0],'m3',b(1),'m5',a(end));
end
end
