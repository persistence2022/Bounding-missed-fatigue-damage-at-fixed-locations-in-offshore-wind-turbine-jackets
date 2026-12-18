function T=fj_module(dest)
if ~isfolder(dest),mkdir(dest);end
old=rng;reset=onCleanup(@()rng(old));rng(20261214,'twister')
fprintf('Testing rainflow, plateaux, exact laws, LPs and upper bounds.\n')
X={[0;4;0],[4;0;4],[0;0;1;2;2;3],[2;2;2;2],[-1;-1;0;-1;-1;1;1]};
for i=1:numel(X)
    [q,s]=fj_range(X{i});assert(abs(q(8)-sum(abs(diff(X{i}))))<1e-11)
    y=fj_law(s,[0 Inf]);assert(max(abs(y-q(1:2)))<1e-11)
    a=fj_law(s,10.^(16.13-[12.48 12.18]))/10^16.13;
    assert(max(abs(a-q(3:4)))<1e-19)
end
T=zeros(9,15);m=0;
for test=1:3
    X={randn(77,3,4),randn(97,3,4),randn(113,3,4)};
    if test==2
        for i=1:3,X{i}=round(2*X{i});X{i}(:,:,4)=X{i}(:,:,1);end
    elseif test==3
        for i=1:3,X{i}(:,1,:)=0;X{i}(:,:,4)=0;end
    end
    [Q,~,S]=fj_exhaust(X,32);
    for method=["single","mixed","shape"]
        m=m+1;P=fj_screen(X,[1 .25 4],32,method);t=fj_verify(P,X,Q,S);
        T(m,:)=[test,m,P.queries,P.full,sum(P.coarse),sum(P.shape),t.power,t.prefix,t.shape,...
            t.knots,t.wrong,max(t.annual_error),t.max_violation,P.time(end)];
        fprintf('Sequence %d, %s, calls %d/%d, errors %d, shape %.9g.\n',test,method,P.queries,P.full,t.wrong,t.shape)
    end
end
writematrix(T,fullfile(dest,'unit_screen.csv'))
end
