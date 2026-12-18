function fj_radius_test(c)
a=[.1;.3;.1;.5];z=[1;1;2;2];u=[.1;.1;.8];
b=.56390433668619244;
tests={{[-2 3],[.9;.1],[1;1],.3},{[1 1],[.8;.2],[1;2],0},...
    {[-1 -1],[.9;.1],[1;1],Inf},{[.7 -.3 -.3;-.4 .6 -.4],u,ones(3,1),.5},...
    {[.4 -.6 -.6;-.6 .4 -.6],u,ones(3,1),Inf},...
    {[.75 -.25 -.25 -.25;-.5 -.5 .5 -.5],a,z,.55},...
    {[.5 -.5 -.5 -.5],a,z,Inf},...
    {zeros(2,4),a,z,0},{[0 -1],[.1;.9],[1;1],.9},...
    {[.5 -.5;-.5 .5],[.2;.8],[1;1],.3},...
    {[.5 -.5;-.5 .5],[.2;.8],[1;2],Inf},...
    {[-1 b b-eps(b)],[.95;.025;.025],ones(3,1),(.95-.05*b)/(1+b)}};
results=[];
for i=1:length(tests)
    v=tests{i};R=fj_radius(v{1:3});results=[results;i R.status R.lower R.upper v{4}];
    if isfinite(v{4})
        assert(R.status==1 && max(abs([R.lower R.upper]-v{4}))<1e-8)
    else,assert(R.status==-1 && isinf(R.upper) && isinf(R.lower));end
end
for b=[.2825910967364983 (1:991)/997]
    u=[.95;.025;.025];P=[-1 b b-eps(b)];d=(.95-.05*b)/(1+b);
    R=fj_radius(P,u,ones(3,1));
    assert(R.status==1 && max(abs([R.lower R.upper]-d))<2e-12)
    assert(abs(P*R.p)<2e-12 && abs(.5*sum(abs(R.p-u))-d)<2e-12)
end
fprintf('Nearly tied destinations, 992 fractional transfers passed.\n')
u0=rng;finish=onCleanup(@()rng(u0));rng(98747,'twister');gap=[];
for k=1:60
    n=12;w=rand(n,1);w=w/sum(w);g=ceil((1:n)'/4);
    M=randn(1+mod(k,9),n);R=fj_radius(M,w,g);
    assert(R.status~=0)
    if R.status==1,gap=[gap;R.upper-R.lower];end
    if R.status==-1,assert(R.maxmix<0);end
end
fprintf('Nearest exposure, %d analytic cases. 60 random LPs. Largest dual gap %.3g.\n',numel(tests),max(abs(gap)))
fj_csv(fullfile(c.record,'analytic'),'exposure_cases',results,'test status lower upper expected')
end
