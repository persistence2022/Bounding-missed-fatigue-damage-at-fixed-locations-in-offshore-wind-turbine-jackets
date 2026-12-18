function fj_gain_margin_test(c)
A={[1,10],[1,1]};B={[1,1],[1,4]};w=[1;1];m=[1 1 0 0;1 0 1 0];
k=3^(1/3);rho=(k-1)/(k+1);
T=fj_gain_margin(A,B,w,3,0,m);
assert(all(T.trials(:,1)==[1;-1;-1;-1]) && abs(T.trials(1,3)-rho)<1e-9)
K=10^1.825;u=.6*K;v=1.6*K;
count=3*v^3*(K^2)/(5*1.07^2*u^5);
S=fj_gain_margin({[u count]},{[v 1]},1,1,0,true);
assert(S.trials(10)==1 && S.trials(1)==1)
q=fj_gain_margin({[u count;v 8]},{[v 9]},1,1,.005,true);
assert(q.trials(10)==1)
R=fj_gain_margin({[u count;v 10]},{[v 11]},1,1,.03,true);
if R.trials(1)<0,assert(abs(R.gain-1.07*sqrt(.67))<1e-6);end
L=fj_gain_margin({[u count],[v 10]},{[v 1],[v 1]},[1 1],1,0,logical([1;0]));
assert(L.trials(1)==-1 && abs(L.gain(1)-1.07)<1e-10)
st=rng;back=onCleanup(@()rng(st));rng(24459,'twister')
out=[];Z=linspace(.8,1.2,2001);
for j=1:60
    a=[25+100*rand(13,1) randi(8,13,1)/2];b=[25+100*rand(12,1) randi(8,12,1)/2];
    E=1+mod(j,2);H=fj_gain_margin({a,[140 1e3]},{b,[80 .5]},[2;1],E,.01,[true;false]);
    p=[12.48 12.18];cost=@(x,v)x(:,2)'*min((x(:,1)*v).^5/10^16.13,(x(:,1)*v).^3/10^p(E));
    q=.99*cost(b,Z)-cost(a,Z);ref=.99*cost(b,H.gain(1))-cost(a,H.gain(1));
    delta=(ref-max(q))/max(abs(q));assert(delta>-1e-9)
    out=[out;j H.gain(1) ref max(q) delta H.trials(9:10)];
end
fj_csv(fullfile(c.record,'analytic'),'scale_margins',out,'trial optimum objective grid_best difference breakpoints stationary')
fprintf('Scale margin. Cubic root %.10f, interior optimum %.8g and 60 direct grid checks.\n',rho,L.gain(1))
end
