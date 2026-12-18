function fj_boot_test(c)
d=fj_cases(c,'T_D');W=fj_draws(d,201,c.bootstrap_seed);
Z=fj_draws(d,201,c.bootstrap_seed);assert(isequal(W,Z))
assert(max(abs(sum(W,1)-52560))<1e-8)
for j=1:11
    ix=d.jobs.group==j;assert(sum(ix)==3 && all(abs(sum(W(ix,:),1)-sum(d.w(ix)))<1e-8))
    q=W(ix,:)./d.w(ix);assert(max(abs(q-round(q)),[],'all')<1e-12)
end
A=ones(128,10,33);A(2,:,:)=3;A(66,:,:)=2;A(65,:,:)=1.5;B=A;B(65,:,:)=4;
F=fj_boot(c,d,d,A,B,fullfile(c.record,'bootstrap'),201);v=F.annual;
assert(all(v(:,2)==2 & v(:,3)==65) && all(abs(v(:,10)-.5)<1e-12) && all(abs(v(:,11)-1/3)<1e-12))
assert(all(abs(v(:,12)-1/6)<1e-12))
fprintf('Paired draws, every stratum and the loss decomposition passed.\n')
end
