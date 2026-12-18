function fj_validation_run(c)
temp=fullfile(c.cache,'validation');m=fj_local_maps(c);
q=load(fullfile(c.record,'pilot','local','pilot','counts.mat'),'block');
Q=q.block.D;assert(isequal(size(Q),[4207 3 10 6]))
for label=["T","R","W","N"]
    d=fj_cases(c,label+"_D");
    j=repmat(1:6,1,ceil(d.nr/6));j=j(1:d.nr);
    v=7:8;if label=="T",v=1:10;end
    block=struct('variant',v,'w',d.w,'jobs',d.jobs,'D',Q(:,:,v,j),'tag',label);
    b.(label)=block;
end
c.draws=39;c.batch_size=10;
fj_local_summary(c,b,m.J,fullfile(temp,'routing'),false)
d=readmatrix(fullfile(temp,'routing','resolution.csv'),'NumHeaderLines',1);
assert(size(d,1)==15*3*2*3*2*2 && all(isfinite(d),'all'))
fprintf('Local summary routing verified on replicated short histories.\n')
end
