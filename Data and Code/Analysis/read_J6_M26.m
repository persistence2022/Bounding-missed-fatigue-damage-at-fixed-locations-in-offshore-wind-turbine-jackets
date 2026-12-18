function [q,cycles,record]=read_J6_M26(study,key,variant,position,M,c)
if nargin<6,c=fj_context();end
study=string(study);key=string(key);
if study=="pilot",c.out=fullfile(c.record,'pilot');end
if nargin<5,M=fj_local_maps(c);end
assert(isscalar(study)&&any(study==["T","R","W","pilot"]))
assert(isscalar(position)&&ismember(position,M.J.position))
if study=="R",full="T";else,full=study;end
out=fullfile(c.out,'local');source=fullfile(c.out,'synchronous',full);
P=readtable(fullfile(source,'hashes.csv'),'TextType','string');name=key;
if ~contains(key,"_F")
    hit=endsWith(P.pair,"_"+key);
    assert(nnz(hit)==1,'Use the series name followed by _Fxx_Ryy when several versions share a record.')
    name=P.pair(hit);
end
match=P.pair==name;assert(nnz(match)==1)
file=fullfile(source,'histories',name+".mat");assert(P.mat(match)==fj_hash(file));
z=load(file,'record');record=z.record;
assert(record.series+"_"+record.record==name)
a=struct('J6',record.cuts_D,'I',record.I,'t',record.t);
[X,t,residual]=fj_local_loads(a,M);
w=load(fullfile(out,full,'counts.mat'),'block');b=w.block;
r=b.jobs.record==record.record&b.jobs.series==record.series;assert(nnz(r)==1)
weights=b.w;
if study=="R"
    require=b.jobs.realization==7;assert(require(r)&&any(variant==[7,8]))
    weights(~require)=0;weights=weights*3;
end
k=find(b.variant==variant);assert(isscalar(k))
kind=M.variants.path(variant);j=M.level(variant);
cols=7:36;if kind=="I",cols=1:6;end
U=X.(kind);A=M.W(position,cols,j);s=U*A';gain=M.J.gain(position);
[cycles,dmg]=fj_time_windows(s,t,record.mask);
cycles=[cycles dmg];rate=sum(dmg,1);
direct=b.D(position,:,k,r);err=max(abs(rate-direct)./max(1e-28,direct));
assert(err<1e-7)
by_record=reshape(b.D(position,:,k,:),3,[])';
each=weights.*by_record;annual=sum(each,1);
tab=readtable(fullfile(out,study,'fixed.csv'),'VariableNamingRule','preserve');
ix=["air_v","cp_v","free_v"]+string(variant);
assert(max(abs(annual./tab{position,ix}-1))<1e-7)
q=struct('study',study,'name',name,'source',P.source(match),'variant',variant,'location',M.J(position,:),...
    'level',j,'kind',kind,'t',t,'load',U,'coefficients',A,'stress',s/gain,'effective',s,'gain',gain,...
    'residual',residual,'weight',weights(r),'rate',rate,'weighted',weights(r)*rate,'annual',annual,'error',err,...
    'ledger',[b.jobs(:,1:4) array2table([weights by_record each],'VariableNames',{'weight','air','cp','free','weighted_air','weighted_cp','weighted_free'})]);
q.ledger=q.ledger(weights>0,:);
end
