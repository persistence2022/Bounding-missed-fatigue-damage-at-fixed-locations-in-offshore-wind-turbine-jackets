function fj_complete_pack(c,name)
name=string(name);
if name=="test"
    challenge();
    fprintf('Verified the comparison on equal and unequal competitors.\n')
    return
end
assert(isscalar(name)&&any(name==["T_D","T_I","R_D","R_I","W_D","W_I","X"]))
[S,~,d,G]=fj_restore(c,name);
tic0=tic;
p=fj_packed(G,S,true);
source=fullfile(d.dest,'membership_audit.csv');
v=readmatrix(source,'NumHeaderLines',1);
[err,details]=compare_rows(p,v,G,S);
info=struct('seconds',toc(tic0),'rows',height(p),'different_index',height(details),...
    'max_scaled',err,'max_score_difference',max([0;details(:,end)]),...
    'knots',sum(p(:,9)),'strict',nnz(p(:,2)>0),'excluded',nnz(p(:,2)<0),...
    'check',fj_hash(fullfile(c.root,'fj_complete_pack.m')),...
    'packed',fj_hash(fullfile(c.root,'fj_packed.m')),'audit',fj_hash(source),...
    'reference',fj_hash(fullfile(d.dest,'reference.mat')));
out=fullfile(c.cache,'support_audit');
if ~isfolder(out),mkdir(out),end
vars=["candidate","status","stored_winner","recomputed_winner","candidate_score",...
    "stored_choice_score","recomputed_choice_score","peak_from_file","peak_from_pack","scaled_discrepancy"];
fj_csv(out,name,details,strjoin(vars," "));
fj_json(fullfile(out,name+".json"),info)
fprintf('Verified %s, %d rows. Maximum scaled error %.10g. Alternative indices %d, discrepancy %.10g.\n',...
    name,info.rows,err,info.different_index,info.max_score_difference)
end

function [err,details]=compare_rows(p,v,G,S)
assert(isequal(size(p),size(v))&&size(p,2)==9&&all(isfinite(p),'all')&&all(isfinite(v),'all'),...
    'fj:finite','Expected two finite membership tables of equal size.')
assert(isequal(v(:,[1 2 9]),p(:,[1 2 9]))&&all(abs(p(:,2))==1),'fj:identity','Membership or knot count changed.')
assert(isequal(G.ids(:),p(:,1))&&all(ismember([v(:,8);p(:,8)],1:size(S,1))),'fj:ids','Invalid grid index.')
a=p(:,3:7);b=v(:,3:7);
err=max(abs(a-b)./max(1,abs(b)),[],'all');
assert(err<1e-8,'fj:score','The recomputed bounds or actual scores changed.')
ix=find(v(:,8)~=p(:,8));
details=zeros(numel(ix),10);
for j=1:numel(ix)
    row=ix(j);ids=[p(row,1) v(row,8) p(row,8)];
    assert(p(row,2)<0,'fj:unique','A strictly winning point changed identity.')
    w=G.decision{row}.weight;
    assert(all(w(:,5)>=0)&&all(isfinite(w(:,5)))&&all(w(:,2)>=0))
    scores=zeros(1,3);
    for h=1:size(w,1)
        r=w(h,1);z=w(h,2);
        for k=1:3
            y=S{ids(k),r};if isempty(y),continue,end
            u=y(:,1);n=y(:,2);
            if z==0,cost=u.^3;
            elseif isinf(z),cost=u.^5;
            else,cost=u.^3.*min(u.^2,z);
            end
            scores(k)=scores(k)+w(h,5)*sum(n.*cost);
        end
    end
    peak=max(1,[v(row,7) p(row,7)]);
    q=[scores(2:3) peak];
    delta=(max(q)-min(q))/max(q);
    assert(all(isfinite(scores))&&abs(scores(1)-1)<1e-8&&delta<1e-10,...
        'fj:competitor','Different indices do not reproduce the same peak within tolerance.')
    details(j,:)=[ids(1) p(row,2) ids(2:3) scores peak delta];
end
end

function challenge()
G.ids=1;G.decision={struct('weight',[1 0 0 0 .5;1 Inf 0 0 .25;1 1 0 0 .25])};
S={[1 1];[1 2];[1 2]};
v=[1 -1 2 2 2 2 2 2 1];p=v;p(8)=3;
[err,t]=compare_rows(p,v,G,S);assert(err==0&&height(t)==1&&t(end)==0)
[err,t]=compare_rows(v,v,G,S);assert(err==0&&isempty(t))
a=S;a{3}=[1 1.99];reject(p,v,G,a,'fj:competitor')
a=p;a(6)=NaN;reject(a,v,G,S,'fj:finite')
a=p;a(2)=1;reject(a,v,G,S,'fj:identity')
a=p;a(9)=0;reject(a,v,G,S,'fj:identity')
a=p;a(6)=1.9;reject(a,v,G,S,'fj:score')
p(2)=1;v(2)=1;reject(p,v,G,S,'fj:unique')
end

function reject(p,v,G,S,id)
try
    compare_rows(p,v,G,S);
catch ex
    if ~strcmp(ex.identifier,id),rethrow(ex),end
    return
end
error('fj:guard','Expected rejection %s.',id)
end
