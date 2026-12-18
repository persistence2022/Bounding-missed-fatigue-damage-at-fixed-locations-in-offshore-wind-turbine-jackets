function fj_branch(c,selector)
if nargin<2,selector="";end
if selector=="test"
    Q=[2 1;1 2;1.6 1.6];W=[1 0 .5;0 1 .5];
    s=evaluate(Q,(1:3)',W,1,2);
    assert(isequal(s(:,1)',[1 2 3]) && abs(s(3,2)-1.6)<1e-14)
    assert(isequal(s(:,5)',[-1 1 0]) && abs(s(3,6)-.0625)<1e-14)
    fj_csv(fullfile(c.record,'analytic','branch'),'test',s,'selected peak first second contrast loss_first loss_second')
    fprintf('Third location recovered in the mixed case.\n');return
end
pilot=selector=="demo";label="T";
if pilot,c.out=fullfile(c.record,'pilot');label="pilot";end
root=fullfile(c.out,'local');out=fullfile(root,'branch');J=readtable(fullfile(root,'locations.csv'),'TextType','string');
avail=find(J.construction=="C" & J.wall==1);
assert(numel(avail)==1729)
pair=[2996 3431];[ok,where]=ismember(pair,avail);
assert(all(ok) && isequal(J.parent(pair)',[0 36]) && all(J.face(pair)=="host"))
q=load(fullfile(root,label,'counts.mat'),'block');b=q.block;
w=b.w(:);jobs=b.jobs;m=length(w);a=reshape(b.D(avail,3,:,:),numel(avail),[],m);
if pilot,W=eye(m);else
    d=fj_cases(c,"T_D");W=fj_draws(d,c.draws,c.bootstrap_seed);
    assert(isequal(d.w,w) && isequal(jobs,d.jobs))
end
allw=[w W];v=b.variant(:);v=v(v>=7);x=[];per=[];bands=[];scores=[];
for k=v'
    A=reshape(a(:,b.variant==k,:),numel(avail),m);assert(all(A>0,'all'))
    t=evaluate(A,avail,allw,where(1),where(2));
    x=[x;repmat(k,height(t),1) (0:height(t)-1)' t];
    z=A(where,:);per=[per;repmat(k,m,1) (1:m)' jobs.group w z' w.*(z(2,:)-z(1,:))'];
    r=t(2:end,:);
    for i=unique(r(:,1))'
        scores=[scores;k i sum(r(:,1)==i) mean(r(:,1)==i)];
    end
    for j=2:7
        bands=[bands;k j t(1,j) min(r(:,j)) prctile(r(:,j),[2.5 50 97.5]) max(r(:,j))];
    end
end
fj_csv(out,'draws',x,'variant draw position peak chord M36 difference chord_loss M36_loss')
fj_csv(out,'contributions',per,'variant slot group weight chord M36 signed')
fj_csv(out,'rates',scores,'variant position count frequency')
fj_csv(out,'bands',bands,'variant quantity annual minimum q025 median q975 maximum')
fprintf('%d candidate sites, %d variants, %d weight vectors per variant.\n',numel(avail),numel(v),size(allw,2))
end
function s=evaluate(A,ids,W,p,q)
s=zeros(size(W,2),7);
for k=1:250:size(W,2)
    use=k:min(k+249,size(W,2));cost=A*W(:,use);
    [u,r]=max(cost,[],1);a=cost(p,:);b=cost(q,:);
    s(use,:)=[reshape(ids(r),[],1) u' a' b' (b-a)' (1-a./u)' (1-b./u)'];
end
end
