function fj_remedy(c,selector)
if nargin<2,selector="";end
if selector=="test"
    F=[1 .2 .1 .1;.1 1 .2 .1;.1 .1 .3 1];source=[1 3];
    [x,y,r]=resolve(F,source,.95);
    assert(isequal(sort(x(:)),[2;4])&&isequal(sort(y(:)),[1;2;4]) && r(1)==2)
    [x,~,r]=resolve(F,[1 2 4],.95);assert(isempty(x)&&r(1)==0)
    fprintf('Joint station augmentation with and without failures passed.\n');return
end
pilot=selector=="demo";names=["R","R08","R09","R89","W","T"];
if pilot,c.out=fullfile(c.record,'pilot');names="pilot";end
base=fullfile(c.out,'local','clearance');out=fullfile(base,'joint');
if pilot,policy=read0(fullfile(base,'pilot'),'stations');
else,policy=read0(fullfile(c.data,'frozen','clearance'),'stations');end
blocks=cell(numel(names),1);ids=blocks;
for j=1:numel(names)
    root=fullfile(base,names(j));S=read0(root,'scores');b=read0(root,'inequalities');
    b=b(b(:,1)==20 & b(:,2)==2,:);id=[j*ones(height(b),1) b(:,3:10)];
    z=[];
    for r=1:3
        a=S(S(:,2)==r,:);
        for k=7:size(S,2)
            v=fj_gate_rows(a(:,k),a(:,3),a(:,5),a(:,6),20);
            z=[z;v];
        end
    end
    assert(size(z,1)==size(b,1))
    blocks{j}=z;ids{j}=id;
end
F=vertcat(blocks{:});idx=vertcat(ids{:});clear blocks
lists=[];summary=[];scores=[];singles=[];controls=[];
for target=[.99 .95 .90]
    fixed=policy(policy(:,1)==20 & policy(:,2)==2 & policy(:,3)==target,4)';
    [extra,renew,report]=resolve(F,fixed,target);
    init=max(F(:,fixed),[],2);one=zeros(1024,1);
    for j=1:1024,one(j)=min(max(init,F(:,j)));end
    valid=~ismember(1:1024,fixed)';improve=max(one(valid));ix=find(valid & one>=improve-1e-12,1);
    summary=[summary;target numel(fixed) min(init) nnz(init<target) report improve ix nnz(valid & one>=target)];
    singles=[singles;repmat(target,1024,1) (1:1024)' ~valid one];
    choices={fixed,[fixed extra],renew};
    for k=1:3
        s=choices{k};[a,p]=max(F(:,s),[],2);v=s(p);
        if k>1,assert(min(a)>=target),end
        lists=[lists;repmat([target k],numel(s),1) s(:) (s(:)-1)*360/1024 ismember(s(:),fixed)];
        scores=[scores;repmat([target k],height(F),1) idx(:,1:2) v(:) a];
        for m=1:numel(names)
            items=find(idx(:,1)==m);[u,j]=min(a(items));j=items(j);
            controls=[controls;target k idx(j,:) v(j) u sum(a(items)<target)];
        end
    end
end
fj_csv(out,'summary',summary,'threshold frozen original failed add_lower add_count added_recovery open_lower open_count open_recovery best_one first_station qualifying_single')
fj_csv(out,'stations',lists,'threshold plan station angle_deg in_original')
fj_csv(out,'performance',scores,'threshold plan cohort row_id station recovery')
fj_csv(out,'critical',controls,'threshold plan cohort row_id scenario construction variant law rule target clearance_mm station recovery failed')
fj_csv(out,'one',singles,'threshold station in_original recovery')
fprintf('Combined design for %d clearance constraints.\n',height(F))
end
function [extra,renew,report]=resolve(F,fixed,t)
q=max(F(:,fixed),[],2);
assert(~any(abs(q-t)<1e-8))
if min(q)<t
    [extra,k]=fj_station_cover(F(q<t,:),t);
    assert(k==numel(extra)&&isempty(intersect(extra,fixed)))
else,k=0;extra=zeros(1,0);end
extra=reshape(extra,1,[]);[renew,h]=fj_station_cover(F,t);
assert(h==numel(renew)&&h<=numel(fixed)+k)
report=[k numel(extra) min(max(F(:,[fixed extra]),[],2)) h numel(renew) min(max(F(:,renew),[],2))];
end
function x=read0(p,k)
x=readmatrix(fullfile(p,string(k)+".csv"),'NumHeaderLines',1);
end
