function report=fj_minset(S,Q,G,goals,out)
if nargin<4 || isempty(goals),goals=[.99 .95 .90];end
if nargin<5,out="";end
[ns,nr]=size(S);assert(size(Q,1)==ns&&size(Q,3)==nr && all(goals>0&goals<=1))
tic0=tic;
[Y,r,z]=fj_seedrows(S,Q);sc=[(1:numel(r))' r z ones(numel(r),1)];
assert(all(max(Y,[],2)>0))
scores=Y./max(Y,[],2);start=size(scores,1);
wa=G.witness;
for j=G.strict(:)'
    rows=wa(wa(:,1)==j,:);[f,parts]=witness(S,rows);
    assert(f(j)>=1-1e-8)
    scores(end+1,:)=f;sc=[sc;repmat(size(scores,1),size(parts,1),1),parts];
end
solutions=[];bounds=[];q=[];p=[];hist=[];sel=[];report=zeros(length(goals),10);
for a=1:length(goals)
    ratio=goals(a);v=unique(G.active(:));t=tic;choice=v;stage=1;
    good=1;low=0;solved=false;
    for it=1:120
        [x,low]=cover(scores,ratio);
        [s,mi]=min(max(scores(:,x),[],2));
        assert(s>=ratio-1.1e-8)
        D=fj_retain(S,Q,v,x);
        history=[a it size(scores,1) numel(x) s mi D.L D.U D.target];
        hist=[hist;history];
        sel=[sel;repmat([a it],numel(x),1) x(:)];
        if D.L>=ratio
            choice=x;best=D;good=D.L;stage=it;solved=true;break
        elseif D.U>=ratio-1.1e-8
            break
        end
        violated=D.all(D.all(:,3)<ratio-1.1e-8,1);assert(~isempty(violated))
        for j=violated(:)'
            rows=D.weights(D.weights(:,1)==j,:);
            [f,parts]=witness(S,rows);
            assert(max(f(x))<ratio-1e-8)
            scores(end+1,:)=f;sc=[sc;repmat(size(scores,1),size(parts,1),1),parts];
        end
    end
    if ~solved
        best=fj_retain(S,Q,v,v);stage=it;choice=v;good=1;
    end
    assert(low<=numel(choice))
    solutions=[solutions;repmat(a,numel(choice),1) choice(:)];
    if ~isempty(best.all)
        bounds=[bounds;repmat(a,size(best.all,1),1) best.all];
        q=[q;repmat(a,size(best.mix,1),1) best.mix];
        p=[p;repmat(a,size(best.weights,1),1) best.weights];
    end
    report(a,:)=[a ratio low numel(choice) good best.U low==numel(choice) stage size(scores,1) toc(t)];
    fprintf('Minimum set at %.2f. Cardinality %d..%d, fraction %.9f..%.9f, iterations %d.\n',ratio,low,numel(choice),good,best.U,stage)
end
if strlength(out)>0
    fj_csv(out,'summary',report,'scenario threshold lower_size upper_size lower_fraction upper_fraction optimal iterations rows seconds')
    fj_csv(out,'choices',solutions,'scenario position')
    fj_csv(out,'cover_rows',sc,'constraint slot squared_knee coefficient')
    fj_csv(out,'retention',bounds,'scenario target lower upper lp_count knots')
    fj_csv(out,'dual',q,'scenario target opponent fraction')
    fj_csv(out,'adverse',p,'scenario target slot squared_knee p value coefficient')
    fj_csv(out,'iterations',hist,'scenario iteration rows size sampled_fraction worst_row lower_fraction upper_fraction target')
    fj_csv(out,'attempts',sel,'scenario iteration position')
    cuts=cell(numel(goals),1);
    for a=1:numel(goals)
        [w,j]=find(scores(1:report(a,9),:)>=goals(a)-1e-8);
        cuts{a}=[repmat(a,numel(j),1) w j];
    end
    fj_csv(out,'incidence',vertcat(cuts{:}),'scenario constraint position')
    fj_json(fullfile(out,'design.json'),struct('positions',ns,'records',nr,'initial',start,'time',toc(tic0),'tolerance',1e-8,'goals',goals))
end
end
function [loc,lower]=cover(F,alpha)
mask=F>=alpha-1e-8;assert(all(any(mask,2)))
[~,ord]=sort(mean(F,1),'descend');[a,k]=unique(mask(:,ord)','rows','stable');keep=ord(k);yes=any(a,2);
a=a(yes,:);keep=keep(yes);
M=unique(a','rows');sz=size(M,2);assert(sz>0)
if any(all(M,1)),loc=keep(find(all(M,1),1));lower=1;return,end
b=1-.25*mean(F(:,keep),1)'/sz;
op=optimoptions('intlinprog','Display','off','RelativeGapTolerance',1e-9,'AbsoluteGapTolerance',1e-9);
[u,~,flag]=intlinprog(b,1:sz,-sparse(double(M)),-ones(size(M,1),1),[],[],zeros(sz,1),ones(sz,1),op);
assert(flag==1 && all(any(M(:,u>.5),2)) && max(abs(round(u)-u))<1e-6)
loc=reshape(keep(u>.5),[],1);lower=numel(loc);
end
function [f,p]=witness(S,rows)
n=size(S,1);f=zeros(1,n);assert(~isempty(rows));p=rows(:,[2,3,6]);
for h=1:size(p,1)
    r=p(h,1);z=p(h,2);w=p(h,3);assert(w>=0)
    for j=1:n
        a=S{j,r};v=a(:,2).*a(:,1).^3;
        if z>0,v=v.*min(a(:,1).^2,z);end
        f(j)=f(j)+w*sum(v);
    end
end
assert(abs(f(rows(1,1))-1)<1e-7)
f=f/max(f);
end
