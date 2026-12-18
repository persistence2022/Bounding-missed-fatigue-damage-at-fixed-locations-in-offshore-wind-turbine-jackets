function data=fj_scope(S,Q,w,G,E,out,tol)
if nargin<7,tol=2e-8;end
ids=G.active(:);nr=size(S,2);w=w(:);m=length(ids);n=size(S,1);
pooled=cell(n,1);
for j=ids'
    f=cell(nr,1);
    for r=1:nr
        a=S{j,r};f{r}=[a(:,1),w(r)*a(:,2)];
    end
    pooled{j}=vertcat(f{:});
end
Y=sum(Q.*reshape(w,1,1,[]),3);g=fj_support(pooled,ids,Y,tol);
V=fj_support_check(g,pooled,false);
assert(all(ismember(E.possible,g.active)))
fj_csv(out,'pooled',V,'position status lower upper checked_lower checked_upper worst_active actual_winner checked_knots')
fj_csv(out,'pooled_terms',g.witness,'position slot squared_knee p value coefficient')
fj_csv(out,'pooled_dual',g.mix,'target opponent fraction')
state=zeros(m,5);anyone=state;fixed=state;long=[];weights=[];dual=[];
for e=1:5
    B=reshape(Q(ids,e,:),m,nr)';
    assert(min(B,[],'all')>0)
    at=B>=max(B,[],2).*(1-1e-10);anyone(:,e)=any(at,1)';
    fixed(:,e)=Y(ids,e)>=max(Y(ids,e))*(1-1e-10);
    for j=1:m
        other=setdiff(1:m,j);
        if m==1
            lo=0;hi=0;p=zeros(nr,1);p(1)=1;q=[];
        else
            [q,lo,p,hi]=fj_game(B(:,other)./B(:,j));
        end
        physical=p./B(:,j);v=B'*physical;winner=v(j);
        assert(abs(winner-1)<1e-8)
        maximum=max([0;v(other)]);assert(abs(hi-maximum)<1e-8*max(hi,1))
        s=(hi<1-tol)-(lo>1+tol);
        state(j,e)=s;
        if anyone(j,e)||fixed(j,e),assert(s>=0),end
        long=[long;e ids(j) s lo hi maximum anyone(j,e) fixed(j,e)];
        take=find(p>0);weights=[weights;repmat([e ids(j)],numel(take),1) take p(take) physical(take)];
        if ~isempty(q)
            mix=find(q>0);dual=[dual;repmat([e ids(j)],numel(mix),1) reshape(ids(other(mix)),[],1) q(mix)];
        end
    end
end
fj_csv(out,'fixed_law',long,'law position status lower upper checked_upper single_record fixed_weight')
fj_csv(out,'exposures',weights,'law position slot p coefficient')
fj_csv(out,'fixed_dual',dual,'law position opponent fraction')
single=zeros(m,nr);one=cell(nr,1);mix=one;wt=one;
for r=1:nr
    b=fj_support(S(:,r),ids,Q(:,:,r),tol);
    single(:,r)=b.summary(:,2);
    v0=fj_support_check(b,S(:,r),false);
    one{r}=[repmat(r,m,1) v0];
    mix{r}=[repmat(r,size(b.mix,1),1),b.mix];
    wt{r}=[repmat(r,size(b.witness,1),1),b.witness];
end
fj_csv(out,'single_record',vertcat(one{:}),'slot position status lower upper checked_lower checked_upper worst_active actual_winner checked_knots')
fj_csv(out,'single_dual',vertcat(mix{:}),'slot position opponent fraction')
fj_csv(out,'single_weights',vertcat(wt{:}),'slot position local_record squared_knee p value coefficient')
a=[ids any(fixed,2) ismember(ids,E.possible) ismember(ids,g.active) ismember(ids,g.strict) ...
    any(anyone,2) any(state>=0,2) any(state>0,2) any(single>=0,2) any(single>0,2) ismember(ids,G.strict)];
fj_csv(out,'families',a,'position fixed annual_sharp annual_mixed annual_mixed_strict record_peak exposure_fixed_law exposure_fixed_law_strict record_mixed record_mixed_strict universal_strict')
data=struct('cases',nr,'positions',n,'possible',m,'counts',sum(a(:,2:end),1),'fixed_law_exposure',sum(state>=0,1),...
    'fixed_law_exposure_strict',sum(state>0,1),'fixed_law_block',sum(anyone,1),'fixed_law_fixed',sum(fixed,1));
fj_json(fullfile(out,'counts.json'),data)
end
