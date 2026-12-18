function fj_winner_budget(c,selector)
if nargin<2,selector="";end
if selector=="test"
    A=[100 1;1 100;49 49];S=cell(3,2);Q=zeros(3,10,2);
    for j=1:3
        for r=1:2
            y=repmat([0 1],1,A(j,r));[Q(j,:,r),S{j,r}]=fj_range([y 0]');
        end
    end
    G=fj_support(S,(1:3)',Q);
    out=fullfile(c.record,'analytic','budget_winners');
    assert(isequal(G.active,[1;2]))
    V=fj_minset(S,Q,G,.49,fullfile(out,'unrestricted'));
    m=solve(S,Q,G,.49,fullfile(out,'restricted'));
    assert(V(3)==1 && V(4)==1 && m(3)==2 && m(4)==2)
    fprintf('Winner-only fixture. One unrestricted and two restricted readings required.\n')
    return
end
if selector=="demo"
    names=["pilot_D","pilot_I"];c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
elseif selector=="",names=["T_D","T_I","R_D","R_I","W_D","W_I","X"];
else,names=selector;
end
for k=names
    path=fullfile(c.out,'studies',k);root=fullfile(path,'budget');
    V=readmatrix(fullfile(root,'summary.csv'),'NumHeaderLines',1);
    ids=readmatrix(fullfile(root,'choices.csv'),'NumHeaderLines',1);
    a=load(fullfile(path,'reference.mat'),'G');assert(isequal(a.G.strict,a.G.active))
    allowed=a.G.strict;out=fullfile(path,'winner_budget');
    fj_csv(out,'mapping',[(1:numel(allowed))' allowed],'restricted original')
    summary=[];choice=[];missing=[];code=0;
    for row=1:size(V,1)
        u=V(row,:);assert(u(7)==1)
        j=ids(ids(:,1)==u(1),2);excluded=setdiff(j,allowed);
        if isempty(excluded)
            lower=u(3);floor0=u(5);take=j;ref=0;
        else
            missing=[missing;repmat(u(1),numel(excluded),1) excluded];
            if code==0,[S,Q,~,G]=fj_restore(c,k);assert(isequal(G.strict,allowed));end
            code=code+1;
            b=solve(S,Q,G,u(2),fullfile(out,"goal"+u(1)));
            assert(b(3)>=u(3) && b(5)>=u(2))
            ref=u(1);z=readmatrix(fullfile(out,"goal"+u(1),'choices.csv'),'NumHeaderLines',1);
            take=allowed(z(:,2));lower=b(3);floor0=b(5);
        end
        assert(all(ismember(take,allowed)) && numel(unique(take))==numel(take))
        summary=[summary;u(1:3) numel(excluded) ref lower numel(take) floor0];
        choice=[choice;repmat(u(1),numel(take),1) take];
    end
    fj_csv(out,'summary',summary,'scenario threshold unrestricted outsiders repeated lower upper retained')
    fj_csv(out,'choices',choice,'scenario position')
    fj_csv(out,'outsiders',missing,'scenario position')
    fprintf('Winner restriction %s. Direct bounds %d, new comparisons %d.\n',k,size(V,1)-code,code)
    clear S Q G
end
end
function m=solve(S,Q,G,threshold,out)
id=G.strict;assert(isequal(id,G.active))
H.active=(1:length(id))';H.strict=H.active;
H.witness=G.witness(ismember(G.witness(:,1),id),:);
[yes,number]=ismember(H.witness(:,1),id);assert(all(yes))
H.witness(:,1)=number;
m=fj_minset(S(id,:),Q(id,:,:),H,threshold,out);
end
