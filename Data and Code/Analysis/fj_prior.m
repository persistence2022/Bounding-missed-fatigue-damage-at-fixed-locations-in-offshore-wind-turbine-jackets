function fj_prior(c,selector)
if nargin<2,selector="";end
[~,limit]=fj_dilation(1);
if selector=="test"
    for g=[8 64]
        ang=(0:g-1)'*360/g;X=[ones(g,1),cosd(ang),sind(ang)];Y=[X;-X];
        for i=0:7
            s=2*double(bitget(i,1:3))-1;
            assert(max(min(pdistlocal(Y,Y.*s),[],2))<1e-10)
        end
    end
    assert(abs((1-limit)/(1+limit)-tanh(-log(limit)/2))<1e-12)
    fprintf('Sign reflections and radius transform passed.\n')
    return
end
out=fullfile(c.out,'space','prior');demo=selector=="demo";
P=readmatrix(fullfile(c.out,'theory','pulses','summary.csv'),'NumHeaderLines',1);
types=["bare","wall","table","full","X"];
if demo,out=fullfile(c.record,'pilot','prior');types="full";end
item=[];summary=[];comp=[];key=[];
for h=types
    name=find(["bare","wall","table","full","X"]==h);root=fullfile(c.out,'space',h);
    S=readmatrix(fullfile(root,'sections.csv'),'NumHeaderLines',1);N=nnz(S(:,3)==1);S=S(1:N,:);
    assert(isequal(S(:,1),(1:N)')&&all(S(:,11)==limit))
    state=zeros(N,2,2);
    for g=1:2
        if g==1,l=S(:,4);u=S(:,5);else,l=S(:,8);u=S(:,9);end
        for law=1:2
            th=limit;if law==1,th=1;end
            yes=l>1+1e-8;no=u<th-1e-8;special=~(yes|no);
            tp=double(yes)+2*double(special);
            penalty=double(yes).*max(0,1-l.^(-3));
            penalty5=double(yes).*max(0,1-l.^(-5));
            gain=no.*((th-u)./(th+u))+yes.*((l-1)./(l+1));
            factor=fj_dilation(u);if law==1,factor=u.^3;end
            dual=S(:,6);if g==2,dual=S(:,10);end
            extra=zeros(N,1);
            for j=find(special)'
                assert(name<3 && law==2)
                k=P(:,1)==name-1 & P(:,2)==j & P(:,4)==0;
                assert(nnz(k)==1 && P(k,12)>0 && P(k,13)>0)
                extra(j)=P(k,12);gain(j)=P(k,13);dual(j)=P(k,3);
            end
            assert(all(gain>0) && all(u>=l-1e-8))
            state(:,g,law)=tp;
            item=[item;repmat([name g law],N,1),(1:N)',tp,l,u,dual,penalty,penalty5,extra,gain,factor];
            [r,id]=min(gain);[uu,b]=max(u.*no);qq=l;qq(~yes)=Inf;[ll,a]=min(qq);
            summary=[summary;name g law N sum(no) sum(yes) sum(special) nnz(tp>0) r id uu b ll a max(factor(no))];
        end
    end
    assert(isequal(state(:,1,:),state(:,2,:)));
    if name==4||name==5
        record=state(:,1,2)>0;
        if name==4,tags=["R_D","R_I","W_D","W_I","T_D","T_I"];else,tags="X";end
        if demo,tags=["R_D","R_I"];end
        if selector=="ready",tags=tags(tags=="X"|startsWith(tags,"R"));end
        for tag=tags
            f=load(fullfile(c.out,'studies',tag,'reference.mat'),'G');
            ids=unique(ceil(f.G.active/64));cert=unique(ceil(f.G.strict/64));
            excluded=~record;missing=setdiff(ids,find(record));
            if ~endsWith(tag,"_D"),assert(isempty(missing)),end
            m=find(["R_D","R_I","W_D","W_I","T_D","T_I","X"]==tag);
            comp=[comp;m numel(record) nnz(record) numel(f.G.active) numel(ids) numel(cert) numel(missing)];
            key=[key;repmat(m,N,1),(1:N)',record,ismember((1:N)',ids),ismember((1:N)',cert),excluded&ismember((1:N)',ids)];
        end
    end
end
fj_csv(out,'margin',item,'model circle law section decision low high witness cubic_loss fifth_loss pulse_loss radius cone_or_cubic_factor')
fj_csv(out,'summary',summary,'model circle law sections excluded single double necessary radius critical largest_excluded top_excluded smallest_witness weak_witness worst_excluded_factor')
fj_csv(out,'overlap',comp,'model_study sections prior possible_sites possible_ends strict_ends outside')
fj_csv(out,'membership',key,'model_study section prior possible strict outside_possible')
fj_json(fullfile(out,'codes.json'),struct('model',{{'bare','wall','table','full','X'}},'circle',{{'grid64','continuous'}},...
    'law',{{'convex positive increasing','whole cone'}},'study',{{'R_D','R_I','W_D','W_I','T_D','T_I','X'}},...
    'decision_from_zero',{{'excluded','single excursion','double excursion'}},'radius','strict inequality required'));
fprintf('%d prior cases with %d section bounds and %d intersections.\n',height(summary),height(item),height(comp))
end
function v=pdistlocal(A,B)
v=sqrt(sum((reshape(A,[],1,3)-reshape(B,1,[],3)).^2,3));
end
