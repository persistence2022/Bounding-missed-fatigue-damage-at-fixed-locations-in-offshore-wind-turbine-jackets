function fj_sign(c,option)
if nargin<2,option="";end
if option=="test"
    X=[1 1;.2 1.6;0 1.7;0 0];
    [v,~,~]=fj_contamination(X,2,2);
    assert(abs(v(5)-1/7)<1e-10&&v(9)<=1/3&&v(10)>1/3&&v(10)<1/3+1e-6)
    X(3,2)=1.5;[r,t]=fj_contamination(X,2,2);
    assert(isnan(r(9))&&r(7)==1&&t(1,5)<0)
    disp('First point, different end and impossible end verified.');return
end
demo=option=="demo";seq=["T" "R" "W"];
if demo,seq="pilot";c.out=fullfile(c.record,'pilot');end
for tag=seq
    d=fj_cases(c,tag+"_D");base=fullfile(c.out,'mechanism',tag);out=fullfile(base,'direction');
    names=["effective.csv","matched/samples.csv","matched/decisions.csv","matched/records.csv"];
    source=strings(4,1);for j=1:4,source(j)=fj_hash(fullfile(base,names(j)));end
    Y=readmatrix(fullfile(base,names(1)),'NumHeaderLines',1);
    U=readmatrix(fullfile(base,names(2)),'NumHeaderLines',1);
    J=readmatrix(fullfile(base,names(3)),'NumHeaderLines',1);
    R=readtable(fullfile(base,names(4)),'TextType','string');
    assert(isequal(R.record,d.jobs.record)&&isequal(R.series,d.jobs.series)&&max(abs(R.weight-d.w))<1e-10)
    n=d.g*60;N=d.nr;assert(isequal(Y(:,1:2),U(:,1:2),[repmat((1:n)',N,1) repelem((1:N)',n)]))
    cov=U(:,4)./U(:,3).^2;changes=U(:,15:17)./Y(:,12:14)-1;
    assert(all(isfinite(changes),'all')&&max(abs(1-U(:,7).^(-2)-4*cov))<1e-8)
    tol=1e-9;
    freq=[];bypos=[];detail=[];pair=[];
    if tag=="T",m=3;elseif demo,m=N;else,m=1;end
    scores=cell(5,3);
    for l=1:3
        pick=J(J(:,1)==3&J(:,2)==l,3:5);a=pick(1);b=pick(3);L=changes(:,l);
        valid=abs(cov)>tol&abs(L)>tol;op=valid&cov.*L<0;agree=valid&~op;
        freq=[freq;l numel(L) sum(valid) sum(op) sum(agree) sum(~valid) min(L) max(L)];
        aggregate=@(x)sum(reshape(x,n,N),2);
        bypos=[bypos;repmat(l,n,1) (1:n)' aggregate(op) aggregate(agree) aggregate(~valid) aggregate(cov>tol) aggregate(L>tol)];
        for j=[a b]
            v=U(:,1)==j;
            detail=[detail;repmat([l j],N,1) U(v,2) cov(v) U(v,7) Y(v,l+11) U(v,l+14) L(v)];
        end
        for h=0:4
            if h==0,x=Y(:,l+11);else,x=U(:,5+3*h+l);end
            X=reshape(x,n,N).*(m*d.w');scores{h+1,l}=X;
            z=reshape(X(b,:)-X(a,:),m,[]);
            pair=[pair;h l a b sum(z,'all')/m sum(min(z,[],1)) sum(max(z,[],1)) sum(z(:)>0)];
        end
    end
    fj_csv(out,'field',freq,'law cells resolved opposite same near_zero min_change max_change')
    fj_csv(out,'points',bypos,'law position opposite same near_zero positive_cov positive_change')
    fj_csv(out,'local',detail,'law position slot cov_relative gain D matched relative_change')
    fj_csv(out,'pair',pair,'branch law reference rival equal lower upper positive')
    if tag=="T"||demo
        summary=[];tests=[];alloc=[];
        for h=0:4
            for l=1:3
                [r,t,x]=fj_contamination(scores{h+1,l},d.g,m);
                summary=[summary;h l r];
                if ~isempty(t)
                    tests=[tests;repmat([h l],height(t),1) t];
                    alloc=[alloc;repmat([h l],height(t),1) t(:,1) x];
                end
            end
        end
        fj_csv(out,'switch',summary,'branch law point section scale first rho_point excluded tested possible lower upper challenger winner margin exclusion')
        fj_csv(out,'certificates',tests,strjoin(["branch law challenger raw_upper possible start finish lower upper","local_"+(1:d.g)]," "))
        fj_csv(out,'allocations',alloc,strjoin(["branch law challenger","slot_"+(1:N)]," "))
        disp(summary(:,[1 2 3 7 10 11 12 14]))
    end
    if tag=="T"
        rare=zeros(3,16);
        for l=1:3,rare(l,:)=fj_rare(scores{1,l},l);end
        fj_csv(out,'rare',rare,'law reference alternate peak other_upper total switches retained uncertain lower upper guard loss_lower loss_upper none_lower none_upper')
    end
    [key,code]=fj_codekey(c,["fj_sign.m","fj_contamination.m","fj_rare.m","fj_split_mass.m","fj_allocation.m","fj_share_ratio.m"]);
    fj_json(fullfile(out,'basis.json'),struct('names',names,'hash',source,'key',key,'program',code,'threshold',tol))
end
end
