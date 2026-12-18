function fj_exposure(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if isscalar(selector)&&selector=="",selector=["X","T_D","T_I","R_D","R_I","W_D","W_I"];end
if isscalar(selector)&&selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');selector=["pilot_D","pilot_I"];
end
for tag=selector
    d=fj_cases(c,tag);out=fullfile(d.dest,'exposure');
    a=load(fullfile(d.dest,'reference.mat'),'Q','G','k');
    Q=a.Q;id=a.G.active(:);n=size(Q,1);g=d.g;w=d.w/sum(d.w);
    assert(all(Q(:,3:5,:)>0,'all'))
    S=readmatrix(fullfile(d.dest,'budget','choices.csv'),'NumHeaderLines',1);
    pair=[];
    if d.phys
        if d.type=="D",path="I";else,path="D";end
        other=fj_cases(c,d.tag+"_"+path);b=load(fullfile(other.dest,'reference.mat'),'k');pair=b.k(3:5,2);
    end
    families=1;if d.tag=="T",families=[1 2 3];end
    zrows=[];results=[];scan=[];action=[];adversary=[];certificate=[];
    ctr=0;jj=0;tic0=tic;
    for env=1:3
        X=reshape(Q(:,2+env,:),n,[]);val=X*w;[pk,i]=max(val);assert(i==a.k(2+env,2))
        choice={i,floor((i-1)/g)*g+(1:g),(1:g/8:n)',[],S(S(:,1)==1,2),S(S(:,1)==2,2),S(S(:,1)==3,2)};
        if d.phys,choice{4}=pair(env);end
        for model=families
            if model==1
                [~,~,u]=unique(d.jobs.group);B=sparse(1:d.nr,u,w,d.nr,max(u));
                w0=full(sum(B,1))';H=B*spdiags(1./w0,0,numel(w0),numel(w0));group=ones(size(w0));
            else
                H=speye(d.nr);w0=w;group=ones(size(w));
                if model==2,group=d.jobs.group;end
            end
            D=X*H;assert(max(abs(D*w0-val))/pk<1e-10)
            if env==1
                [r0,h0,p0]=find(H);zrows=[zrows;repmat(model,numel(r0),1) r0 h0 p0 w0(h0) group(h0)];
            end
            for method=1:numel(choice)
                L=choice{method}(:);m=numel(L);if isempty(L),continue,end
                if model==1,action=[action;repmat([env method],m,1) L];end
                J=setdiff(id,L);base=1-max(val(L))/pk;
                for loss=[0 .01 .05 .10]
                    ctr=ctr+1;
                    low=Inf;high=Inf;crit=0;achieved=NaN;top=0;status=-1;fail=0;lead=0;
                    for j=reshape(J,1,[])
                        jj=jj+1;
                        P=(1-loss)*D(j,:)-D(L,:);
                        R=fj_radius(P,w0,group);low=min(low,R.lower);
                        scan=[scan;jj ctr j R.status R.lower R.upper R.maxmix R.margin R.scale];
                        ix=find(R.q>0);
                        if ~isempty(ix),certificate=[certificate;repmat(jj,length(ix),1) L(ix) R.q(ix)];end
                        if R.status==0,fail=fail+1;low=min(low,0);end
                        if R.status==1
                            kk=find(R.p>0);
                            adversary=[adversary;repmat(jj,length(kk),1) kk R.p(kk)];
                            if R.upper<high
                                high=R.upper;crit=j;lead=jj;
                                y=D*R.p;[M,top]=max(y);achieved=1-max(y(L))/M;
                                assert(achieved>=loss-1e-7)
                            end
                        end
                    end
                    if isfinite(high) && abs(high-low)<=1e-7,status=1;
                    elseif isfinite(low)||fail>0,status=0;end
                    results=[results;ctr env model method m loss i base numel(J) status low high lead crit top achieved fail];
                end
            end
        end
    end
    fj_csv(out,'mapping',zrows,'model slot variable split weight group')
    fj_csv(out,'actions',action,'law action position')
    fj_csv(out,'radii',results,'case_id law model action n_selected loss_threshold nominal_position nominal_loss n_outside status lower upper test_id target worst_position attained_loss n_open')
    fj_csv(out,'targets',scan,'test_id case_id target status lower upper best_dual_score min_slack normalization')
    fj_csv(out,'exposures',adversary,'test_id variable weight')
    fj_csv(out,'duals',certificate,'test_id position multiplier')
    assert(all(results(:,10)~=0) && all(results(:,17)==0) && (isempty(scan) || all(scan(:,4)~=0)),...
        'Unresolved exposure constraints. Inspect targets before reporting minima.')
    fprintf('Exposure %s, %d questions, %d targets, %d unresolved, %.3f s.\n',tag,ctr,jj,nnz(results(:,10)==0),toc(tic0))
end
end
