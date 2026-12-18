function fj_augment(c,scope)
if nargin<2,scope="";end
if scope=="test",fj_augment_test(c);return,end
if scope=="transfer",transfer(c);return,end
if scope=="",fj_augment(c,"design");fj_augment(c,"transfer");return,end
pilot=scope=="demo";assert(pilot || scope=="design")
if pilot,c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');end
out=fullfile(c.out,'augmentation','design');targets=[.99 .95 .90];K=cell(1,6);
count=0;start=tic;records=[];picks=cell(2,2);
for a=1:2
    branch=["D","I"];part=["R","W"];list=[3*a-2 3*a-1 3*a];dir=branch(a);
    for i=1:2
        if pilot,name="pilot_"+branch(1+mod(a+i-2,2));else,name=part(i)+"_"+dir;end
        [S,Q,d,G]=fj_restore(c,name);
        K{list(i)}=struct('S',{S},'Q',Q,'active',G.active(:));
        if ~pilot && i==1,base=fullfile(c.data,"frozen",name);else,base=d.dest;end
        u=readmatrix(fullfile(base,'budget','choices.csv'),'NumHeaderLines',1);
        picks{a,i}=u;
        records=[records;table(repmat(list(i),d.nr,1),repmat(name,d.nr,1),d.jobs.slot,...
            'VariableNames',{'branch','study','slot'})];
        clear S Q
    end
    P=K{list(1)};W=K{list(2)};
    S=[P.S W.S];Q=cat(3,P.Q,W.Q);seeds=union(P.active,W.active);
    K{list(3)}=pooled(S,Q,seeds,c.margin,fullfile(out,"pooled_"+dir));
    fprintf('Pooled %s. Superset %d, records %d, elapsed %.2f s.\n',dir,numel(K{list(3)}.active),size(S,2),toc(start))
    clear S Q P W
end
fj_csv(out,'records',records)
summary=[];hist=[];members=[];pinned=[];sc=[];incidence=[];audit=empty();arms=[];tested=[];
for a=1:3
    threshold=targets(a);sol=cell(13,1);
    for id=1:13
        count=count+1;t=tic;
        if id<=10
            s=1+(id>5);b=id-(s-1)*5;offset=3*(s-1);blend=offset+3;
            if b<=2,models=offset+[1 2];else,models=blend;end
            pins=[];if ismember(b,[2 4]),pins=original(picks{s,1},a);end
            fixed=b==5;
            if fixed,x=union(original(picks{s,1},a),original(picks{s,2},a));end
        else
            models=[3,6];blend=models;pins=[];if id==12,pins=original(picks{1,1},a);end
            fixed=id==13;if fixed,x=union(sol{3},sol{8});end
        end
        if fixed
            info=[0 NaN numel(x) NaN NaN NaN NaN 0 0 0];
        else
            [x,info,H]=fj_augment_solve(K,models,pins,threshold);
            hist=append_key(hist,count,H.history);
            sc=append_key(sc,count,H.terms);
            incidence=append_key(incidence,count,H.incidence);
        end
        sol{id}=x;x=x(:);
        arms=append_key(arms,count,models(:));
        examined=unique([models blend]);tested=append_key(tested,count,examined(:));
        [audit,v]=evaluate(audit,count,K,examined,x);perf=min(v(ismember(examined,models),1));
        combined=min(v(ismember(examined,blend),1));
        if ~fixed,assert(perf>=threshold && abs(info(5)-perf)<1e-7),end
        summary=[summary;count id a threshold info perf combined toc(t)];
        members=append_key(members,count,x);pinned=append_key(pinned,count,pins(:));
        fprintf('Rule %02d. Target %.2f. %g..%d. Own %.8f, mixed %.8f, %.2f s.\n',id,threshold,info(2),numel(x),perf,combined,toc(t))
    end
end
fj_csv(out,'summary',summary,'decision rule level threshold original minimum size added lower upper optimal iterations rows solve_s own pooled time_s')
fj_csv(out,'members',members,'decision position')
fj_csv(out,'pinned',pinned,'decision position')
fj_csv(out,'requirements',arms,'decision branch')
fj_csv(out,'examined',tested,'decision branch')
fj_csv(out,'trace',hist,'decision iteration rows lower sampled guaranteed possible new')
fj_csv(out,'scenarios',sc,'decision constraint branch slot z coefficient')
fj_csv(out,'incidence',incidence,'decision constraint position')
emit(out,audit)
fj_json(fullfile(out,'run.json'),struct('seconds',toc(start),'pilot',pilot,'positions',size(K{1}.S,1),...
    'rules',13,'targets',targets,'decisions',count,'master_tolerance',1e-8))
end
function b=original(z,id)
b=z(z(:,1)==id,2);assert(~isempty(b))
end
function A=append_key(A,k,M)
if ~isempty(M),A=[A;repmat(k,size(M,1),1),M];end
end
function a=empty()
a=struct('outcome',[],'margins',[],'opponents',[],'adverse',[]);
end
function [o,s]=evaluate(o,id,K,branches,x)
s=[];
for b=branches
    k=K{b};v=fj_retain(k.S,k.Q,k.active,x);assert(v.U-v.L<1e-7)
    key=[id b];
    o.outcome=[o.outcome;key numel(x),v.L,v.U,v.target];
    o.margins=append_key(o.margins,key,v.all);
    o.opponents=append_key(o.opponents,key,v.mix);
    o.adverse=append_key(o.adverse,key,v.weights);
    s=[s;v.L v.U];
end
end
function emit(out,a)
fj_csv(out,'outcome',a.outcome,'decision branch size lower upper target')
fj_csv(out,'margins',a.margins,'decision branch target lower upper linprog knots')
fj_csv(out,'opponents',a.opponents,'decision branch target retained fraction')
fj_csv(out,'adverse',a.adverse,'decision branch target slot z probability denominator coefficient')
end
function k=pooled(S,Q,seeds,tol,out)
n=size(Q,1);nr=size(Q,3);m=numel(seeds);A=zeros(nr,m,n);
for r=1:nr
    u=Q(:,1,r);v=Q(:,2,r);assert(all(u>0 & v>0));z=v./u;
    for j=1:m
        A(r,j,:)=fj_kernel(S{seeds(j),r},z)./v;
    end
end
coeff=zeros(m,n);L=zeros(n,1);drop=false(n,1);
for j=1:n,[coeff(:,j),L(j),~,drop(j)]=fj_cover(A(:,:,j),true,tol);end
active=find(~drop);assert(~isempty(active))
k=struct('S',{S},'Q',Q,'active',active);
[x,y,v]=find(coeff(:,drop));d=find(drop);
fj_csv(out,'targets',[(1:n)' L drop],'target lower drop')
fj_csv(out,'coefficients',[d(y(:)) seeds(x(:)) v(:)],'target opponent fraction')
end
function transfer(c)
out=fullfile(c.out,'augmentation','transfer');
src=fullfile(c.data,'frozen','augmentation');start=tic;
m=readmatrix(fullfile(src,'members.csv'),'NumHeaderLines',1);
design=readmatrix(fullfile(src,'summary.csv'),'NumHeaderLines',1);
a=empty();cases=[];p=[];details=[];annual=[];arms=["D","I"];scenes=["R08","R09","pool"];
for j=1:2
    [S,Q,d,G]=fj_restore(c,"T_"+arms(j));
    for k=1:3
        if k<3,ix=d.jobs.realization==7+k;else,ix=d.jobs.realization>=8;end
        assert(all(d.jobs.realization(ix)>7))
        slots=find(ix);branch=3*(j-1)+k;cases=append_key(cases,branch,slots);
        sub={};sub{branch}=struct('S',{S(:,ix)},'Q',Q(:,:,ix),'active',G.active);
        w=d.w(ix);w=w*sum(d.w)/sum(w);Y=sum(Q(:,1:5,ix).*reshape(w,1,1,[]),3);[u,g]=max(Y,[],1);
        ref=readmatrix(fullfile(c.out,'holdout',scenes(k)+"_"+arms(j),'summary.csv'),'NumHeaderLines',1);
        for i=find(ismember(design(:,2),[3+5*(j-1),4+5*(j-1),11,12]))'
            id=design(i,1);t=design(i,4);x=original(m,id);r0=ref(4+design(i,3),:);
            [a,z]=evaluate(a,id,sub,branch,x);assert(z(2)-z(1)<=1e-7)
            pass=double(z(1)>=t)-double(z(2)<t);
            [v,h]=max(Y(x,:),[],1);loss=1-v./u;assert(max(loss)<1-z(1)+1e-7)
            p=[p;id branch design(i,2:4) numel(x) z pass r0(2) r0(5:6) z(1)-r0(6) z(2)-r0(5) numel(x)-r0(2)];
            annual=[annual;repmat([id branch],5,1) (1:5)' g(:) u(:) x(h(:)) v(:) loss(:)];
            details=append_key(details,[id branch],x);
        end
        fprintf('Transferred augmented rules %s %s, seconds %.2f.\n',arms(j),scenes(k),toc(start))
    end
    clear S Q sub
end
emit(out,a)
fj_csv(out,'cases',cases,'branch slot')
fj_csv(out,'summary',p,'decision branch rule level threshold size lower upper met oldsize oldlower oldupper change_min change_max extra')
fj_csv(out,'used',details,'decision branch position')
fj_csv(out,'annual',annual,'decision branch law best direct chosen achieved loss')
fj_json(fullfile(out,'run.json'),struct('seconds',toc(start),'source',fj_hash(fullfile(src,'members.csv')),...
    'rules',fj_hash(fullfile(src,'summary.csv')),'outcomes',size(p,1)))
end
