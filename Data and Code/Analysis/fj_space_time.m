function fj_space_time(c,selector)
if nargin<2,selector="";end
if isscalar(selector)&&selector=="",seq=["X","R_I","W_I","T_I"];else,seq=selector;end
for name=seq,experiment(c,name);end
end
function experiment(c,name)
pilot=name=="demo";base=fullfile(c.out,'space');
if pilot,c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');name="pilot_I";end
d=fj_cases(c,name);assert(d.type=="I"||d.type=="X")
model="full";if d.type=="X",model="X";end
root=fullfile(base,model);
a=readmatrix(fullfile(root,'sections.csv'),'NumHeaderLines',1);m=jsondecode(fileread(fullfile(root,'model.json')));
assert(fj_hash(fullfile(root,'rows.csv'))==string(m.rows))
assert(string(m.code)==fj_codekey(c,["fj_spacegauge.m","fj_dilation.m","fj_space.m"]))
f=readmatrix(fullfile(root,'rows.csv'),'NumHeaderLines',1);
path=fullfile(c.out,'timing_geometry',name);if ~isfolder(path),mkdir(path);end
signal=fullfile(path,'monitor.signal');pid=feature('getpid');mark(signal,pid,-1,0)
done=onCleanup(@()mark(signal,pid,0,0));
prep=tic;[X,~,H]=fj_field(c,d);prep=toc(prep);
rr=reshape(permute(H.He,[1 3 2]),[],6);assert(isequal(f(:,3:end),rr))
n=size(X{1},3);K=a(a(:,3)==1,:);assert(size(K,1)==n && isequal(K(:,1),(1:n)'))
if pilot
    in=true(n,1);
    for i=1:n
        if K(i,15)~=1,continue,end
        [~,~,~,row]=fj_spacegauge(H.He,i,d.g);
        in(i)=row(13)~=1;
    end
    keep=find(in);
else
    assert(all(K(:,2)==d.g));keep=find(K(:,14)~=1);
end
ids=reshape(((keep'-1)*d.g+(1:d.g)'),[],1);N=n*d.g;
assert(~isempty(keep)&&numel(ids)==numel(keep)*d.g)
fj_csv(path,'ends',[K(:,1) ismember(K(:,1),keep)],'section keep')
method=["full","history","geometry","combined"];
design=[1 2 4 3;2 3 1 4;3 4 2 1;4 1 3 2];
warm=X(1:min(2,numel(X)));
for j=1:numel(warm),warm{j}=warm{j}(1:min(6400,size(warm{j},1)),:,1:5);end
for code=1:4
    replay(warm,ones(length(warm),1),d.g,code,c.margin,[1;3;4]);
end
clear warm
rows=[];stamps=strings(16,2);seq=0;
for i=1:4
    for loc=1:4
        seq=seq+1;k=design(i,loc);mark(signal,pid,seq,k);stamps(seq,1)=when();
        t0=cputime;start=tic;
        [v,p,work,sites]=replay(X,d.w,d.g,k,c.margin,keep);
        wall=toc(start);cpu=cputime-t0;stamps(seq,2)=when();mark(signal,pid,-1,0)
        rows=[rows;seq i loc k work d.nr*N work/(d.nr*N) sites sites/N wall cpu v p];
        fprintf('%s round %d order %d %s. Queries %d. Wall %.4f s.\n',d.name,i,loc,method(k),work,wall)
        fj_csv(path,'runs',rows,'run round order method queries exhaustive fraction unresolved_sites unresolved_fraction seconds cpu_seconds M3 M5 air cp free at3 at5 at_air at_cp at_free')
    end
end
[s,q,d,G]=fj_restore(c,name);ref=sum(q(:,1:5,:).*reshape(d.w,1,1,[]),3);
mx=max(ref);e=max(abs(rows(:,12:16)./mx-1),[],2);
for j=1:5,assert(max(abs(ref(rows(:,16+j),j)/mx(j)-1))<1e-7);end
assert(max(e)<1e-7 && maxNumCompThreads==1 && all(ismember(G.strict,ids)))
for j=1:numel(X),X{j}=X{j}(:,:,keep);end
P=fj_screen(X,d.w,d.g,"shape",c.margin);
T=fj_verify(P,X,q(ids,:,:),s(ids,:));
assert(all(ismember(G.strict,ids(P.sites))))
Z=fj_support(P.S,P.sites,P.Q,c.margin);new=ids(Z.active);newstrict=ids(Z.strict);
assert(all(ismember(G.strict,new)) && all(ismember(newstrict,G.active)))
assert(isequal(sort(new),sort(G.active))||~isempty(union(G.undecided,ids(Z.undecided))))
fj_csv(path,'coverage',[(1:N)' ismember((1:N)',ids) ismember((1:N)',ids(P.called)) ismember((1:N)',ids(P.sites)) ismember((1:N)',new) ismember((1:N)',G.active)],...
    'position geometry queried initial eligible full_eligible')
Q=zeros(4,11);direct=rows(rows(:,4)==1,10);
for j=1:4
    I=rows(:,4)==j;u=rows(I,:);t=u(:,10);setup=m.elapsed*(j>=3);
    assert(all(u(:,5)==u(1,5))&&all(u(:,8)==u(1,8)))
    Q(j,:)=[j u(1,[5 7]) min(t) median(t) max(t) median(direct)/median(t) sum(direct>t) max(e(I)) setup median(t)+setup];
end
fj_csv(path,'intervals',table((1:16)',stamps(:,1),stamps(:,2),'VariableNames',{'run','start','finish'}))
fj_csv(path,'methods',table((1:4)',method','VariableNames',{'method','name'}))
fj_csv(path,'summary',Q,'method queries fraction min_s median_s max_s ratio_of_medians faster_runs error one_off_model_s sum_s')
fj_json(fullfile(path,'context.json'),struct('study',name,'pid',pid,'matlab',version,'system',computer,'threads',maxNumCompThreads,...
    'preparation_s',prep,'rows',height(rows),'order',design,'script',fj_hash(fullfile(c.root,'fj_space_time.m')),'model',m.rows,...
    'geometric_size',numel(keep),'missed',numel(setdiff(G.strict,new)),'geometry_only_missing',numel(setdiff(G.strict,ids)),...
    'membership_stable',isequal(sort(new),sort(G.active)),'worst_violation',T.max_violation,'peak_error',max(e),'wrong',T.wrong))
end
function [v,p,n,k]=replay(X,w,g,code,tol,keep)
if code>=3
    for j=1:numel(X),X{j}=X{j}(:,:,keep);end
    ids=reshape((keep(:)'-1)*g+(1:g)',[],1);
end
if ismember(code,[1 3])
    a=fj_exhaust(X,g);Y=sum(a(:,1:5,:).*reshape(w,1,1,[]),3);
    [v,p]=max(Y,[],1);n=size(a,1)*numel(X);k=size(a,1);
else
    y=fj_screen(X,w,g,"shape",tol);v=y.peak;p=y.locations;n=y.queries;k=numel(y.sites);
end
if code>=3,p=reshape(ids(p),1,[]);end
end
function mark(f,pid,j,method)
h=fopen(f,'wt');if h<0,error('Cannot write benchmark signal'),end
fprintf(h,'%d,%d,%d\n',pid,j,method);fclose(h);
end
function a=when()
d=datetime('now','TimeZone','local');a=string(d,'yyyy-MM-dd''T''HH:mm:ss.SSSXXX');
end
