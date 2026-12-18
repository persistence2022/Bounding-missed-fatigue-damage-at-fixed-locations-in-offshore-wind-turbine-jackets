function fj_timing(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if isscalar(selector)&&selector=="",selector=["T_D","T_I","X"];end
for name=selector
    experiment(c,name)
end
end
function experiment(c,name)
trial=name=="demo";
if trial,c.out=fullfile(c.record,'pilot');name="pilot_D";end
d=fj_cases(c,name);path=fullfile(c.out,'timing',name);
if ~isfolder(path),mkdir(path);end
signal=fullfile(path,'monitor.signal');pid=feature('getpid');
mark(signal,pid,-1,0)
done=onCleanup(@()mark(signal,pid,0,0));
prep=tic;X=fj_field(c,d);prep=toc(prep);
design=[1 2 4 3;2 3 1 4;3 4 2 1;4 1 3 2];
format=["direct","single","mixed","shape"];
warm=X(1:min(2,numel(X)));
for j=1:numel(warm)
    a=warm{j};warm{j}=a(1:min(6500,size(a,1)),:,1:min(5,size(a,3)));
end
for code=1:4
    replay(warm,ones(length(warm),1),d.g,code,c.margin);
end
clear warm
count=d.g*size(X{1},3)*d.nr;rows=[];seq=0;stamps=strings(16,2);
fprintf('Benchmark %s. Process %d. %d projections in the exhaustive path.\n',name,pid,count)
for h=1:4
    for slot=1:4
        seq=seq+1;k=design(h,slot);
        mark(signal,pid,seq,k);stamps(seq,1)=when();
        t0=cputime;start=tic;
        [v,p,n,ne,sec]=replay(X,d.w,d.g,k,c.margin);
        wall=toc(start);cpu=cputime-t0;stamps(seq,2)=when();
        mark(signal,pid,-1,0)
        rows=[rows;seq h slot k n count n/count ne ne*d.nr/count wall cpu sec v p];
        fprintf('%s round %d order %d %s. Queries %d. Wall %.4f s.\n',name,h,slot,format(k),n,wall)
        fj_csv(path,'runs',rows,'run round order method queries exhaustive fraction unresolved_sites unresolved_fraction seconds cpu_seconds anchor_s coarse_s rank_s extra_s M3 M5 air cp free at3 at5 at_air at_cp at_free')
    end
end
z=load(fullfile(d.dest,'reference.mat'),'Y','t');
sig=fj_key(c,d);assert(isequal(sig.counts,z.t.counts))
best=max(z.Y,[],1);e=max(abs(rows(:,16:20)./best-1),[],2);
for j=1:5
    assert(max(abs(z.Y(rows(:,j+20),j)/best(j)-1))<1e-7)
end
assert(max(e)<1e-7 && maxNumCompThreads==1)
summary=zeros(4,10);direct=rows(rows(:,4)==1,10);
for j=1:4
    I=rows(:,4)==j;u=rows(I,:);s=u(:,10);
    assert(all(u(:,5)==u(1,5))&&all(u(:,8)==u(1,8)))
    summary(j,:)=[j u(1,[5,7,8]) min(s) median(s) max(s) median(direct)/median(s) sum(direct>s) max(e(I))];
end
fj_csv(path,'intervals',table((1:16)',stamps(:,1),stamps(:,2),'VariableNames',{'run','start','finish'}))
fj_csv(path,'methods',table((1:4)',format','VariableNames',{'method','name'}))
fj_csv(path,'summary',summary,'method queries fraction unresolved_sites min_s median_s max_s ratio_of_medians faster_runs error')
fj_json(fullfile(path,'context.json'),struct('study',name,'pid',pid,'matlab',version,'system',computer,'threads',maxNumCompThreads,...
    'preparation_s',prep,'rows',height(rows),'keys',sig.counts,'order',design,'script',fj_hash(fullfile(c.root,'fj_timing.m'))))
end
function [v,p,n,k,s]=replay(X,w,g,code,tol)
if code==1
    a=fj_exhaust(X,g);values=sum(a(:,1:5,:).*reshape(w,1,1,[]),3);
    [v,p]=max(values,[],1);n=size(a,1)*numel(X);k=size(a,1);s=[0 0 0 0];
else
    names=["single","mixed","shape"];y=fj_screen(X,w,g,names(code-1),tol);
    v=y.peak;p=y.locations;n=y.queries;k=numel(y.sites);s=y.time(1:4);
end
end
function mark(f,pid,j,method)
h=fopen(f,'wt');if h<0,error('Cannot write benchmark signal'),end
fprintf(h,'%d,%d,%d\n',pid,j,method);fclose(h);
end
function a=when()
d=datetime('now','TimeZone','local');a=string(d,'yyyy-MM-dd''T''HH:mm:ss.SSSXXX');
end
