function a=fj_smoke(fpath,out)
if ~isfolder(out),mkdir(out);end
rng0=rng;reset=onCleanup(@()rng(rng0));rng(20261214,'twister')
here=fileparts(mfilename('fullpath'));inp=fullfile(here,'inputs');
tic1=tic;
[q,s]=fj_range([0;4;0]);assert(isequal(q(1:2),[64,1024])&&q(7)==1 && q(8)==8)
assert(max(abs(fj_kernel(s,[1,16,25])-[64,1024,1024]))==0)
[~,L,~,U]=fj_game([4 1;1 4]/3);assert(abs(L-5/6)+abs(U-L)<1e-8)
[~,L2,~,U2]=fj_game([4 1;1 4]/2);assert(abs(L2-1.25)+abs(U2-L2)<1e-8)
v=randn(120,3,4);[bd,~,b1]=fj_arc(v,64,4);[v1,t1]=fj_direct(v,64);
assert(all(v1(:,1:2)<=bd.*(1+1e-8),'all'))
z=linspace(0,50,700);
r=b1{2}(:,1);w=b1{2}(:,2);
kd=max(abs(fj_kernel(b1{2},z)-(w.*r.^3)'*min(r.^2,z)));
assert(kd<1e-8)
fprintf('Module checks completed. Kernel difference %.5g\n',kd)
f=fj_section(inp);
r=fj_binary(fpath,f,true);
direct=r.X;
stat=reshape(r.I*reshape(permute(f.He,[2 1 3]),6,[]),size(r.I,1),3,[]);
a=struct('version',version,'signal',ver('signal'),'opt',ver('optim'),'kernel',kd,...
    'power',max(v1(:,1:2)./bd,[],'all'),'entries',numel(t1),'balance',f.balance,'mixture',f.mixErr,'passed',false);
write=cell(2,1);rows=zeros(2,6);
for mode=1:2
    X=direct;if mode==2,X=stat;end
    [bounds,m,w,ids]=fj_arc(X,16,4);
    [~,j]=max(m(:,3));s=w{j};
    Z=bounds(:,2)./bounds(:,1);
    F=fj_kernel(s,Z);
    drop=F>bounds(:,2)*(1+2e-8);drop(ids)=false;
    keep=setdiff(find(~drop),ids);
    nominal=zeros(size(bounds,1),10);nominal(ids,:)=m;
    nominal(keep,:)=fj_direct(X,16,keep);
    [q,b]=fj_direct(X,16);
    diff=max(abs(nominal(~drop,1:5)./q(~drop,1:5)-1),[],'all');
    power=max(q(:,1:2)./bounds,[],'all');
    assert(power<=1+1e-8&&diff<1e-8)
    assert(all(q(:,3:5)<=max(nominal(:,3:5),[],1)*(1+1e-8),'all'))
    check=0;
    for v=find(drop)'
        z=b{v}(:,1).^2;
        check=max(check,max(fj_kernel(b{v},z)./fj_kernel(s,z)));
    end
    assert(check<1)
    write{mode}=array2table([(1:size(q,1))',q(:,1:5),bounds,double(drop)],...
        'VariableNames',{'id','third','fifth','air','cp','free','upper3','upper5','excluded'});
    writetable(write{mode},fullfile(out,"short_"+mode+".csv"))
    rows(mode,:)=[mode,nnz(drop),numel(keep)+numel(ids),power,diff,check];
    fprintf('Short chain %d. Excluded %d, retained %d, power %.12g, maximum ratio %.12g\n',rows(mode,[1 2 3 4 6]))
end
a.wall=toc(tic1);a.metrics=rows;a.passed=true;
fid=fopen(fullfile(out,'small.json'),'wt','n','UTF-8');fprintf(fid,'%s',jsonencode(a,'PrettyPrint',true));fclose(fid);
end
