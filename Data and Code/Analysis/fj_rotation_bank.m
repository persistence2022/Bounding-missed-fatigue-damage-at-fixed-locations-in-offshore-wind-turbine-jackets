function x=fj_rotation_bank(c)
a="results/mapping/azimuth/256/";b="results/studies/T_";
files=[a+"I_profiles.csv" a+"D_profiles.csv" a+"arcs.csv" ...
   b+"I/record_values.csv" b+"D/record_values.csv" "results/mapping/extra/scores.csv" ...
   "results/readings/profiles/D46/grid_1024.csv" b+"I/records.csv" b+"D/records.csv" ...
   "results/readings/profiles/D46/records.csv" "inputs/environment.csv" "parameters.json" ...
   "fj_dilation.m" "fj_commonarc.m" "fj_rotation_bank.m" "fj_allshares.m" "fj_joint_margin.m" ...
   "fj_ratio_bound.m" "fj_codekey.m" "fj_csv.m" "fj_json.m"];
[key,meta]=fj_codekey(c,files);get=@(j)readmatrix(fullfile(c.root,files(j)),'NumHeaderLines',1);
tab=@(j)readtable(fullfile(c.root,files(j)),'TextType','string');
jobs=tab(8);assert(isequal(jobs,tab(9))&&isequal(jobs.slot,(1:33)')&&all(jobs.group==ceil(jobs.slot/3)))
assert(all(jobs.realization==7+mod(jobs.slot-1,3))&&all(jobs.series=="aligned"))
q=tab(10);assert(isequal(jobs,q(:,jobs.Properties.VariableNames)))
env=get(11);w=3*jobs.weight';assert(max(abs(w'-c.year_blocks*env(jobs.group,5)))<1e-9)
assert(all(w>0)&&abs(sum(w)-3*c.year_blocks)<1e-8)
g=64;N=256;full=60*N;cap=zeros(full,33,3);D=cap;exact=false(full,1);arcs=get(3);
j=reshape(1:60*g,g,60);next=reshape(j([2:g 1],:),[],1);opp=reshape(circshift(j,g/2,1),[],1);
s=sec(pi/g);e=.5*(s-1);z=[fj_dilation(s) fj_dilation(s) s^3]/s;
err=0;
for k=1:2
    v=get(k+3);
    assert(isequal(v(:,1),repmat((1:60*g)',33,1))&&isequal(v(:,2),repelem((1:33)',60*g)))
    R=permute(reshape(v(:,5:7),60*g,33,3),[1 2 3]).*w;
    if k==1
        U=((1+e)*max(R,R(next,:,:))+e*R(opp,:,:)).*reshape(z,1,1,3)*(1+1e-10);
        cap(:,:,:)=repelem(U,4,1,1);cap(1:4:full,:,:)=R;exact(1:4:full)=true;
    else
        D(1:4:full,:,:)=R;
    end
    v=get(k);n=height(v)/33;id=(v(1:n,1)-1)*N+round(v(1:n,2)*N/360)+1;
    assert(all(diff(id)>0)&&all(v(1:n,2)==mod(id-1,N)*360/N))
    assert(isequal(v(:,1:2),repmat(v(1:n,1:2),33,1))&&isequal(v(:,3),repelem((1:33)',n)))
    T=reshape(v(:,4:6),n,33,3).*w;sel=find(mod(id-1,4)==0);
    err=max(err,max(abs(T(sel,:,:)./R((id(sel)-1)/4+1,:,:)-1),[],'all'));
    if k==1,cap(id,:,:)=T;exact(id)=true;else,D(id,:,:)=T;end
end
r=get(6);
for k=1:2
    v=r(r(:,2)==k,:);a=[0;7;8;9;10;11];
    assert(isequal(v(:,1),repelem((1:33)',6))&&isequal(v(:,4),repmat(a,33,1))&&all(v(:,3)==10))
    ix=9*N+a+1;q=reshape(v(:,6:8),6,33,3).*w;sel=[1;3];
    if k==1
        err=max(err,max(abs(q(sel,:,:)./cap(ix(sel),:,:)-1),[],'all'));
        cap(ix,:,:)=q;exact(ix)=true;
    else
        err=max(err,max(abs(q(sel,:,:)./D(ix(sel),:,:)-1),[],'all'));D(ix,:,:)=q;
    end
end
assert(all(cap>0&isfinite(cap),'all')&&all(D(exact,:,:)>0,'all')&&err<1e-8)
m=1024;v=get(7);assert(isequal(v(:,1),repelem((1:33)',m))&&isequal(v(:,2),repmat((0:m-1)'*360/m,33,1)))
h=reshape(v(:,3:35),m,33,3,11).*w;B=cell(3,1);
for k=1:3
    assert(isequal(unique(arcs(arcs(:,1)==2&arcs(:,2)==k&arcs(:,8)==1,4)),46))
    V=h(:,:,k,1);U=reshape(permute(h(:,:,k,8:11),[1 4 2 3]),4*m,33);
    err=max(err,max(abs(V(1:4:m,:)./D(45*N+(1:N),:,k)-1),[],'all'));
    [~,anchor]=max(mean(V,2));L=V(anchor,:);
    sup=@(y)sum(max(reshape(y,[],3,11),[],2),3);
    l=0;r0=1;
    for j=1:42
        t=(l+r0)/2;
        if max(sup(t*U-L))<=0,l=t;else,r0=t;end
    end
    alpha=l-2e-9;assert(alpha>0&&max(sup(alpha*U-L))<0)
    B{k}=struct('v',V,'u',U,'d',L,'node',anchor,'alpha',alpha,'slack',-max(sup(alpha*U-L)));
end
assert(err<1e-8)
x=struct('I',cap,'D',D,'exact',exact,'peak',{B},'key',key,'meta',meta,'control',err);
end
