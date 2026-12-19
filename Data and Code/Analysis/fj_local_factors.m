function summary=fj_local_factors(root,out,mode)
if nargin<3,mode="full";end
mode=string(mode);
assert(ismember(mode,["smoke","full"]))
assert(~isfolder(out)&&~isfile(out),'Choose a new output folder')
[ok,msg]=mkdir(out);assert(ok,'%s',msg)
root=string(root);out=string(out);
inp=fullfile(root,"Analysis","inputs");
r=fullfile(root,"Supplement","results");
u=fullfile(r,"readings");
F=fj_section(inp);n=1024;
assert(isequal(F.tab([18 52 46],2:3),[6 36;22 31;14 58]))
t=readtable(fullfile(r,'studies','T_I','records.csv'),'TextType','string');
assert(isequal(t,readtable(fullfile(r,'studies','T_D','records.csv'),'TextType','string')))
w=t.weight;
assert(isequal(t.group,repelem((1:11)',3))&&isequal(t.realization,repmat((7:9)',11,1)))
assert(abs(sum(w)-52560)<1e-7&&isequal(w,repelem(w(1:3:end),3)))
ix=51*64+(1:64);
ref=zeros(3840,2);maps=["T_I" "T_D"];
for k=1:2
    a=readmatrix(fullfile(r,'studies',maps(k),'fixed.csv'),'NumHeaderLines',1);
    assert(isequal(a(:,1),(1:3840)'));ref(:,k)=a(:,4);
end
tmp=ref;tmp(ix,:)=-inf;[anchor,other]=max(tmp,[],1);
assert(isequal(other,[1152 2914]))
cal=1+(0:64)*0.004/64;
detail=[1.001 1.002 1.00265 1.00266 1.003 1.0031 1.00315 1.0032 1.004];
gains=unique(round([cal detail],9));ng=length(gains);
assert(all(ismember(round(cal,9),gains)))
sites=readmatrix(fullfile(u,'frontier','sites.csv'),'NumHeaderLines',1);
sites=sites(sites(:,1)==5,:);
assert(isequal(sites(:,2:3),[18 1015;52 880;52 906;52 931;46 522])&&all(sites(:,4)==(sites(:,3)-1)*360/n))
pt=sites(2:4,3)';
s=readmatrix(fullfile(u,'frontier','frontier.csv'),'NumHeaderLines',1);
base=s(5,2);ceiling=s(4,3);
assert(ceiling<.999&&base>.999)
keys=["I18" "I52" "D46" "D52"];
e=readmatrix(fullfile(u,'design_1024','enclosures.csv'),'NumHeaderLines',1);
e=e(e(:,2)==1,:);
assert(isequal(e(:,1),(1:4)') && all(e(:,3)==n))
for k=1:4
    a=readmatrix(fullfile(u,'profiles',keys(k),'grid_1024.csv'),'NumHeaderLines',1);
    assert(isequal(a(:,1),repelem((1:33)',n)) && isequal(a(:,2),repmat((0:n-1)'*360/n,33,1)))
    X=reshape(a(:,3:end),n,33,3,11);
    val=X(:,:,1,1)*w;upper=zeros(n,4);
    for j=1:4,upper(:,j)=X(:,:,1,j+7)*w;end
    cap=min(max(upper,[],2),X(:,:,1,3)*w);
    assert(all(val<=cap+1e-10)&&abs(max(val)-e(k,7))<1e-10&&abs(max(cap)-e(k,9))<1e-9)
    switch k
        case 1
            B36=X(sites(1,3),:,:,1);
        case 2
            check=X(:,:,:,1);
        case 3
            B58=X(sites(5,3),:,:,1);
        case 4
            checkD=X(1:n/64:n,:,:,1);
            for l=1:3
                ZZ=reshape(permute(X(:,:,l,8:11),[1 4 2 3]),[],33);
                dynamic(l)=fj_share_score(B58(1,:,l).*w',ZZ.*w')/max(gains)^5;
            end
    end
end
fprintf('M58 over amplified dynamic M31 by curve %.9g %.9g %.9g\n',dynamic)
assert(all(dynamic>.999))
if mode=="smoke"
    a=fj_binary(fullfile(inp,'response','aligned',t.record(1),'base.outb'),F,false);
    [y,S]=fj_direct(a.I*F.He(:,:,52)',n);
    assert(max(abs(y(:,3:5)./reshape(check(:,1,:),n,3)-1),[],'all')<1e-9)
    [v,~,~,~,j]=fj_commonarc(S,n);
    assert(max(abs(y(:,3:5)./reshape(v,n,3)-1),[],'all')<1e-9)
    summary=struct('arcs',size(j,1),'dynamic',dynamic);
    return
end
U=zeros(n,33,3,4,ng);V=zeros(n,33,3,ng);H=zeros(n,ng);Q=zeros(64,2,ng);
rawerror=0;miderror=0;rescore=0;calls=0;midcalls=0;
spec=cell(33,64);dsp=cell(33,64);mid=unique([1:29:n 890:907 n]);
sel=1:n/64:n;
for k=1:33
    raw=fj_binary(fullfile(inp,'response','aligned',t.record(k),'base.outb'),F,false);
    assert(size(raw.X,1)==60001)
    x=raw.I*F.He(:,:,52)';xd=raw.X(:,:,52);clear raw
    [y,S]=fj_direct(x,n);[yd,Sd]=fj_direct(xd,64);
    calls=calls+n+64;
    rawerror=max([rawerror,max(abs(y(:,3:5)./reshape(check(:,k,:),n,3)-1),[],'all'),max(abs(yd(:,3:5)./reshape(checkD(:,k,:),64,3)-1),[],'all')]);
    assert(rawerror<1e-8)
    for h=1:64
        spec{k,h}=[S{sel(h)}(:,1) w(k)*S{sel(h)}(:,2)];
        dsp{k,h}=[Sd{h}(:,1) w(k)*Sd{h}(:,2)];
    end
    for i=1:ng
        g=gains(i);W=S;
        if g~=1
            for h=1:n,W{h}(:,1)=S{h}(:,1)*g;end
        end
        [v,lo,hi,cl,j]=fj_commonarc(W,n);
        V(:,k,:,i)=v;U(:,k,:,:,i)=j;
        H(:,i)=H(:,i)+w(k)*hi(:,1,1);
        Q(:,1,i)=Q(:,1,i)+w(k)*v(sel,1,1);
        if ismember(g,[1.003 1.0032])
            y2=fj_direct(x*g,n*2,2*mid);midcalls=midcalls+numel(mid);
            for ell=1:3
                up=reshape(j(mid,1,ell,:),numel(mid),4);
                down=reshape(cl(mid,1,ell,:),numel(mid),4);
                miderror=max([miderror; y2(:,ell+2)-min([up(:,2),up(:,4),hi(mid,1,ell)],[],2);max([down(:,2),down(:,4),lo(mid,1,ell)],[],2)-y2(:,ell+2)]);
            end
            assert(miderror<1e-12)
        end
        if g==1.003
            is=fj_direct(x*g,64);ds=fj_direct(xd*g,64);calls=calls+128;
            rescore=max(rescore,max(abs(is(:,3:5)./reshape(v(sel,1,:),64,3)-1),[],'all'));
            for h=1:64
                cost=air(dsp{k,h},g)/w(k);
                rescore=max(rescore,abs(ds(h,3)/cost-1));
            end
        end
    end
    assert(rescore<1e-8)
    fprintf('Scored aligned record %d of 33\n',k)
end
rainA=vertcat(spec{:,57});
tie=fzero(@(g)air(rainA,g)-anchor(1),[1 1.003]);
at=zeros(64,2);grid=zeros(ng,12);bounds=zeros(ng,10);
for h=1:64
    a=vertcat(spec{:,h});d=vertcat(dsp{:,h});
    at(h,:)=[air(a,tie) air(d,tie)];
    for i=1:ng,Q(h,2,i)=air(d,gains(i));end
end
[best,where]=max(at(:,1));
assert(where==57&&abs(best-anchor(1))<1e-10)
assert(max(abs(Q(:,:,1)./ref(ix,:)-1),[],'all')<1e-9)
for i=1:ng
    g=gains(i);
    a=ref;a(ix,:)=Q(:,:,i);
    [peak,id]=max(a,[],1);
    loss=100*(1-a(id(1),2)/peak(2));
    [top,loc]=max(Q(:,1,i));
    assert(id(2)==other(2)&&loc==57)
    grid(i,:)=[g 100*(g-1) id(1) peak(1) id(2) peak(2) a(id(1),2) loss top anchor(1) top-anchor(1) a(ix(loc),2)];
    [lb,j]=max(V(:,:,1,i)*w);
    cap=reshape(reshape(permute(U(:,:,1,:,i),[1 4 2 3]),4*n,33)*w,n,4);
    ub=max(min(max(cap,[],2),H(:,i)));
    assert(ub>=lb)
    bounds(i,:)=[g lb ub (j-1)*360/n e(1,7) e(1,9) lb-e(1,9) ub-e(1,7) g^5*e(4,9) e(3,7)];
end
assert(all(bounds(:,9)<bounds(:,10)))
assert(abs(bounds(1,2)-e(2,7))<1e-9&&abs(bounds(1,3)-e(2,9))<1e-9)
assert(all(diff(bounds(:,2))>0)&&bounds(gains==1.0031,8)<0&&bounds(gains==1.003125,7)>0)
fj_csv(out,"grid",grid,'gain increase_pct static_point static_peak dynamic_point dynamic_peak dynamic_at_static loss_pct static_M31 static_M36 difference dynamic_at_M31_315')
fj_csv(out,"continuous",bounds,'gain M31_lower M31_upper M31_deg M36_lower M36_upper gap_min gap_max dynamic_M31_upper dynamic_M58_lower')
fj_csv(out,"tie",[tie 100*(tie-1) best anchor(1) 100*(1-[ref(other(1),2) at(where,2)]/anchor(2))],'gain increase_pct static_M31 static_M36 loss_M36_pct loss_M31_pct')
save(fullfile(out,'integrals.mat'),'cal','gains','B36','pt','w','U','V','base','dynamic','-v7.3');
chains=band_test(cal,gains,B36,pt,w,U,V,base,dynamic,out);
mesh=[1 2 4 8 16 32 64];
reduction=zeros(numel(mesh),5);
for jj=1:numel(mesh)
    count=mesh(jj);
    if count<64
        piece=band_test(cal(1:64/count:end),gains,B36,pt,w,U,V,base,dynamic,"");
    else
        piece=chains;
    end
    [best,which]=min(piece(:,end));
    reduction(jj,:)=[count 0.4/count best 1e4*(1-best) piece(which,3)];
end
fj_csv(out,"subdivision",reduction,'intervals increment_pct lower loss_bp law')
summary=struct('baseline',base,'four_upper',ceiling,'five_lower',min(chains(:,end)),'tie_pct',100*(tie-1),'max_relative_baseline_difference',rawerror,'max_recount_difference',rescore,'max_midpoint_violation',miderror,'direct_counts',calls,'midpoints',midcalls);
assert(summary.five_lower>.999&&summary.four_upper<.999)
disp(summary)
end
function y=air(v,g)
u=g*v(:,1);
y=v(:,2)'*min(u.^3/10^12.48,u.^5/10^16.13);
end
function rows=band_test(cal,gains,B36,pt,w,U,V,base,dynamic,out)
n=size(U,1);count=numel(cal)-1;rows=zeros(3*count,12);
certificate=cell(3*count,1);
for j=1:count
    a=round(cal(j),9);b=round(cal(j+1),9);i=find(gains==a);
    assert(isscalar(i))
    h=b/a;
    for l=1:3
        k=(j-1)*3+l;
        Z=reshape(permute(U(:,:,l,:,i),[1 4 2 3]),4*n,33).*w';
        B=[B36(1,:,l)/h^3;V(pt,:,l,i)].*w';
        s=zeros(size(Z,1),4);
        for m=1:4,s(:,m)=fj_share_ratio(B(m,:),Z);end
        lo=max(s,[],2);
        ids=find(lo<.99992);
        detail=zeros(numel(ids),8);
        for m=1:numel(ids)
            ix=ids(m);
            [lb,q,ub]=fj_place_mix(B,Z(ix,:));
            assert(lb<=ub+1e-10&&ub-lb<1e-7&&min(q)>=0&&abs(sum(q)-1)<1e-10)
            lo(ix)=max(lo(ix),lb);
            detail(m,:)=[mod(ix-1,n)+1 ceil(ix/n) lb ub q'];
        end
        certificate{k}=[repmat([a b l],numel(ids),1) detail];
        [val,index]=min(lo);
        lower=val/h^2-2e-9;
        rows(k,:)=[a b l 4*n numel(ids) mod(index-1,n)+1 ceil(index/n) val lower dynamic(l) base min([lower,dynamic(l),base])];
    end
    if mod(j,8)==0,fprintf('Gain interval %d of %d, minimum %.10f\n',j,count,min(rows(1:k,end)));end
end
if strlength(out)==0,return,end
fj_csv(out,"retention",rows,'start_gain end_gain law corners mixed arc corner weighted_ratio static_lower dynamic_ratio baseline_lower joint_lower')
fj_csv(out,"mixtures",vertcat(certificate{:}),'start_gain end_gain law arc corner lower upper M36 M31_1 M31_2 M31_3')
end
