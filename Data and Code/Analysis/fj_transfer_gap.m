function fj_transfer_gap(c,selector)
if nargin<2,selector="";end
if selector=="test",analytic();return,end
assert(selector==""||selector=="demo")
demo=selector=="demo";
a="results/mapping/azimuth/256/";b="results/readings/";q="results/mapping/walk/";
if demo
    laws=1;grids=[8 64];splits=3;dest=fullfile(c.record,'transfer','reduced');
    names=["profiles/I18/grid_1024.csv" "profiles/I52/grid_1024.csv"];
    rec=["profiles/I18/records.csv" "profiles/I52/records.csv"];
else
    laws=1:3;grids=[8 16 32 64];splits=16;dest=fullfile(c.out,'mapping','transfer');
    names=["tolprofile/I18.csv" "focus/I52.csv"];rec=["tolprofile/index.csv" "focus/index.csv"];
end
files=[a+"weights.csv" a+"arcs.csv" a+"segment/ends.csv" a+"segment/switch.csv" ...
    a+"I_profiles.csv" a+"D_profiles.csv" "results/studies/T_I/record_values.csv" ...
    b+names b+"profiles/D46/grid_1024.csv" q+"events.csv" q+"lines.csv" ...
    b+rec b+"profiles/D46/records.csv" "results/studies/T_I/records.csv" ...
    "inputs/environment.csv" "parameters.json" "fj_commonarc.m" "fj_transfer_gap.m" ...
    "fj_upper_lines.m" "fj_dilation.m" "fj_codekey.m" "fj_csv.m" "fj_json.m"];
[key,context]=fj_codekey(c,files);
get=@(j)readmatrix(fullfile(c.root,files(j)),'NumHeaderLines',1);
gettab=@(j)readtable(fullfile(c.root,files(j)),'TextType','string');
weights=get(1);arcs=get(2);ends=get(3);switches=get(4);
p=get(5);d=get(6);r=get(7);events=get(11);lines=get(12);
base=gettab(16);env=get(17);
assert(isequal(base.slot,(1:33)')&&all(base.group==ceil(base.slot/3))&&all(base.realization==7+mod(base.slot-1,3)))
assert(all(base.series=="aligned")&&max(abs(base.weight-c.year_blocks*env(base.group,5)/3))<1e-9)
for j=13:15
    z=gettab(j);assert(isequal(z(:,base.Properties.VariableNames),base))
end
assert(isequal(r(:,1),repmat((1:3840)',33,1))&&isequal(r(:,2),repelem((1:33)',3840)))
x=cell(1,3);
for j=1:3
    A=get(7+j);n=size(A,1)/33;
    assert(isequal(A(:,1),repelem((1:33)',n))&&isequal(A(:,2),repmat((0:n-1)'*(360/n),33,1)))
    assert(mod(n,256)==0&&all(isfinite(A),'all')&&size(A,2)==35)
    x{j}=reshape(A(:,3:35),n,33,3,11);
end
clear A
step=360/256;guard=1e-7;pad=2e-9;
C=[];B=[];P=[];F=[];H=[];L=[];W=[];diff=0;
for law=laws
    e=ends(ends(:,1)==law,:);s=switches(law,:);
    assert(isequal(e(:,2),[18;52])&&s(1)==law&&e(2,3)-e(1,4)>1e-5&&s(6)>0)
    assert(isequal(unique(arcs(arcs(:,1)==1&arcs(:,2)==law&arcs(:,8)>0,4)),[18;52]))
    assert(isequal(unique(arcs(arcs(:,1)==2&arcs(:,2)==law&arcs(:,8)>0,4)),46))
    X=zeros(33,2);
    for j=1:2
        u=weights(weights(:,1)==law&weights(:,2)==e(j,2),:);
        assert(isequal(u(:,3),base.slot)&&isequal(u(:,4),base.group)&&all(u(:,5)==0|u(:,5)==1))
        assert(all(sum(reshape(u(:,5),3,11))==1)&&max(abs(u(:,6)-3*base.weight.*u(:,5)))<1e-8)
        X(:,j)=u(:,6);
    end
    [id,iv,~,~]=profiles(p,X,law);[jd,dv,dl,du]=profiles(d,X,law);
    [ok,idx]=ismember(id,jd);assert(all(ok))
    active=unique(ceil(id/256));assert(isequal(active,[13;18;52;53;54]))
    R=reshape(r(:,4+law),3840,33);U=coarse(R,X,law);
    U=U(~ismember(ceil((1:3840)'/64),active),:);assert(size(U,1)==55*64)
    ring=cell(1,3);
    for j=1:3
        sec=[18 52 46];sec=sec(j);h=reduce(x{j},X,law,pad);
        if j<3,ref=iv(ceil(id/256)==sec,:);else,ref=dv(ceil(jd/256)==sec,:);end
        diff=max(diff,max(abs(h.nodes(1:h.n/256:end,:)./ref-1),[],'all'));
        if j<3
            mask=ceil(jd/256)==sec;h.low=dl(mask,:);h.high=du(mask,:);
        end
        ring{j}=h;
    end
    for j=1:2
        if j==1,i0=id;y0=iv;else,i0=jd;y0=dv;end
        sel=mod(i0-1,4)==0;tab=lines(lines(:,1)==law&lines(:,2)==j,:);
        original=tab((i0(sel)-1)/4+1,4:5);
        diff=max(diff,max(abs(y0(sel,:)./original-1),[],'all'));
    end
    assert(diff<1e-8)
    [lo,hi,dlo,dhi]=bracket(ring{1},ring{2});
    assert(lo<=hi&&lo>0&&hi<1&&lo<s(3)&&hi>s(2)&&dlo>pad&&dhi>pad)
    assert(demo||(lo>=s(2)&&hi<=s(3)))
    C=[C;law s(2:3) lo hi hi-lo dlo dhi e(2,3)-e(1,4) ring{1}.n ring{2}.n ring{3}.n];
    for j=1:3
        u=ring{j};
        H=[H;law j u.n numel(u.active) u.anchor u.elim];
    end
    for g=grids
        stride=256/g;rot=0:stride-1;
        if demo,rot=unique([0 floor(stride/2) stride-1]);end
        for ph=rot
            k=(ph+1:stride:size(iv,1))';y=iv(k,:);dd=dv(idx(k),:);
            ids=id(k);sec=ceil(ids/256);J=fj_upper_lines(y);which=J(:,3);
            m=sec(which);trans=find(m(2:end)~=m(1:end-1));
            pref=[law g ph ph*step];extra=inf;
            for j=1:size(J,1)
                z=which(j);q0=J(j,1:2);v=[1-q0;q0];p0=y(z,:)*v;
                gap=min(1-max(U*v,[],1)./p0);extra=min(extra,gap);
                assert(gap>pad&&max(max(y*v,[],1)./p0-1)<1e-10)
                f=mean(v,2);center=y*f;ct=center(z);center(z)=-inf;
                lead=1-max(center)/ct;assert(lead>1e-11)
                P=[P;pref j q0 ids(z) m(j) mod(ids(z)-1,256)*step y(z,:) dd(z,:) gap lead];
                if j<size(J,1)
                    near=find(abs(y*v(:,2)/p0(2)-1)<=1e-11);
                    assert(isequal(sort(near),sort(which(j:j+1))))
                end
            end
            t=-1;side=0;dist=0;
            if numel(trans)==1
                t=J(trans,2);
                if t<lo-2*guard,side=-1;dist=lo-t;elseif t>hi+2*guard,side=1;dist=t-hi;end
            end
            if ph==0
                ev=events(events(:,1)==law&events(:,2)==g&events(:,3)==1&events(:,8)~=events(:,9),:);
                assert(size(ev,1)==1&&abs(ev(5)-t)<1e-10&&side==-1)
            end
            eligible=m(1)==18&&m(end)==52&&numel(trans)==1&&side~=0;
            B=[B;pref m(1) m(end) numel(trans) t side dist extra eligible];
            if ~eligible,continue,end
            if side==-1,w=1;a0=t+guard;a1=lo-guard;else,w=2;a0=hi+guard;a1=t-guard;end
            Y=ring{w};breaks=unique([linspace(a0,a1,splits+1)';J(J(:,1)>a0&J(:,1)<a1,1)]);
            start=size(F,1)+1;
            for j=1:numel(breaks)-1
                tr=breaks(j:j+1)';mid=mean(tr);jj=find(J(:,1)<mid&J(:,2)>mid);
                assert(isscalar(jj));z=which(jj);assert(m(jj)~=e(w,2))
                part=[pref j tr ids(z) e(w,2)];
                [vals,support]=contrast(tr,y(z,:),dd(z,:),Y,ring{3},pad);
                F=[F;part vals];
                W=[W;repmat([law g ph j],numel(support),1) support];
            end
            f=F(start:end,:);assert(f(1,6)==a0&&f(end,7)==a1&&all(f(1:end-1,7)==f(2:end,6)))
            J0=10:2:16;
            limits=[min(f(:,J0),[],1);max(f(:,J0+1),[],1)];
            L=[L;pref side t a0 a1 a1-a0 size(f,1) reshape(limits,1,[])];
        end
    end
end
fj_csv(dest,'brackets',C,'law old_lo old_hi lo hi width lead_left lead_right slope_gap n36 n31 n58')
fj_csv(dest,'pruning',H,'law ring count kept anchor min_exclusion')
fj_csv(dest,'origins',B,'law grid offset angle first last changes switch side distance other_gap eligible')
fj_csv(dest,'pieces',P,'law grid offset angle piece left right id256 section theta I0 I1 D0 D1 other_gap center_gap')
names='static_lo static_hi gain_lo gain_hi loss_grid_lo loss_grid_hi loss_circle_lo loss_circle_hi';
fj_csv(dest,'parts',F,['law grid offset angle bin left right id256 section ' names ...
    ' peak_D_lo peak_D_hi candidate_arcs witness_node min_exclusion'])
fj_csv(dest,'parents',W,'law grid offset bin parent_arc')
fj_csv(dest,'summary',L,['law grid offset angle side switch left right width bins ' names])
outputs=struct('pieces',fj_hash(fullfile(dest,'pieces.csv')),'origins',fj_hash(fullfile(dest,'origins.csv')));
fj_json(fullfile(dest,'record.json'),struct('key',key,'inputs',context,'outputs',outputs,'trim',guard,'padding',pad,...
    'splits',splits,'origins',size(B,1),'bins',size(F,1),'controls',diff))
disp(C(:,1:6));disp(L(L(:,3)==0,[1:2 9 12:14]))
fprintf('%d origins, %d transfer intervals, %d parts. Control discrepancy %.3g.\n',size(B,1),size(L,1),size(F,1),diff)
end

function [id,v,l,u]=profiles(p,X,k)
n=size(p,1)/33;assert(mod(n,256)==0)
q=p(1:n,1:2);assert(isequal(p(:,1:2),repmat(q,33,1))&&isequal(p(:,3),repelem((1:33)',n)))
assert(isequal(q(:,2),repmat((0:255)'*(360/256),n/256,1)))
id=(q(:,1)-1)*256+q(:,2)/(360/256)+1;assert(all(diff(id)>0))
v=reshape(p(:,3+k),n,33)*X;l=reshape(p(:,6+k),n,33)*X;u=reshape(p(:,9+k),n,33)*X;
assert(all(l<=v&v<=u&v>0,'all'))
end

function u=coarse(r,X,k)
j=reshape(1:3840,64,60);f=reshape(j([2:end 1],:),[],1);o=reshape(circshift(j,32,1),[],1);
s=sec(pi/64);e=(s-1)/2;z=fj_dilation(s);if k==3,z=s^3;end
u=(max(r,r(f,:))*(1+e)+r(o,:)*e)*(z/s*(1+1e-10))*X;
end

function b=reduce(A,X,k,pad)
n=size(A,1);v=A(:,:,k,1)*X;
U=reshape(permute(A(:,:,k,8:11),[1 4 2 3]),n*4,33)*X;
[~,anchor]=max(mean(v,2));gap=max(reshape(U./v(anchor,:)-1,n,8),[],2);
active=find(gap>=-pad);elim=-max(gap(gap<-pad));assert(~isempty(elim)&&elim>pad)
z=reshape(active+(0:3)*n,[],1);nodes=unique([active;mod(active,n)+1]);
assert(ismember(anchor,nodes))
b=struct('n',n,'nodes',v,'active',active,'anchor',anchor,'indices',nodes,'elim',elim,'v',v(nodes,:),'u',U(z,:));
end

function [lo,hi,dlo,dhi]=bracket(A,B)
[k0,~]=root(B.u,A.v,2e-8);[~,k1]=root(B.v,A.u,-2e-8);
lo=k0;hi=k1;u=[1-lo;lo];v=[1-hi;hi];
dlo=1-max(B.u*u)/max(A.v*u);dhi=max(B.v*v)/max(A.u*v)-1;
end

function [l,r]=root(A,B,d)
f=@(x)max(A*[1-x;x])-(1-d)*max(B*[1-x;x]);
l=0;r=1;assert(f(l)<0&&f(r)>0)
for j=1:48
    y=(l+r)/2;
    if f(y)<0,l=y;else,r=y;end
end
end

function [vals,parent]=contrast(t,i,d,b,D,pad)
X=[1-t;t];assert(t(2)>t(1))
v=b.v*X;u=b.u*X;
[~,j]=max(mean(v,2));star=v(j,:);top=max(u,[],1);
gap=max(reshape(u./star-1,numel(b.active),8),[],2);
sel=b.active(gap>=-pad);assert(~isempty(sel)&&all(top>=star)&&all(star>0))
discard=-max(gap(gap<-pad));if isempty(discard),discard=1;end
assert(discard>pad)
parent=unique(1+floor((sel-1)*(256/b.n)));assert(all(parent>=1&parent<=256))
L=b.low(parent,:)*X;H=b.high(parent,:)*X;G=i*X;Z=d*X;
den=[max(min(D.v*X,[],2)) max(D.u*X,[],'all')];
assert(den(2)>=den(1)&&den(1)>0)
static=clip([1-max(G./star) 1-min(G./top)],pad);
gain=quotient([min(Z-H,[],'all') max(Z-L,[],'all')],den)+[-pad pad];
grid=clip([1-max(Z)/den(1) 1-min(Z)/den(2)],pad);
circle=clip([1-max(H,[],'all')/den(1) 1-min(L,[],'all')/den(2)],pad);
vals=[static gain grid circle den numel(sel) b.indices(j) discard];
end

function r=clip(a,pad)
r=[max(0,a(1)-pad) min(1,a(2)+pad)];assert(r(2)>=r(1))
end
function r=quotient(a,b)
x=a'./b;r=[min(x,[],'all') max(x,[],'all')];
end

function analytic()
a.v=[2 1];a.u=repmat(a.v,4,1);b.v=[1 2];b.u=repmat(b.v,4,1);
[l,h,u,v]=bracket(a,b);
assert(l<.5&&h>.5&&h-l<1e-7&&min(u,v)>1e-8)
assert(isequal(quotient([-2 1],[2 4]),[-1 .5])&&isequal(quotient([-4 -2],[2 4]),[-2 -.5]))
a.indices=1;a.active=1;a.n=256;a.low=[2 2];a.high=a.low;
D.v=[4 4];D.u=D.v;
[z,r]=contrast([.499 .499999],b.v,[4 4],a,D,2e-9);
assert(r==1&&z(1)>0&&z(2)<.002&&z(3)<.5&&z(4)>.5)
b.indices=1;b.active=1;b.n=256;b.low=[4 4];b.high=b.low;
z=contrast([.500001 .501],a.v,[2 2],b,D,2e-9);
assert(z(1)>0&&z(2)<.002&&z(3)<-.5&&z(4)>-.5)
disp('Exact tie, strict near-optima and both signed contrasts passed.')
end
