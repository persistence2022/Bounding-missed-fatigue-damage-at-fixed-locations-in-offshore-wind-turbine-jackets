function fj_crossing(c,selector)
if nargin<2,selector="";end
if selector=="test",test(fullfile(c.record,'analytic','crossing'));return,end
n=256;if selector=="demo",n=64;c.out=fullfile(c.record,'pilot');end
if selector=="double",n=512;elseif selector=="dense",n=1024;end
root=fullfile(c.out,'mapping','azimuth',string(n));dest=fullfile(root,'segment');
read0=@(f)readmatrix(fullfile(root,string(f)+".csv"),'NumHeaderLines',1);
A=read0("arcs");W=read0("weights");J=read0("witness");
I=read0("I_profiles");D=read0("D_profiles");m=max(I(:,3));assert(max(D(:,3))==m)
out=[];saved=[];summary=[];discard=[];sample=[];
for law=1:3
    st=J(J(:,1)==law,:);summary=[summary;law size(st,1) min(st(:,7))];
    if size(st,1)~=2,continue,end
    ends=st(:,2);assert(all(st(:,7)>1e-7))
    X=zeros(m,2);for k=1:2,X(:,k)=W(W(:,1)==law&W(:,2)==ends(k),6);end
    [a,iv,il,iu]=get(I,m,n,A,1,law);
    [d,dv,dl,du]=get(D,m,n,A,2,law);
    [ok,idx]=ismember(a(:,3),d(:,3));assert(all(ok))
    mask=a(:,8)>0;target=d(:,8)>0;
    win=cell(2,1);endscore=cell(2,1);cap=cell(2,1);slopes=zeros(2,2);
    for k=1:2
        r=find(mask & a(:,4)==ends(k));win{k}=r;
        endpoint=unique([r;next(r,n)]);endscore{k}=iv(endpoint,:)*X;cap{k}=iu(r,:)*X;
        slopes(k,:)=slope(il(r,:),iu(r,:),X(:,2)-X(:,1));
    end
    scale=max([cap{1}(:);cap{2}(:)]);guard=scale*1e-7;
    assert(slopes(2,1)-slopes(1,2)>guard && all(isfinite(slopes),'all'))
    [lo,hi]=bracket(endscore,cap,guard);
    assert(0<lo && lo<=hi && hi<1)
    s=[1-lo 1-hi;lo hi];W0=X*s;
    u=min(dv*W0,[],2);loD=max(u);hiD=max(du(target,:)*W0,[],'all');
    assert(hiD>=loD && loD>0)
    P=iv*W0;loss=zeros(2,2);num=zeros(2,1);
    for k=1:2
        r=win{k};U=iu(r,:)*W0;gap=zeros(length(r),1);
        for h=1:numel(r)
            gap(h)=min(max(U(h,:)-P,[],2))/scale;
        end
        ok=gap>=-1e-7;assert(any(ok))
        discard=[discard;repmat(law,length(r),1) a(r,3:5) gap ok];
        t=idx(r(ok));num(k)=length(t);
        low=min(dl(t,:)*W0,[],'all');high=max(du(t,:)*W0,[],'all');
        loss(k,:)=[max(0,1-high/loD-1e-10) min(1,1-low/hiD+1e-10)];
        out=[out;law ends(k) slopes(k,:) lo hi num(k) loD hiD low high loss(k,:)];
    end
    width=slopes(2,1)-slopes(1,2);
    saved=[saved;law lo hi hi-lo width loss(1,1)-loss(2,2) loss(1,2)-loss(2,1)];
    for t=unique([0:.01:1 lo hi linspace((lo+hi)/2-.018,(lo+hi)/2+.018,181)])
        if t<0||t>1,continue,end
        x=[1-t;t];u=max(endscore{1}*x);v=max(cap{1}*x);w=max(endscore{2}*x);y=max(cap{2}*x);
        sample=[sample;law t u v w y w-v y-u];
    end
end
fj_csv(dest,'scope',summary,'law ends smallest_witness_lead')
if ~isempty(out)
    fj_csv(dest,'ends',out,'law section slope_low slope_high left right arcs peak_min peak_max chosen_min chosen_max loss_low loss_high')
    fj_csv(dest,'switch',saved,'law left right span increase_min jump_min jump_max')
    fj_csv(dest,'arcs',discard,'law grid_id section start_deg margin retained')
    fj_csv(dest,'profiles',sample,'law fraction first_low first_high second_low second_high difference_low difference_high')
    disp(saved)
end
end

function [a,v,l,u]=get(z,m,n,A,path,law)
a=A(A(:,1)==path & A(:,2)==law,:);
assert(isequal(z(:,1:2),repmat(a(:,4:5),m,1)) && mod(size(a,1),n)==0)
v=reshape(z(:,3+law),[],m);l=reshape(z(:,6+law),[],m);u=reshape(z(:,9+law),[],m);
end
function r=next(k,n)
r=k+1-(mod(k,n)==0)*n;
end
function y=slope(L,U,x)
p=max(x,0);q=min(x,0);y=[min(L*p+U*q) max(U*p+L*q)];
end
function [lo,hi]=bracket(V,H,g)
lo=root(H{2},V{1},g,1);hi=root(V{2},H{1},-g,2);
end
function x=root(F,G,d,j)
a=0;b=1;
assert(max(F(:,1))-max(G(:,1))+d<0 && max(F(:,2))-max(G(:,2))+d>0)
for k=1:48
    t=(a+b)*.5;w=[1-t;t];
    if max(F*w)-max(G*w)+d<0,a=t;else,b=t;end
end
z=[a b];x=z(j);
end
function test(out)
V={[4 1;3 1.7],[1 4;2 2.6]};H={V{1}+.02,V{2}+.02};
[lo,hi]=bracket(V,H,1e-7);
assert(lo<.5 && hi>.5 && hi-lo<.01)
a=slope(V{1},H{1},[-1;1]);b=slope(V{2},H{2},[-1;1]);
assert(a(2)<0 && b(1)>0)
fj_csv(out,'analytic',[lo hi a b],'left right min1 max1 min2 max2')
end
