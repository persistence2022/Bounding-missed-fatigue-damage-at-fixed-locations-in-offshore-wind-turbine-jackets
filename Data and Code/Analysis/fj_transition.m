function fj_transition(c,selector)
if nargin<2,selector="";end
if selector=="test"
    H=[2 2 2 2;1 3 1 3;3 1 3 1;1 1 1 1];
    A=band(H,1,[0 .4 .9 1]');assert(all(A(:,2)==.5 & A(:,3)==.5))
    K=cell(8,2);
    for i=1:8
        for j=1:2
            [~,K{i,j}]=fj_range([0;3+j+cosd(45*i);0;1+.2*sind(45*i);0]);
        end
    end
    [a,u]=limits(K,[.3;.7],[.41;.59],[3;60]);
    for j=1:8
        t=fullcurve(K(j,:),[3;60]);assert(abs(a(j)-t*[.3*.41;.7*.41;.3*.59;.7*.59])<1e-9)
    end
    assert(all(u>=a*(1-1e-10)))
    fprintf('Exposure band and two-knee angular bounds passed.\n');return
end
[S,~,d,G]=fj_restore(c,"R_D");root=fullfile(d.dest,'product');p=3392;
E=readmatrix(fullfile(root,'exposure.csv'),'NumHeaderLines',1);
L=readmatrix(fullfile(root,'law.csv'),'NumHeaderLines',1);
E=E(E(:,1)==p,:);L=L(L(:,1)==p,:);
assert(isequal(E(:,2),[2;11]) && size(L,1)==2 && all(diff(L(:,2))>0))
w=E(:,3);z=L(:,2);h=L(:,3);r=E(:,2);
out=fullfile(root,'slice');S=S(:,r);H=fullcurve(S,z);id=G.active;
B=band(H(id,:),find(id==p),unique([(0:.0001:1)';h(1)]));
for k=[4 5],m=B(:,k)>0;B(m,k)=id(B(m,k));end
fj_csv(out,"band",B,'low_knee_weight minimum_first_record maximum_first_record lower_opponent upper_opponent feasible')
Y=H(:,1:2)*h(1)+H(:,3:4)*h(2);
J=setdiff(id,p);[q,lo,pi0,hi]=fj_game((Y(J,:)./Y(p,:))');
w2=pi0./Y(p,:)';w2=w2/sum(w2);
v=Y*w2;runner=v(p);v(p)=0;
assert(max(v)/runner<=hi+1e-8 && lo<=hi+1e-9)
assert(max(abs([lo,hi]-max(v)/runner))<1e-8)
fj_csv(out,"competing",[J(q>0) q(q>0)],'position coefficient')
fj_csv(out,"terms",[(1:size(H,1))' H double(ismember((1:size(H,1))',id))],...
    'position low_record2 low_record11 high_record2 high_record11 eligible')
weights=[w w2];cases=[];grid=[];check=[];guard=[];gmax=0;
for j=1:2
    score=Y*weights(:,j);top=score(p);score(p)=0;[peak,which]=max(score);
    cases=[cases;j h' z' weights(:,j)' top which peak/top];
end
assert(all(cases(:,10)<1-c.margin))
fj_csv(out,'settings',cases,'case_id first_hinge second_hinge z1 z2 first_record second_record peak runner runner_ratio')
if selector=="short",return,end
X=cell(2,1);geom=fj_section(c.data);
for j=1:2,tmp=fj_binary(d.files(r(j)),geom,false);X{j}=tmp.X;end
clear tmp
best=cases(:,8)';cut=2e-5;maxGrid=2048;
for e=1:60
    g=64;ii=(e-1)*g+(1:g);K=S(ii,:);audit=zeros(1,2);
    while true
        val=zeros(g,2);ub=val;
        for j=1:2
            [val(:,j),ub(:,j)]=limits(K,weights(:,j),h,z);
            if g==64
                assert(max(abs(val(:,j)./(Y(ii,:)*weights(:,j))-1))<1e-9)
            else
                audit(j)=max(audit(j),max(val(2:2:end,j)./prev(:,j)));
            end
            [m,where]=max(val(:,j));
            check=[check;j e g m (where-1)*360/g max(ub(:,j)) audit(j)];
        end
        best=max(best,max(val,[],1));gmax=max(gmax,g);
        grid=[grid;repmat([e g],g,1),(0:g-1)'*360/g,val,ub];
        if all(max(ub,[],1)<=best*(1+cut)) || g>=maxGrid,break,end
        W=cell(2*g,2);W(1:2:end,:)=K;prev=ub;
        for j=1:2
            [~,v]=fj_direct(X{j}(:,:,e),2*g,2:2:2*g);
            W(2:2:end,j)=v(:);
        end
        K=W;g=g*2;
    end
    assert(all(audit<=1+1e-8));
    for j=1:2
        [v,k]=max(val(:,j));guard=[guard;j e g v (k-1)*360/g max(ub(:,j))];
    end
    if g>64,fprintf('Exposure slice. End %d. Grid %d.\n',e,g);end
end
fj_csv(out,'levels',check,'case_id section grid maximum angle_deg upper max_midpoint_ratio')
fj_csv(out,'sections',guard,'case_id section grid maximum angle_deg upper')
fj_csv(out,'angles',grid,'section grid angle_deg first second upper_first upper_second')
position=[];intervals=[];
for j=1:2
    U=guard(guard(:,1)==j,:);[m,k]=max(U(:,4));hi=max(U(:,6));test=find(U(:,6)>=m);
    position=[position;j k m U(k,5) hi hi/m-1 numel(test) max(U(setdiff(1:60,k),6))/m];
    for e=reshape(test,1,[])
        use=grid(:,1)==e & grid(:,2)==U(e,3) & grid(:,5+j)>=m;
        intervals=[intervals;repmat(j,sum(use),1) grid(use,1:3) grid(use,3)+360/U(e,3) grid(use,5+j)];
    end
end
fj_csv(out,'global',position,'case_id section lower angle_deg upper relative_gap possible_ends other_upper_ratio')
fj_csv(out,'intervals',intervals,'case_id section grid from_deg to_deg upper')
fprintf('Two-hinge example. Largest grid %d. Global relative gaps %.6g %.6g.\n',gmax,position(:,6))
end
function H=fullcurve(S,z)
H=zeros(size(S,1),4);
for i=1:size(S,1)
    for r=1:2
        H(i,[r r+2])=fj_law(S{i,r},z)';
    end
end
end
function B=band(H,j,X)
M=H(j,:)-H;M(j,:)=0;n=numel(X);
L=nan(n,1);U=L;a=L;b=L;possible=L;
for k=1:n
    x=X(k);A=x*M(:,1:2)+(1-x)*M(:,3:4);
    diff0=A(:,1)-A(:,2);p=find(diff0>0);q=find(diff0<0);
    [L(k),r]=max([0;-A(p,2)./diff0(p)]);c=[0;p];a(k)=c(r);
    [U(k),r]=min([1;-A(q,2)./diff0(q)]);c=[0;q];b(k)=c(r);
    possible(k)=L(k)<=U(k)&&all(A(diff0==0,2)>=0);
end
B=[X L U a b possible];
end
function [a,u]=limits(S,w,h,z)
a=zeros(size(S,1),1);u=a;air=10^3.65;
for k=1:2
    scale=sqrt(air/z(k));T=cell(size(S));
    for j=1:numel(S),T{j}=[S{j}(:,1)*scale S{j}(:,2)];end
    [bound,v]=fj_sector(T,w);
    f=h(k)*10^16.13/scale^5;
    a=a+f*v(:,1);u=u+f*bound(:,1);
end
end
