function E=fj_curve(S,Q,w,which)
if nargin<4,which=(1:size(Q,1))';end
which=unique(which(:));w=w(:);assert(numel(w)==size(S,2))
A=sum(Q(which,1:5,:).*reshape(w,1,1,[]),3);
assert(all(isfinite(A),'all'))
[~,j]=max(A(:,1:4),[],1);pool=which(unique(j(:)));
assert(max(A(:,1))>0)
pos=A(:,1)>0;z=A(pos,2)./A(pos,1);upper=A(pos,2);score=zeros(size(z));
for h=1:numel(pool)
    b=fj_annual_bank(S(pool(h),:),w);
    score=max(score,fj_get(b,z)./upper);
end
loc=which(pos);ids=loc(score<=1+2e-8);
n=numel(ids);bank=cell(n,1);V=cell(n,1);
for i=1:n
    b=fj_annual_bank(S(ids(i),:),w);bank{i}=b;
    V{i}=struct('x',[0;b.z],'y',[0;fj_get(b,b.z)],'id',repmat(ids(i),1+length(b.z),1));
end
while numel(V)>1
    h=1;
    for k=1:2:numel(V)
        if k<numel(V),V{h}=fj_union(V{k},V{k+1});else,V{h}=V{k};end
        h=h+1;
    end
    V=V(1:h-1);
end
E=V{1};ix=find([true;diff(E.id)~=0]);active=E.id(ix);left=E.x(ix);
E.pieces=[left,[left(2:end);Inf],active];
near=zeros(n,4);maxerr=0;
for i=1:n
    b=bank{i};kn=union(b.z,left(2:end));fy=fj_get(b,kn);fy0=fj_eval(E,kn);
    [v,k]=max(fy./fy0);near(i,:)=[ids(i) v kn(k) sum(abs(fy-fy0)<=1e-10*fy0)];
    maxerr=max(maxerr,v-1);
end
assert(maxerr<1e-8 && all(diff(E.x)>0))
E.touch=near;E.possible=near(near(:,2)>=1-1e-10,1);
E.initial=length(which);E.probed=n;E.maxerr=maxerr;
E.m3=E.y(2)/E.x(2);E.m5=E.y(end);
assert(abs(E.m3/max(A(:,1))-1)<1e-7 && abs(E.m5/max(A(:,2))-1)<1e-7)
end
