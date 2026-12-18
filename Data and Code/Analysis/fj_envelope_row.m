function [Z,test]=fj_envelope_row(X,base,n)
levels=base*2.^(0:round(log2(n/base)));assert(levels(end)==n)
[Q,S]=fj_direct(X,n);Z=cell(numel(levels),1);
if size(X,1)<1200,r=1:n;else,r=unique([1:13:n n]);end
Y=fj_direct(X,2*n,2*r);test=zeros(numel(levels),9);
for k=1:numel(levels)
    g=levels(k);step=n/g;idx=(1:step:n)';
    [V,L,H,P,U]=fj_commonarc(S(idx),g);
    v=reshape(V,g,3);l=reshape(L,g,3);u=reshape(H,g,3);
    j=ceil(r/step);z=Y(:,3:5);
    b=2*pi/g;t=(r(:)-.5-(j(:)-1)*step)*(2*pi/n);
    frac=sin(min(t,b-t))/sin(b)*2*cos(b/2);rev=double(t>b/2);
    assert(all(frac>=-1e-12&frac<=1+1e-12))
    P=reshape(P,g,3,4);U=reshape(U,g,3,4);
    ac=blended(P,j,rev,frac);bc=blended(U,j,rev,frac);
    c=abs(v-Q(idx,3:5))./max(Q(idx,3:5),1e-30);
    scale=max(max(v,[],1),1e-30);
    test(k,:)=[g numel(idx) numel(r) max(c,[],'all') ...
        min((z-l(j,:))./scale,[],'all') min((u(j,:)-z)./scale,[],'all') ...
        min((z-ac)./scale,[],'all') min((bc-z)./scale,[],'all') max(max(U,[],3)-min(P,[],3),[],'all')];
    assert(test(k,4)<1e-8&&min(test(k,5:8))>=-1e-12)
    Z{k}=[v l u reshape(P,g,12) reshape(U,g,12)];
end
end
function a=blended(t,j,rev,frac)
A=reshape(t,[],3,4);a=zeros(numel(j),3);
for d=0:1
    r=rev==d;f=frac(r);
    a(r,:)=(1-f).*A(j(r),:,1+2*d)+f.*A(j(r),:,2+2*d);
end
end
