function [C,ids]=fj_reflection(V,g)
N=size(V,1);assert(mod(g,4)==0&&mod(N,g)==0)
j=(0:N-1)';k=mod(j,g);base=j-k+1;
ids=base+mod([k g/2-k -k g/2+k],g);
L=[1 1 1 1;1 -1 1 -1;1 1 -1 -1;1 -1 -1 1];
C=zeros(N,4,size(V,2));
for law=1:size(V,2)
    W=V(ids+(law-1)*N);
    C(:,:,law)=(W*L)/4;
    err=max(abs(C(:,:,law)*L'-W),[],'all')/max(realmin,max(abs(W),[],'all'));
    assert(err<1e-12)
end
end
