function [B,M,spectra,ids]=fj_arc(X,g,n)
nsec=size(X,3);step=g/n;
assert(size(X,2)==3 && mod(g,n)==0 && n>=4 && mod(n,2)==0)
a=(0:n-1)*360/n;U=[ones(1,n);cosd(a);sind(a)];
ids=1:step:nsec*g;M=zeros(nsec*n,10);spectra=cell(1,nsec*n);
for j=1:nsec
    d=X(:,:,j)*U;
    for l=1:n
        i=(j-1)*n+l;[M(i,:),spectra{i}]=fj_range(d(:,l));
    end
end
B=zeros(nsec*g,2);
for k=1:2
    v=fj_powers(reshape(M(:,k),n,nsec)',2*k+1,g);
    B(:,k)=reshape(v',[],1);
end
B(ids,:)=M(:,1:2);
end
