function [V,L,H,F,G,M]=fj_gap_bounds(spectra,n)
assert(mod(n,2)==0 && n>=8 && size(spectra,1)==n)
N=numel(spectra);m=N/n;
F=zeros(N,5);G=F;M=F;
dt=2*pi/n;s=1/cos(dt/2);e=(s-1)/2;p=s/2;
rho=1-cos(dt/2)+tan(dt/2)*sin(dt/2);
A=10.^[12.48 12.18 12.03];B=10^16.13;K=sqrt(B./A(1:2));h=2*K.^4/B;
for j=1:N
    r=spectra{j}(:,1);w=spectra{j}(:,2);
    if isempty(r),continue,end
    r3=r.^3./A;r5=r.^5/B;
    cost=min(r5,r3(:,1:2));aux=max(0,r-K).*h;
    F(j,:)=w'*[cost+aux,r3(:,3),aux];
    scaled=min(s^4*r5,s^2*r3(:,1:2));aug=max(0,r-K/s).*h;
    G(j,:)=w'*[scaled+aug,s^2*r3(:,3),aug];
    idx=r>=K;right=(r.*h).*idx;
    M(j,:)=w'*[cost.*(5-2*idx)+right,3*r3(:,3),right];
end
F=reshape(F,n,m,5);G=reshape(G,n,m,5);M=reshape(M,n,m,5);
j=(1:n)';op=mod(j-1+n/2,n)+1;
L=inf(n,m,3);H=zeros(n,m,3);
V=subtract(F,F);
for direction=[1,-1]
    left=mod(j-1-direction,n)+1;right=mod(j-1+direction,n)+1;
    u=G+p*max(G(right,:,:)-G,0)+e*(G+G(op,:,:));
    lo=max(0,F-p*max(F(left,:,:)-F,0)-rho*max(M+.5*(F(op,:,:)-F),0));
    pad=1e-10*max(u,F);
    hi=subtract(u+pad,lo-pad);
    low=max(0,subtract(lo-pad,u+pad));
    assert(all(low<=V+1e-28 & hi>=V-1e-28,'all'))
    if direction<0,hi=hi(left,:,:);low=low(left,:,:);end
    H=max(H,hi);L=min(L,low);
end
assert(all(H>=V-1e-28 & H>=V([2:n 1],:,:)-1e-28,'all'))
end
function u=subtract(f,q)
u=f(:,:,1:3);u(:,:,1:2)=u(:,:,1:2)-q(:,:,4:5);
end
