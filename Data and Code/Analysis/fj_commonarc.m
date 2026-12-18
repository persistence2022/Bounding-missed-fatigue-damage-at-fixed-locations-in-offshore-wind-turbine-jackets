function [V,L,H,C,J]=fj_commonarc(S,n)
[V,L,H,F,G,M]=fj_gap_bounds(S,n);
delta=2*pi/n;h=delta/2;s=sec(h);e=(s-1)/2;p=s/2;
rho=1-cos(h)+tan(h)*sin(h);
j=(1:n)';op=mod(j-1+n/2,n)+1;
C=zeros(n,size(S,2),3,4);J=C;
for sign0=[1 -1]
    before=mod(j-1-sign0,n)+1;after=mod(j-1+sign0,n)+1;
    u=G+e*(G+G(op,:,:));
    v=F-rho*max(M+.5*(F(op,:,:)-F),0);
    for z=0:1
        U=u+(z*p)*(G(after,:,:)-G);
        A=v+(z*p)*(F-F(before,:,:));
        pad=1e-10*max(max(U,F),abs(A));
        up=dc(U+pad,A-pad);low=dc(A-pad,U+pad);
        col=2-sign0+z;
        if sign0<0,up=up(before,:,:);low=low(before,:,:);end
        C(:,:,:,col)=low;J(:,:,:,col)=up;
    end
end
assert(all(isfinite(C),'all') && all(isfinite(J),'all') && all(J>=C,'all'))
assert(all(J(:,:,:,1)>=V-1e-27,'all')&&all(C(:,:,:,1)<=V+1e-27,'all'))
assert(all(J(:,:,:,3)>=V([2:n 1],:,:)-1e-27,'all')&&all(C(:,:,:,3)<=V([2:n 1],:,:)+1e-27,'all'))
end
function a=dc(f,g)
a=f(:,:,1:3);a(:,:,1:2)=a(:,:,1:2)-g(:,:,4:5);
end
