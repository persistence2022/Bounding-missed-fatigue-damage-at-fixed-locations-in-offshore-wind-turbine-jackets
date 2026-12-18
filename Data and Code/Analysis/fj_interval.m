function [L,H,t]=fj_interval(lower,upper,center,half)
n=size(lower,1);assert(isequal(size(lower),size(upper))&&size(lower,3)==4)
assert(isfinite(center)&&isfinite(half)&&half>=0&&half<=180)
d=360/n;h=d/2;first=floor((center-half)/d);last=floor((center+half)/d);
count=4*(last-first+1);L=zeros(count,size(lower,2));H=L;t=zeros(count,1);k=0;
for j=first:last
    a=1+mod(j,n);
    for side=0:1
        left=(j+side*.5)*d;right=left+h;
        start=max(left,center-half);stop=min(right,center+half);
        if start>stop,continue,end
        edge=left+side*h;ix=1+2*side;
        for theta=[start stop]
            beta=sind(abs(theta-edge))/sind(h);assert(beta>=0&&beta<1+1e-12)
            k=k+1;t(k)=theta;
            L(k,:)=(1-beta)*lower(a,:,ix)+beta*lower(a,:,ix+1);
            H(k,:)=(1-beta)*upper(a,:,ix)+beta*upper(a,:,ix+1);
        end
    end
end
assert(k>=1)
L=L(1:k,:);H=H(1:k,:);t=t(1:k);
assert(all(L<=H,'all')&&min(t)==center-half&&max(t)==center+half)
end
