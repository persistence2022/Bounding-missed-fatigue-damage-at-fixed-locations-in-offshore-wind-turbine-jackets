function [x,y,line]=fj_hull(W,H,B)
b=sqrt(108/125);rho=5*b^4-4*b^5;
assert(all(B>=0) && numel(B)==2)
if any(B==0),x=[];y=[];line=[0,0];return,end
assert(all(W>0) && all(H>0))
[~,ii]=sort(H./W);W=W(ii);H=H(ii);
L=[[flipud(cumsum(flipud(W)));0],[0;cumsum(H)]]/rho;
L=sortrows([B(1),0;0,B(2);L],[-1 2]);
L=L([true;diff(L(:,1))~=0],:);
L=L(find(L(:,2)==0,1,'last'):end,:);
n=size(L,1);pts=zeros(n,1);line=zeros(n,2);m=1;line(1,:)=L(1,:);
for j=2:n
    z=(L(j,2)-line(m,2))/(line(m,1)-L(j,1));
    while m>1 && z<=pts(m)
        m=m-1;
        z=(L(j,2)-line(m,2))/(line(m,1)-L(j,1));
    end
    m=m+1;pts(m)=z;line(m,:)=L(j,:);
end
line=line(1:m,:);x=pts(2:m);y=x.*line(2:end,1)+line(2:end,2);
assert(all(x>0) && all(diff(x)>0) && line(1,2)==0 && line(end,1)==0 && all(y>0))
end
