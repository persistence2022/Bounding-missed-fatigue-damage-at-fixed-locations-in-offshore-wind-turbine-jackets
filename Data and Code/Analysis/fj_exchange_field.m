function [Y,log]=fj_exchange_field(J,M)
nt=size(J.I,1);V=zeros(nt,6,6);
for i=1:6,V(:,:,i)=J.J6(:,:,i)*M.B(:,:,i)*1e-6;end
F=reshape((J.I*1e-6)*M.G',nt,6,6);
H=V-F;H=H-mean(H,1);V0=V-mean(V,1);
R=sum(V,3);E=nchoosek(2:6,2);Y=cell(11,1);Y{1}=reshape(V(:,:,1:5),nt,30);
log=zeros(10,11);
normall=@(x)norm(x(:));
check=@(x,y)normall(x-y)/max(1,normall(y));
for j=1:10
    a=E(j,1);b=E(j,2);d=H(:,:,b)-H(:,:,a);
    v=V;v(:,:,a)=V(:,:,a)+d;v(:,:,b)=V(:,:,b)-d;
    keep=setdiff(1:6,[a b]);assert(isequal(v(:,:,keep),V(:,:,keep)))
    y=reshape(v(:,:,1:5),nt,30);Y{j+1}=y;
    r=v-F;r=r-mean(r,1);
    ord=1:6;ord([a b])=[b a];
    err=[check(sum(v,3),R),check(mean(v,1),mean(V,1)),check(r,H(:,:,ord))];
    assert(max(err)<1e-8)
    c=zeros(2,2);
    for t=1:2
        h=(1:3)+(t-1)*3;
        orig=V0(:,h,:);change=d(:,h);
        c(t,:)=[sqrt(2)*normall(change)/max(realmin,normall(orig)),max(vecnorm(change,2,2))];
    end
    sep=normall(d)/max(realmin,normall(H(:,:,[a b])));
    assert(sep>1e-8)
    log(j,:)=[j a b err sep c(1,:) c(2,:)];
end
Y{12}=R;
end
