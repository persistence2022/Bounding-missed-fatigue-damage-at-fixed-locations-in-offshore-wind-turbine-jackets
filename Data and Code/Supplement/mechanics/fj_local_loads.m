function [X,t,R]=fj_local_loads(a,M)
t=a.t;nt=length(t);Y=zeros(nt,6,6);
for k=1:6
    Y(:,:,k)=(a.J6(:,:,k)*M.B(:,:,k))*1e-6;
end
R=sum(Y,3);
X.I=a.I*1e-6;X.D=reshape(Y(:,:,1:5),nt,30);
X.U=X.D;X.U(:,25:30)=X.U(:,25:30)-R;
X.E=X.D-repmat(R/6,1,5);
assert(norm(sum(reshape(X.U,nt,6,5),3)+Y(:,:,6),'fro') <1e-10*max(1,norm(X.D,'fro')))
assert(norm(sum(reshape(X.E,nt,6,5),3)+Y(:,:,6)-R/6,'fro') <1e-10*max(1,norm(X.D,'fro')))
end
