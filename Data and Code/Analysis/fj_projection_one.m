function [Y,E,Z,K]=fj_projection_one(X,J,M,g,ref)
[t,~,n]=size(X);
scale=diag([1e6 1e6 1e6 1e8 1e8 1e8]);D=reshape(X,t,[]);D=D-mean(D);
J=J-mean(J);Y=zeros(g*n,3,2);E=zeros(2,15);Z=zeros(2*n,12);K=zeros(2,20);
for mode=1:2
    if mode==1,f=M.H0;else,f=M.He;end
    h=reshape(permute(f,[1 3 2]),[],6);
    factors=reshape((M.tab(:,8:10).*M.dim(:,5))',1,[]);
    if mode==1,d=D./factors;else,d=D;end
    w=repmat([1 sqrt(.5) sqrt(.5)],1,n);B=(h.*w')*scale;
    [Q,R]=qr(B,0);assert(rcond(R)>1e-8)
    a=d.*w;coeff=a*Q/R';P=coeff*scale;
    k=P*h';i=J*h';fit=k.*w;
    s=a-i.*w;r=a-fit;q=(k-i).*w;
    pow=@(x)sum(x.^2,'all')/(t*n);
    ed=pow(a);ei=pow(i.*w);ep=pow(fit);
    es=pow(s);er=pow(r);eq=pow(q);
    prod=sum(r.*q,'all')/(t*n);
    closure=max([abs(ed-ep-er),abs(es-er-eq),abs(prod)])/ed;
    decor=norm(r*Q,'fro')/norm(a,'fro');
    assert(closure<1e-9 && decor<1e-9 && ed>0 && es>0)
    err=norm(fit-(a*Q)*Q','fro')/norm(a,'fro');assert(err<1e-8)
    E(mode,:)=[mode ed ei ep es er eq er/es sqrt(es/ed) sqrt(er/ed) closure decor err rank(B) cond(B)];
    K(mode,:)=[mode max(abs(mean(P)),[],'all') std(P,1) std(J,1) std(P-J,1)];
    for j=1:n
        ix=(j-1)*3+(1:3);
        x=a(:,ix);v=i(:,ix).*w(ix);l=fit(:,ix);u=s(:,ix);h0=r(:,ix);v0=q(:,ix);
        data=[pow(x) pow(v) pow(l) pow(u) pow(h0) pow(v0) sum(h0.*v0,'all')/(t*n)]*n;
        assert(abs(data(4)-data(5)-data(6)-2*data(7))<1e-9*ed*n)
        Z((mode-1)*n+j,:)=[mode j data sqrt(data(4)/data(1)) sqrt(data(5)/data(1)) data(5)/(n*er)];
    end
    z=fj_direct(reshape(k,t,3,n),g);Y(:,:,mode)=z(:,3:5);
    ss=unique([1;3;g+1;15*g+1;g*n;round((g*n)/3)]);
    r0=fj_direct(reshape(d,t,3,n),g,ss);
    assert(max(abs(r0(:,3:5)./ref(ss,:,mode)-1),[],'all')<1e-7)
end
end
