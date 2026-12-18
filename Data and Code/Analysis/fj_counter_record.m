function [R,E,U]=fj_counter_record(raw,f,g,method,full)
if nargin<5,full=false;end
t=size(raw.X,1);n=size(raw.X,3);s=n*g;
assert(size(raw.I,1)==t && t>2)
w=repmat([1 sqrt(.5) sqrt(.5)],1,n);
scale=diag([1e6 1e6 1e6 1e8 1e8 1e8]);X=reshape(raw.X,t,3*n);
X=X-mean(X);J=raw.I-mean(raw.I);
gain=reshape((f.tab(:,8:10).*f.dim(:,5))',1,[]);
R=zeros(s,3,8,2);E=zeros(2,12);U=zeros(2,8,3);
for a=1:2
    if a==1,H=f.H0;D=X./gain;else,H=f.He;D=X;end
    H=reshape(permute(H,[1 3 2]),3*n,6);
    [Q,L]=qr((w'.*H)*scale,0);
    assert(rcond(L)>1e-8)
    I=J*H';Y=(D.*w)*Q;
    K=(Y*Q')./w;
    A=K-I;B=D-K;
    norm2=@(x)sum((x.*w).^2,'all')/(t*n);
    ed=norm2(D);ei=norm2(I);ek=norm2(K);ea=norm2(A);eb=norm2(B);
    mn=norm2(D-I);diff=norm2(I+A+B-D)/ed;
    resid=norm((B.*w)*Q,'fro')/sqrt(ed*(t*n));
    delta=max(abs([ed-ek-eb mn-ea-eb norm2(I+B)-norm2(I-B) ed-norm2(K-B)]))/ed;
    assert(max([sqrt(diff) resid delta])<1e-9)
    E(a,:)=[a ed ei ek ea eb mn norm2(I+B) norm2(I-B) norm2(K-B) resid delta];
    for k=1:8
        switch k
            case 1,Z=I;
            case 2,Z=K;
            case 3,Z=I+B;
            case 4,Z=D;
            case 5,Z=I-B;
            case 6,Z=K-B;
            case 7,Z=A;
            case 8,Z=B;
        end
        Z=reshape(Z,t,3,n);clk=tic;
        [val,nkeep]=fj_shortcount(Z,g,method);
        count=toc(clk);
        if full,ids=1:s;else
            assert(mod(g,16)==0)
            sec=unique([1:8:n 16 18 46 52 60]);
            off=16*mod((1:numel(sec))+k+2*a,g/16);
            ids=reshape((sec-1)*g+off+(1:16)',1,[]);
        end
        q=fj_direct(Z,g,ids);
        err=max(abs(q-val(ids,:))./max(abs(q),1e-30),[],'all');
        assert(isequal(q,val(ids,:)))
        U(a,k,:)=[nkeep count err];R(:,:,k,a)=val(:,3:5);
    end
end
assert(all(isfinite(R)&R>=0,'all'))
end
