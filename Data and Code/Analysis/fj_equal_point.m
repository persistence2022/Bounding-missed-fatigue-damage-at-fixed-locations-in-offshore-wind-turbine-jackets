function [Y,Z,audit]=fj_equal_point(raw,F,g)
n=size(raw.X,3);nt=size(raw.I,1);D=reshape(raw.X,nt,3*n);D=D-mean(D);
J=raw.I-mean(raw.I);H=reshape(permute(F.He,[1 3 2]),[],6);
s=diag([1e6 1e6 1e6 1e8 1e8 1e8]);w=repmat(sqrt([1 .5 .5]),1,n);
[Q,L]=qr((H.*w')*s,0);assert(rcond(L)>1e-8)
act=((D.*w)*Q/L')*s;
V=[ones(1,g);cosd((0:g-1)*360/g);sind((0:g-1)*360/g)];
Y=zeros(n*g,3,4);Z=zeros(n*g,6);audit=zeros(4,4);
for j=1:n
    idx=(j-1)*3+(1:3);pos=(j-1)*g+(1:g);
    d=D(:,idx);p=act*H(idx,:)';u=J*H(idx,:)';b=d-p;
    r=@(x) sqrt(sum(((x'*x)/nt*V).*V,1));
    sig=r(d);covar=sum((p'*b/nt*V).*V,1);
    Z(pos,1:2)=[sig;covar]';assert(all(sig>0))
    for k=1:4
        switch k
            case 1,m=u;
            case 2,m=p;
            case 3,m=p-b;
            case 4,m=p-u;
        end
        den=r(m);assert(all(den>0));gain=sig./den;
        Z(pos,2+k)=gain';
        if k==3
            audit(k,1)=max(audit(k,1),max(abs(sig.^2-den.^2-4*covar)./sig.^2));
        end
        for a=1:16:g
            block=a:min(g,a+15);
            y=m*V(:,block);v=y.*gain(block);
            err=abs(std(v,1,1)./sig(block)-1);
            audit(k,2)=max(audit(k,2),max(err));
            for z=1:numel(block)
                a0=block(z);t=fj_turns(y(:,z));
                [q,S]=fj_range(t);
                r0=S(:,1)*gain(a0);c0=S(:,2);
                r3=r0.^3./10.^[12.48 12.18 12.03];
                val=c0'*[min(r3(:,1:2),r0.^5/10^16.13) r3(:,3)];
                assert(all(val>0)&&all(isfinite(val)))
                Y(pos(a0),:,k)=val;
                audit(k,3)=max(audit(k,3),abs(q(5)*gain(a0)^3/val(3)-1));
                if mod(pos(a0)-1,97)==0 || nt<1000
                    ref=fj_range(v(:,z));audit(k,4)=max(audit(k,4),max(abs(ref(3:5)./val-1)));
                end
            end
        end
    end
end
assert(max(audit,[],'all')<1e-8)
end
