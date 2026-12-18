function [wide,each,focus]=fj_variation(Q,M,P,w,g)
n=size(Q,1);ns=n/g;assert(mod(ns,1)==0&&size(M,1)==n && numel(w)==size(Q,3))
all=sum(Q.*reshape(w,1,1,[]),3);k=0;l=size(P,1)*3*2;
wide=zeros(l,27);each=zeros(l*ns,17);focus=zeros(l*5,21);m=0;
for j=1:size(P,1)
    at=P(j,3);base=P(j,4);alt=P(j,5);wt=P(j,6);
    assert(w(at)==wt)
    for e=1:3
        z=e+2;original=Q(:,z,at);a=original;
        if base>0,a=M(:,z,base);end
        b=M(:,z,alt);rem=all(:,z)-wt*original;
        for mode=1:2
            u=a;v=b;if mode==2,u=rem+wt*a;v=rem+wt*b;end
            k=k+1;key=[P(j,:) e mode];
            [r,gap]=fj_metrics(u,v,g);
            d=double(abs(r(5)-1)>.05 || ~r(12));
            wide(k,:)=[key r gap d];
            [U,ia]=max(reshape(u,g,ns),[],1);[V,ib]=max(reshape(v,g,ns),[],1);
            ia=ia(:)+g*(0:ns-1)';ib=ib(:)+g*(0:ns-1)';
            U=U(:);V=V(:);
            each((k-1)*ns+(1:ns),:)=[repmat(key,ns,1) (1:ns)' ia ib U V V./U v(ia)./U u(ib)./V 1-u(ib)./U];
            code=unique([r(1) r(2) ia(16) ib(16) gap(1)]);
            for i=code
                m=m+1;valA=max(u);valB=max(v);
                focus(m,:)=[key i ceil(i/g) mod(i-1,g)*360/g u(i) v(i) v(i)/u(i) (v(i)-u(i))/valA ...
                    u(i)/valA v(i)/valB a(i) b(i) wt*a(i)/(rem(i)+wt*a(i)) wt*b(i)/(rem(i)+wt*b(i))];
            end
            if mode==2
                h=max(abs(v-u-wt*(b-a)));assert(h<=1e-10*max(abs(v)))
            end
        end
    end
end
focus=focus(1:m,:);assert(k==l)
end
