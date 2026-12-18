function [U,src,peaks,peaked]=fj_design_upper(c,b,scenario,X)
n=b.n;assert(n>=64&&mod(n,64)==0);m=size(scenario,1);
U=ones(60*n,m);src=zeros(60,2);peaks=zeros(1,m);peaked=zeros(1,m);
root=fullfile(c.out,'mapping','azimuth','256');
for k=1:2
    map=["I" "D"];map=map(k);
    r=load(fullfile(c.out,'studies',"T_"+map,'reference.mat'),'Q');
    raw=permute(r.Q(:,3:5,:),[1 3 2]).*b.w;
    J=reshape(1:3840,64,60);next=reshape(J([2:64 1],:),[],1);op=reshape(circshift(J,32,1),[],1);
    s=sec(pi/64);e=.5*(s-1);v=[fj_dilation(s) fj_dilation(s) s^3]/s;
    high=((1+e)*max(raw,raw(next,:,:))+e*raw(op,:,:)).*reshape(v,1,1,3)*(1+1e-10);
    src(:,k)=64;
    if n>=256
        a=readmatrix(fullfile(root,map+"_profiles.csv"),'NumHeaderLines',1);
        N=size(a,1)/33;A=reshape(a(:,10:12),N,33,3).*b.w;
        idx=unique(a(1:N,1));
        assert(isequal(a(1:N,1),repelem(idx,256)))
    end
    for l=1:3
        ii=find(scenario(:,1)==k&scenario(:,2)==l);if isempty(ii),continue,end
        x=X(ii,:)';
        if k==1
            f=b.f{1};q=b.f{2};val=[f.v(:,:,l);q.v(:,:,l)];id=[(f.sec-1)*n+(1:n) (q.sec-1)*n+(1:n)];
        else
            f=b.f{3};val=f.v(:,:,l);id=(f.sec-1)*n+(1:n);
        end
        [den,z]=max(val*x,[],1);peaked(ii)=id(z);peaks(ii)=den;
        assert(all(den>0))
        U(:,ii)=repelem(high(:,:,l)*x,n/64,1)./den;
        if n>=256
            jj=reshape((idx'-1)*n+(1:n)',[],1);
            bound=repelem(A(:,:,l)*x,n/256,1)./den;
            U(jj,ii)=min(U(jj,ii),bound);
            src(idx,k)=256;
        end
        for j=find([1 1 2 2]==k)
            f=b.f{j};jj=(f.sec-1)*n+(1:n);
            u=f.u(:,:,l)*x;
            for corner=1:4
                vj=f.U(:,:,l,corner)*x;
                if corner==1,w=vj;else,w=max(w,vj);end
            end
            U(jj,ii)=min(U(jj,ii),min(w,u)./den);
            assert(all(f.v(:,:,l)*x./den<=U(jj,ii)+1e-9,'all'))
            src(f.sec,k)=n;
        end
    end
end
U=min(1,U+2e-9);assert(all(max(U,[],1)>=1-1e-8))
end
