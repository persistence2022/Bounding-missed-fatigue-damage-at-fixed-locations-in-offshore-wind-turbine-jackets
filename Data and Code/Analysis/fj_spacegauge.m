function [L,W,V,U]=fj_spacegauge(B,group,g)
persistent opts
if isempty(opts)
    opts=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off',...
        'ConstraintTolerance',2e-10,'OptimalityTolerance',2e-10);
end
n=size(B,3);ang=(0:g-1)'*360/g;
assert(mod(g,4)==0 && g>=8 && all(size(B,1:2)==[3,6]))
q0=[ones(g,1) cosd(ang) sind(ang)];H=reshape(permute(B,[1 3 2]),[],6);
A=reshape(permute(pagemtimes(q0,B),[1 3 2]),[],6);
inside=ismember(ceil((1:g*n)'/g),group);use=find(inside);ext=find(~inside);
H0=H.*[1e6 1e6 1e6 1e8 1e8 1e8];
[~,R]=qr(H0,0);assert(rcond(R)>1e-9)
T=diag([1e6 1e6 1e6 1e8 1e8 1e8])/R*sqrt(n);
M=A*T;C=M(ext,:);z=abs(C);assert(all(isfinite(z),'all'))
four=1:g/4:size(C,1);[~,~,idx]=qr(C(four,:)','econ','vector');six=reshape(four(idx(1:6)),[],1);
invnorm=norm(C(six,:)'\eye(6),1);assert(invnorm<1e5)
pool=six;nv=numel(use);L=zeros(nv,12);V=zeros(nv,7);
W=cell(nv,1);Z0=0;used=0;active=[];direction=[];gain=0;
for j=1:nv
    p=use(j);y=M(p,:)';nar=0;last=false;
    if numel(active)==6 && rcond(C(active,:))>1e-10
        alpha=C(active,:)'\y;d=direction;
        check=sum(abs(alpha))-dot(y,d);
        if check<=1e-10
            col=active;last=true;
        end
    end
    if ~last
        for t=1:250
            D=C(pool,:);Z=[D;-D];len=size(D,1);
            [candidate,~,flag,~,mult]=linprog(-y,Z,ones(2*len,1),[],[],[],[],opts);
            assert(flag==1,'Static dual solve failed for position %d',p)
            bound=abs(C*candidate);[top,id]=maxk(bound,min(5,numel(bound)));
            nar=nar+1;
            if top(1)<=1+1e-9
                beta=mult.ineqlin(1:len)-mult.ineqlin(1+len:end);hit=abs(beta)>1e-13;
                col=pool(hit);alpha=beta(hit);d=candidate/max(1,max(bound));
                active=col;direction=d;break
            end
            fresh=setdiff(id(top>1+1e-9),pool,'stable');
            assert(~isempty(fresh) && t<250)
            pool=[pool;fresh(:)];
        end
    end
    residual=y-C(col,:)'*alpha;alpha=[alpha;C(six,:)'\residual];col=[col;six];
    [k,~,ic]=unique(col);coeff=accumarray(ic,alpha,[numel(k) 1]);
    residual=norm(y-C(k,:)'*coeff,1);
    extra=invnorm*residual+2e-11*(1+sum(abs(coeff)));
    cost=sum(abs(coeff));hi=cost+extra;
    load=T*d;vals=abs(A(ext,:)*load);den=max(vals);
    assert(den>0 && abs(den-1)<1e-7)
    load=load/den;lo=A(p,:)*load;
    assert(lo>0 && hi-lo<1e-7*max(1,hi) && lo<=hi+1e-9 && residual<1e-8)
    flux=reshape(H*load,3,n);
    level=abs(flux(1,:))+hypot(flux(2,:),flux(3,:));
    [threshold,which]=max(level(group));ad=max(level(~ismember(1:n,group)));
    cg=threshold/ad;
    W{j}=[repmat(p,numel(k),1) ext(k) coeff];
    V(j,:)=[p load'];
    L(j,:)=[p ceil(p/g) ang(mod(p-1,g)+1) lo hi cost residual extra cg group(which) nnz(abs(coeff)>1e-10) nar];
    Z0=Z0+nar;used=used+last;gain=max(gain,cg);
end
W=vertcat(W{:});[c,at]=max(L(:,5));[u,j]=max(L(:,4));[l,i]=max(L(:,9));
band=c/cosd(180/g);assert(l<=band+1e-8 && abs(l-gain)<1e-10)
[b,critical]=fj_dilation([c band]);
U=[g numel(group) u c L(j,1) L(at,1) l band L(i,1) critical b ...
    double(c<critical-1e-8)-double(u>1+1e-8) double(band<critical-1e-8)-double(l>1+1e-8) Z0 used length(pool) invnorm];
end
