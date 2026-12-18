function fj_reweight(c,which)
if nargin<2,which="";end
if which=="demo",n=128;out=fullfile(c.record,'reduced','reweight');
else,n=1024;out=fullfile(c.out,'resampling','state');end
b=fj_share_bank(c,n);F=b.f{1};G=b.f{2};
T=[];M=[];D=[];w=ones(33,1)/3;
env=readmatrix(fullfile(c.data,'environment.csv'),'NumHeaderLines',1);
for l=1:3
    v=F.node{l};u=G.node{l};s=F.hi{l};t=G.hi{l};
    m=max(v*w);p=max(u*w);guard=2e-9*max(m,p);
    if m>max(t*w)+guard,first=18;target=52;A=u;B=v;H=t;K=s;
    elseif p>max(s*w)+guard,first=52;target=18;A=v;B=u;H=s;K=t;
    else,error('Baseline is ambiguous.'),end
    M=[M;l first target m max(s*w) p max(t*w) guard];
    P=H*w-(B*w)';assert(max(min(P,[],2))<-guard)
    [~,ix]=max(v*w);[~,jx]=max(u*w);
    for h=1:11
        col=3*h-2:3*h;
        R=reshape(H(:,col),size(H,1),1,3)-reshape(B(:,col),1,size(B,1),3);
        slope=max(R,[],3)-mean(R,3);
        assert(min(slope,[],'all')>=-1e-14)
        prev=P;upper=@(x)max(min(prev+x*slope,[],2));
        explore=@(x)w+x*expand(h);
        full=explore(1);
        [g,k]=max(max(A*full,[],1)-max(K*full,[],1));
        ceiling=upper(1);state=0;lo=NaN;hi=NaN;pick=0;lead=NaN;
        assert(g<=ceiling+guard)
        if ceiling<-guard,state=-1;lo=1;
        elseif g>guard
            state=1;lo=0;a=1;
            for iter=1:40
                q=(a+lo)/2;
                if upper(q)<-guard,lo=q;else,a=q;end
            end
            hi=1;a=0;pick=k;lead=g;
            for iter=1:40
                q=(a+hi)/2;x=explore(q);
                [v1,j]=max(max(A*x,[],1)-max(K*x,[],1));
                if v1>guard,hi=q;pick=j;lead=v1;else,a=q;end
            end
            assert(hi>=lo&&lead>guard&&upper(lo)<-guard)
        end
        diff0=v(ix,col)-u(jx,col);
        T=[T;l h env(h,3) first target state lo hi pick lead g ceiling mean(diff0) min(diff0) max(diff0)];
        for j=1:3
            z=full(:,j);
            D=[D;l h j max(v*z) max(s*z) max(u*z) max(t*z)];
        end
    end
end
fj_csv(out,'switch',T,'law group wind_m_s nominal other status rho_lower rho_upper local_index guaranteed_margin full_lower full_upper contribution min_contribution max_contribution')
fj_csv(out,'nominal',M,'law first target M36_lo M36_hi M31_lo M31_hi guard')
fj_csv(out,'vertices',D,'law group local_index M36_lo M36_hi M31_lo M31_hi')
disp(T(:,[1:3 6:9]))
end
function Z=expand(h)
Z=zeros(33,3);Z(3*h-2:3*h,:)=eye(3)-ones(3)/3;
end
