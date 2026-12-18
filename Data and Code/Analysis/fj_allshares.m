function fj_allshares(c,selector)
if nargin<2,selector="";end
opt=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off',...
    'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-10);
if selector=="test",examples(opt);return,end
demo=selector=="demo";assert(demo||selector=="")
if demo,laws=2;grids=8;dest=fullfile(c.record,'allshares','reduced');
else,laws=1:3;grids=[8 16 32];dest=fullfile(c.out,'mapping','allshares');end
x=fj_rotation_bank(c);
cases=[];proofs=[];weights=[];contacts=[];screen=[];nodes=[];peaks=[];summary=[];covers=[];points=[];
cohorts=0;
for k=laws
    Y=x.I(:,:,k);D=x.D(:,:,k);U=x.peak{k};
    peaks=[peaks;k U.node (U.node-1)*360/1024 U.alpha U.slack];
    maps=cell(4,32);
    for g=unique([grids grids*2])
        step=256/g;
        for ph=0:step-1
            if demo && ((g==8&&~ismember(ph,[5 13 15 29]))||(g==16&&~ismember(ph,[5 13 15]))),continue,end
            tag=[k g ph];allidx=(ph+1:step:60*256)';valid=allidx(x.exact(allidx));
            [scale,j]=max(sum(Y(valid,:),2)/3);reference=valid(j);assert(scale>0)
            rel=@(X)sum(max(reshape(X,[],3,11),[],2),3)/scale;
            high=rel(Y(allidx,:)-Y(reference,:));pass1=high>=-1e-8;
            comp=allidx(pass1&x.exact(allidx));
            for i=find(pass1)'
                high(i)=min(rel(Y(allidx(i),:)-Y(comp,:)));
            end
            keep=high>=-1e-8;ids=allidx(keep);
            assert(all(x.exact(ids))&&~isempty(ids))
            early=-max(high(~keep));miss=~x.exact(allidx);residual=-max(high(miss));
            if isempty(residual),residual=1;end
            active=[];
            for i=ids'
                other=ids(ids~=i);
                A=(Y(i,:)-Y(other,:))/scale;
                z=fj_joint_margin(A,[],opt);assert(z.status~=2)
                cohorts=cohorts+1;
                nodes=[nodes;cohorts tag i z.status z.primal z.dual];
                store(cohorts,1,z,zeros(size(z.lambda)),zeros(size(z.lambda)))
                if z.status==1,active=[active;i];end
            end
            assert(~isempty(active))
            maps{log2(g)-2,ph+1}=active;
            screen=[screen;tag numel(allidx) nnz(miss) reference scale nnz(pass1) ...
                numel(ids) numel(active) early residual];
        end
    end
    for g=grids
        from=size(cases,1)+1;
        step=256/g;
        for ph=0:step-1
            if demo&&~ismember(ph,[5 13 15 29]),continue,end
            p=maps{log2(g)-2,ph+1};q=maps{log2(g)-1,mod(ph,step/2)+1};
            scale=max(sum(Y(q,:),2))/3;tag=[k g ph];assert(all(x.exact([p;q])))
            for i=p'
                for j=q'
                    a=p(p~=i);b=q(q~=j);
                    A=[Y(i,:)-Y(a,:);Y(j,:)-Y(b,:)]/scale;
                    forced=[find(a==j);numel(a)+find(b==i)];
                    z=fj_joint_margin(A,forced,opt);
                    u=ceil(i/256);v=ceil(j/256);sign0=double(u==52)-double(v==52);
                    id=size(cases,1)+1;lo=0;hi=0;L=0;H=0;
                    tau=zeros(size(z.lambda));pi2=tau;
                    if z.status>0&&i~=j
                        B=D(i,:)-D(j,:);d=U.d;
                        [lo,tau,w1]=fj_ratio_bound(A,B,d,opt);
                        [ub,pi2,w2]=fj_ratio_bound(A,-B,d,opt);hi=-ub;
                        L=min(lo,U.alpha*lo)-2e-9;H=max(hi,U.alpha*hi)+2e-9;
                        assert(L<=H)
                        if z.status==1
                            M=[w1 w2];
                            for h=1:2
                                r=inner(M(:,h),A,z);m=min(A*r);
                                V=U.v*r;P=U.u*r;d0=max(V);d1=max(P);a0=B*r;
                                delta=sort(a0./[d0 d1])+[-2e-9 2e-9];
                                assert(delta(2)>=L&&delta(1)<=H&&d1>=d0&&m>2e-9)
                                points=[points;id h m a0 d0 d1 delta r'];
                            end
                        end
                    end
                    store(id,2,z,tau,pi2)
                    cases=[cases;id tag i j u v sign0 scale z.status z.primal z.dual lo hi L H];
                end
            end
        end
        r=cases(from:end,:);f=r(r(:,11)>0,:);
        ch=f(f(:,9)~=0,:);st=f(f(:,9)==0,:);
        diff=ch(:,9).*[ch(:,16) ch(:,17)];
        floor0=min(diff,[],'all');cap=max(abs(st(:,16:17)),[],'all');
        summary=[summary;k g height(r) nnz(r(:,11)==0) nnz(r(:,11)==1) nnz(r(:,11)==2) ...
            nnz(f(:,5)==f(:,6)) height(ch) cap floor0 floor0-cap];
        types=unique(f(:,7:8),'rows');
        for a=1:height(types)
            z0=f(all(f(:,7:8)==types(a,:),2),:);
            covers=[covers;k g types(a,:) height(z0) nnz(z0(:,11)==1) nnz(z0(:,11)==2) ...
                min(z0(:,16)) max(z0(:,17))];
        end
        fprintf('Curve %d, %d angles, %d joint choices, %d use an exact tie.\n',k,g,height(f),nnz(f(:,11)==2))
    end
end
strict=cases(points(:,1),:);switching=strict(:,9)~=0;normal=strict(:,9).*[points(:,7) points(:,8)];
[act1,h1]=min(max(normal(switching,:),[],2));ii=find(switching);h1=ii(h1);
available=max([points(:,7) -points(:,8)],[],2);
[act0,h0]=max(available(~switching));ii=find(~switching);h0=ii(h0);
bound0=max(summary(:,9));bound1=min(summary(:,10));
assert(act0<=bound0&&act1>=bound1)
special=[0 act0 bound0 h0 points(h0,1:2);1 bound1 act1 h1 points(h1,1:2)];
fj_csv(dest,'peak',peaks,'law node theta lower min_slack')
fj_csv(dest,'screen',screen,'law grid offset candidates bounds ref scale first second winners discard_margin bound_margin')
fj_csv(dest,'nodes',nodes,'node_id law grid offset id256 status primal dual')
fj_csv(dest,'cases',cases,['case_id law grid offset coarse_id fine_id end_before end_after change scale ' ...
    'status primal dual ratio_lo ratio_hi change_lo change_hi'])
fj_csv(dest,'multipliers',proofs,'kind id row selection lower upper')
cols=join("w"+string(1:33),' ');
fj_csv(dest,'weights',weights,"kind id "+cols)
fj_csv(dest,'ties',contacts,"id row fraction margin "+join("l"+string(1:33),' ')+" "+join("r"+string(1:33),' '))
fj_csv(dest,'strict',points,"id side lead numerator lower_D upper_D change_lo change_hi "+cols)
fj_csv(dest,'summary',summary,['law grid cases excluded strict tied identity switches other_max switch_min separation'])
fj_csv(dest,'groups',covers,'law grid end_before end_after cases strict tied change_lo change_hi')
fj_csv(dest,'extrema',special,'switch lower upper witness id side')
fj_json(fullfile(dest,'record.json'),struct('key',x.key,'inputs',x.meta,'control',x.control,'solver','dual-simplex-highs',...
    'tolerance',1e-10,'nodes',height(nodes),'cases',height(cases),'screened',sum(screen(:,4)),...
    'ties',height(contacts),'strict_points',height(points)))
disp(special)
    function store(id0,kind,r0,p0,q0)
        v0=[r0.lambda p0 q0];nz=find(any(v0~=0,2));
        proofs=[proofs;repmat([kind id0],numel(nz),1) nz v0(nz,:)];
        weights=[weights;kind id0 r0.w'];
        if r0.status==2
            assert(kind==2)
            contacts=[contacts;id0 r0.pair r0.fraction r0.other r0.left' r0.right'];
        end
    end
end

function w=inner(p,H,z)
a=z.primal;t=2e-8;d=min(H*p);
if d>t,w=p;else
    frac=min(1,1.1*max(0,(t-d)/(a-d)));
    w=(1-frac)*p+frac*z.w;
end
assert(min(H*w)>2e-9&&min(w)>=0)
end

function examples(opt)
v=zeros(1,33);v(1:3)=[1 -1 0];o=ones(1,33)/11;
z=fj_joint_margin([v;o],[],opt);assert(z.status==1&&abs(z.dual-1)<1e-8)
z=fj_joint_margin([v;-v-.4*o],[],opt);assert(z.status==0&&abs(z.dual+.2)<1e-8)
z=fj_joint_margin([v;-v;o],[1;2],opt);assert(z.status==2&&abs(v*z.w)<1e-9)
[lo,~,w]=fj_ratio_bound(v-.4*o,o+v,2*o,opt);assert(abs(lo-.7)<1e-8&&abs(v*w-.4)<1e-8)
[lo,~,w]=fj_ratio_bound(v-.4*o,-o-v,2*o,opt);assert(abs(lo+1)<1e-8&&abs(v*w-1)<1e-8)
disp('Joint, excluded, forced-tie and fractional examples passed.')
end
