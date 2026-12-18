function fj_pulses(c,selector)
if nargin<2,selector="";end
if selector=="test"
    z=[-2 -1 -.5 0 .5 1 2];e=0;
    for x=z
        for y=z
            [~,s]=fj_range([0;x;0;y;0]);
            a=fj_law(s,[0 1 Inf])/2;
            b=[cost(x,y,-3),cost(x,y,0),cost(x,y,-5)];
            e=max([e abs(a-b)]);assert(e<1e-12)
        end
    end
    fprintf('Two-pulse formula matched signed rainflow on %d pairs.\n',numel(z)^2)
    return
end
out=fullfile(c.out,'theory','pulses');ng=8192;
if selector=="demo",out=fullfile(c.record,'pilot','pulses');ng=2048;end
P=readmatrix(fullfile(c.data,'pulses.csv'),'NumHeaderLines',1);
theta=(0:ng-1)'*360/ng;g=64;stride=ng/g;
V=[ones(ng,1),cosd(theta),sind(theta)];node=1:stride:ng;kinds=[-3 -5 1 10 11 16 20 25 30 35 40 50 100 0];
disc=5.5+sqrt(30);f=fj_section(c.data);total=[];checks=[];extrema=[];bounds=[];params=[];
which=[58 59 60];if selector=="demo",which=58;end
for wall=0:1
    H=f.H0;mult=ones(60,1);if wall,mult=f.dim(:,5);H=H.*reshape(mult,1,1,[]);end
    for t=which
        hdr=P(P(:,1)==t,:);p=hdr(1,2);assert(ceil(p/g)==t && height(hdr)==2)
        U=hdr(:,4:end)'/mult(t);q=p-(t-1)*g;pos=node(q);
        Z=reshape(permute(H,[1 3 2]),[],6)*[U U(:,1)-U(:,2)];
        R=reshape(Z,3,60,3);rad=reshape(hypot(R(2,:,:),R(3,:,:)),60,3);
        support=reshape(abs(R(1,:,:)),60,3)+rad;
        level=reshape(V*reshape(R,3,[]),ng,60,3);
        x=level(:,:,1);y=level(:,:,2);v=level(:,:,3);
        assert(max(abs(x-y-v),[],'all')<1e-11)
        ceiling=max(abs(level),abs(level([2:end 1],:,:)))+...
            reshape(rad,1,60,3)*((2*pi/ng)^2/8)+5e-11;
        params=[params;repmat([wall t q],2,1) (1:2)' U'];
        nx=x(node,:);ny=y(node,:);nc=nx(:);mc=ny(:);a=zeros(numel(nc),4);
        for j=1:numel(nc)
            [~,s]=fj_range([0;nc(j);0;mc(j);0]);
            a(j,:)=[fj_law(s,[0 1 Inf]),s(:,2)'*phi(s(:,1),50)]/2;
        end
        err=max(abs(a-[cost(nc,mc,-3),cost(nc,mc,0),cost(nc,mc,-5),cost(nc,mc,50)]),[],'all');
        assert(err<1e-11)
        checks=[checks;repmat([wall t],numel(nc),1) (1:numel(nc))' nc mc a];
        for k=kinds
            z=cost(x,y,k);u=joincost(ceiling(:,:,1),ceiling(:,:,2),ceiling(:,:,3),k);
            keep=setdiff(1:60,t);at=z(pos,t);
            [actual,idx]=max(z,[],1);upper=max(u,[],1);
            assert(all(upper>=actual-1e-12))
            ref=max(z(node,keep),[],'all');best=max(actual(keep));[ub,id]=max(upper(keep));j=keep(id);
            D=1.01*support;
            if k<0
                W=(-k)*support.*D.^(-k-1);
            else
                W=5*support.*min(D.^2,D.^4);
            end
            L=max((W(:,1)+W(:,2))/2,sum(W,2)/4);
            margin=max(0,min([.01; (at-upper(keep)'-5e-10)./(L(t)+L(keep))]));
            total=[total;wall t p k ng at ref actual(t) best ub j 1-ub/at margin err];
            extrema=[extrema;repmat([wall t k],60,1),(1:60)',...
                theta(idx(:)),actual',upper',L];
            if k==0||k==50
                assert(margin>0 && ub<at && ub<actual(t))
            elseif k<0||k<=disc
                assert(actual(t)<best)
            end
            if k==0
                fprintf('wall %d, end %d. Target %.8g. Other-end upper bound %.8g. Guard %.6g.\n',wall,t,at,ub,margin)
                bounds=[bounds;repmat([wall t],ng,1) theta x(:,t) y(:,t) z(:,t) max(z(:,keep),[],2) max(u(:,keep),[],2)];
            end
        end
    end
end
fj_csv(out,'summary',total,'wall target position exponent intervals fixed outside64 target_sampled outside_sampled outside_upper rival omission_lower component_radius rf_error')
fj_csv(out,'by_end',extrema,'wall target exponent section angle_deg sampled continuous_upper change_per_unit')
fj_csv(out,'waveforms',checks,'wall target position x y cubic sharp fifth smooth50')
fj_csv(out,'critical',bounds,'wall target theta_deg x y fixed_end outside_pointwise outside_interval_upper')
fj_csv(out,'loads',params,'wall target angle_slot pulse Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm')
fj_json(fullfile(out,'proof.json'),struct('knee_MPa',1,'intervals',ng,'kappa_convex',disc,...
    'pulse_sha256',fj_hash(fullfile(c.data,'pulses.csv')),'max_rf_error',max(total(:,14)),'code',fj_codekey(c,["fj_range.m","fj_pulses.m","fj_section.m"])))
end
function p=phi(x,k)
u=abs(x);
if k<0,p=u.^(-k);return,end
p=min(u.^5,u.^3);
if k>0
    z=min(u,1./max(realmin,u));p=p./((1+z.^(2*k)).^(1/k));
end
end
function y=joincost(a,b,v,k)
p=phi(a,k)+phi(b,k);y=max(.5*p,.25*(p+phi(v,k)));
end
function z=cost(x,y,k)
z=joincost(x,y,x-y,k);
end
