function fj_gap(c,selector)
if nargin<2,selector="";end
if selector=="test",example(c);return,end
assert(isscalar(selector)&&any(selector==["","demo","double","dense"]))
pilot=selector=="demo";n=256;name="T";
if pilot
    name="pilot";n=64;c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
elseif selector=="double",n=512;
elseif selector=="dense",n=1024;
end
out=fullfile(c.out,'mapping','azimuth',string(n));
clk=tic;maps=["I","D"];K=cell(2,1);prior=[];stats=[];arcs=[];
for path=1:2
    d=fj_cases(c,name+"_"+maps(path));g=d.g;
    key=fj_key(c,d);t=load(fullfile(d.dest,'reference.mat'),'Q','t');
    assert(isequal(key.counts,t.t.counts))
    [~,~,group]=unique(d.jobs.group);
    p=accumarray(group,d.w(:));w=reshape(p(group),1,[]);m=d.nr;
    reps=sum(group==1);assert(isequal(group,repelem((1:numel(p))',reps,1)))
    if path==1,jobs=d.jobs;else,assert(isequal(jobs,d.jobs)),end
    R=permute(t.Q(:,3:5,:),[1 3 2]);nr=size(R,1)/g;
    assert(nr==60)
    J=reshape(1:nr*g,g,nr);next=reshape(J([2:g 1],:),[],1);
    opp=reshape(circshift(J,g/2,1),[],1);
    s=sec(pi/g);e=.5*(s-1);factor=[fj_dilation(s) fj_dilation(s) s^3]/s;
    A=((1+e)*max(R,R(next,:,:))+e*R(opp,:,:)).*reshape(factor,1,1,3)*(1+1e-10);
    hit=zeros(nr,3);
    for law=1:3
        E=R(:,:,law);
        [peak,i]=max(E*d.w);
        hit(:,law)=max(reshape(support((A(:,:,law)-E(i,:)).*w,reps),g,nr),[],1)'/peak;
    end
    active=find(max(hit,[],2)>=-1e-7);ends=union(prior(:),active(:));prior=ends;
    stats=[stats;[repmat(path,nr,1) (1:nr)' hit ismember((1:nr)',active) ismember((1:nr)',ends)]];
    fj_csv(out,'coarse',stats,'map section margin_air margin_cp margin_free possible refined')
    fprintf('Map %s. %d active of %d sections at %d nodes. Refining %d sections.\n',maps(path),length(active),nr,g,length(ends))
    X=fj_field(c,d);
    N=n*numel(ends);V=zeros(N,m,3);L=V;H=V;
    j=repelem(ends,n,1);angle=repmat((0:n-1)'/n*360,numel(ends),1);
    for k=1:numel(ends)
        at=(k-1)*n+(1:n);spectra=cell(n,m);
        for r=1:m
            [q,spectra(:,r)]=fj_direct(X{r}(:,:,ends(k)),n);
            ref=R(J(:,ends(k)),r,:);
            assert(all(abs(q(1:n/g:n,3:5)-reshape(ref,g,3))<=1e-8*reshape(ref,g,3)+1e-25,'all'))
        end
        [V(at,:,:),L(at,:,:),H(at,:,:)]=fj_gap_bounds(spectra,n);
        fprintf('%s section %d, elapsed %.2f s.\n',maps(path),ends(k),toc(clk))
    end
    clear X spectra
    fj_csv(out,maps(path)+"_profiles",[repmat([j angle],m,1) repelem((1:m)',N,1) reshape(V,[],3) reshape(L,[],3) reshape(H,[],3)],...
        'section start_deg slot air cp free low_air low_cp low_free high_air high_cp high_free')
    Z=struct('id',(j-1)*n+round(angle/360*n)+1,'j',j,'a',angle,'v',V.*w,'l',L.*w,'h',H.*w,'allow',ismember(j,active));
    for law=1:3
        Q=Z.v(:,:,law);U=Z.h(:,:,law);[peak,ref]=max(Q*(d.w./w'));
        b=support(U-Q(ref,:),reps)/peak;
        rows=find(b>=-1e-7 & Z.allow);
        for i=rows'
            b(i)=min(support(U(i,:)-Q,reps))/peak;
        end
        seen=b>=-1e-7 & Z.allow;
        assert(any(seen) && seen(ref))
        Z.keep(:,law)=seen;Z.ref(law)=ref;
        arcs=[arcs;repmat([path law],N,1) Z.id j angle b Z.allow seen];
        fprintf('Map %d law %d. %d arcs remain.\n',path,law,nnz(seen))
    end
    K{path}=Z;
end
fj_csv(out,'arcs',arcs,'map law grid_id section start_deg margin first_pass retained')
I=K{1};D=K{2};[yes,idx]=ismember(I.id,D.id);assert(all(yes))
detail=[];band=[];test=[];policy=[];
for law=1:3
    ii=find(I.keep(:,law));di=find(D.keep(:,law));
    Q=I.v(:,:,law);P=D.v(:,:,law);U=I.h(:,:,law);
    top=P(D.ref(law),:);hi=D.h(di,:,law);
    assert(all(top>0) && all(hi>0,'all'))
    a=D.l(idx(ii),:,law);b=D.h(idx(ii),:,law);
    lossLo=1-ratio(b,top,reps,1);
    lossHi=zeros(size(ii));
    for q=1:numel(ii)
        lossHi(q)=1-min(ratio(a(q,:),hi,reps,-1));
    end
    assert(all(lossLo<=lossHi+1e-10))
    detail=[detail;[repmat(law,numel(ii),1) I.id(ii) I.j(ii) I.a(ii) lossLo lossHi]];
    ends=unique(I.j(ii));assert(~isempty(ends))
    for j=ends'
        mask=I.j(ii)==j;
        band=[band;law j nnz(mask) min(lossLo(mask)) max(lossHi(mask)) numel(di)];
        [~,ia]=max(Q*(d.w./w')-1e100*(I.j~=j));sel=I.j~=j;
        if ~any(sel),x=d.w./w';ib=ia;
        else
            [~,ib]=max(Q*(d.w./w')-1e100*~sel);
            [~,r]=max(reshape(Q(ia,:)-Q(ib,:),reps,[]),[],1);
            x=zeros(m,1);x(r+(0:numel(r)-1)*reps)=1;
        end
        other=ii(I.j(ii)~=j);
        q=Q(ia,:)*x;v=max([0;U(other,:)*x]);win=(q-v)/q;
        test=[test;law j I.id(ia) I.id(ib) q v win];
        policy=[policy;[repmat([law j],m,1) (1:m)' group x x.*w']];
    end
end
fj_csv(out,'retention',detail,'law grid_id section start_deg loss_lower loss_upper')
fj_csv(out,'bounds',band,'law section arcs loss_lower loss_upper target_arcs')
fj_csv(out,'witness',test,'law section grid_id opponent point other_upper lead')
fj_csv(out,'weights',policy,'law section slot group share weight')
fprintf('Continuous loss enclosure by end and witnesses, grid %d.\n',n)
disp(band);disp(test)
end

function y=support(X,r)
y=sum(max(reshape(X,size(X,1),r,[]),[],2),3);
end

function z=ratio(B,A,r,sign0)
m=max(size(B,1),size(A,1));a=zeros(m,1);b=ones(m,1);
for k=1:42
    u=(a+b)*.5;g=sign0*support(sign0*(B-u.*A),r);
    a(g>=0)=u(g>=0);b(g<0)=u(g<0);
end
if sign0>0,z=min(1,b+1e-10);else,z=max(0,a-1e-10);end
end

function example(c)
n=16;t=(0:104)'/104;A=10.^[12.48 12.18 12.03];
test=[];X={[0 0 0;100 35 16;0 0 0],...
    [58*sin(2*pi*t) 25*sin(12*pi*t) 81*cos(6*pi*t)],zeros(5,3)};
for k=1:numel(X)
    [Q,S]=fj_direct(X{k},n);
    [V,L,H]=fj_gap_bounds(S,n);Z=fj_direct(X{k},n*32);
    v=reshape(V,n,3);m=reshape(L,n,3);u=reshape(H,n,3);
    Xx=repelem(m,32,1);Yy=repelem(u,32,1);
    assert(all(Z(:,3:5)>=Xx-1e-24 & Z(:,3:5)<=Yy+1e-24,'all'))
    assert(all(abs(Q(:,3:5)-v)<=1e-10*v+1e-24,'all'))
    if k==1
        a=(0:32*n-1)'*360/(32*n);r=100+35*cosd(a)+16*sind(a);
        expect=r.^3./A;expect(:,1:2)=min(expect(:,1:2),r.^5/10^16.13);
        assert(max(abs(Z(:,3:5)./expect-1),[],'all')<1e-10)
    end
    for i=1:3
        test=[test;k i n 32*n min(Z(:,i+2)-Xx(:,i)) min(Yy(:,i)-Z(:,i+2))];
    end
end
B=[1 2 3 4];T=[2 5 9 12];
assert(abs(ratio(B,T,2,1)-max([4/11 5/14 5/14 6/17]))<1e-8)
assert(abs(ratio(B,T,2,-1)-min([4/11 5/14 5/14 6/17]))<1e-8)
fj_csv(fullfile(c.record,'analytic','azimuth'),'test',test,'example law arcs angles lower_slack upper_slack')
end
