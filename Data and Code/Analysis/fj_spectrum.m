function fj_spectrum(c,mode)
if nargin<2,mode="";end
if mode=="test"
    z=[];
    for a=[0 10 10^1.825 10^1.975 125 600]
        x=[0;a;0];[b,L]=fj_spectrum_terms(x);
        assert(abs(b(3)-a)<1e-12&&abs(b(4)-a^3)<1e-5&&abs(sum(L(:,2))-a)<1e-10)
        z=[z;a b(2:4)];
    end
    fj_csv(fullfile(c.record,'analytic','factorial'),'moments',z,'range_MPa count first third')
    return
end
seq=["T" "W" "R"];if mode=="demo",seq="pilot";c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');end
root=fullfile(c.out,'mechanism');P=[];
for tag=seq
    rows=readmatrix(fullfile(root,tag,'matched','decisions.csv'),'NumHeaderLines',1);
    P=union(P,unique(rows(:,3:5)));
end
P=sort(P(:));m=numel(P);assert(m>0)
f=fj_section(c.data);cache=fullfile(c.cache,'terms');if ~isfolder(cache),mkdir(cache);end
spec=["fj_spectrum.m","fj_spectrum_terms.m","fj_equal_point.m"];code=fj_codekey(c,spec);
H=reshape(permute(f.He,[1 3 2]),180,6);w=repmat(sqrt([1 .5 .5]),1,60);
s=diag([1e6 1e6 1e6 1e8 1e8 1e8]);[Q,L]=qr((H.*w')*s,0);assert(rcond(L)>1e-8)
for tag=seq
    d=fj_cases(c,tag+"_D");keys=fj_key(c,d);n=d.nr;g=d.g;
    a=fullfile(root,tag);out=fullfile(a,'spectrum');
    Z=readmatrix(fullfile(a,'matched','samples.csv'),'NumHeaderLines',1);
    E=readmatrix(fullfile(a,'effective.csv'),'NumHeaderLines',1);
    D=readmatrix(fullfile(a,'matched','decisions.csv'),'NumHeaderLines',1);
    sec=ceil(P/g);theta=mod(P-1,g)*360/g;V=[ones(m,1) cosd(theta) sind(theta)];
    W=zeros(n,m,5,17);S=zeros(501,6,m,5);C=d.jobs;lab=strings(n,1);dig=lab;
    for r=1:n
        key=fj_hash(code+"|"+keys.counts(r)+"|"+string(jsonencode(P)),"text");p=fullfile(cache,key);used=false;
        if isfile(p+".mat")&&isfile(p+".json")
            rec=jsondecode(fileread(p+".json"));
            if string(rec.key)==key&&string(rec.sha256)==fj_hash(p+".mat")
                u=load(p+".mat");assert(u.id==key);terms=u.terms;ledger=u.ledger;used=true;
            end
        end
        ids=(r-1)*g*60+P;assert(isequal(Z(ids,1:2),E(ids,1:2))&&all(Z(ids,2)==r)&&isequal(Z(ids,1),P))
        if ~used
            raw=fj_binary(d.files(r),f,d.short);t=size(raw.I,1);
            T=reshape(raw.X,t,180);T=T-mean(T);J=raw.I-mean(raw.I);clear raw
            load0=((T.*w)*Q/L')*s;
            terms=zeros(m,5,17);ledger=zeros(501,6,m,5);
            for j=1:m
                ix=3*(sec(j)-1)+(1:3);h=H(ix,:)'*V(j,:)';
                x=T(:,ix)*V(j,:)';y=J*h;z=load0*h;
                u=[x y z 2*z-x z-y];gain=std(x,1)./std(u,1);
                assert(all(isfinite(gain))&&all(gain>0))
                for k=1:5
                    [b,v]=fj_spectrum_terms(gain(k)*u(:,k));terms(j,k,:)=b;ledger(:,:,j,k)=v;
                end
            end
            id=key;save(p+".mat",'terms','ledger','id','-v7')
            rec=struct('key',key,'sha256',fj_hash(p+".mat"),'source',keys.counts(r),'code',code,'points',P);
            fj_json(p+".json",rec)
        end
        lab(r)=key;dig(r)=rec.sha256;
        before=[E(ids,12:14) Z(ids,9:20)];
        after=reshape(permute(terms(:,:,6:8),[1 3 2]),m,15);
        assert(max(abs(after./before-1),[],'all')<1e-7)
        assert(max(abs(terms(:,:,1)./Z(ids,3).^2-1),[],'all')<1e-9)
        W(r,:,:,:)=terms;S=S+ledger.*d.w(r);
        fprintf('Range moments %s %d of %d reused %d.\n',tag,r,n,used)
    end
    C.key=lab;C.hash=dig;C.source=keys.counts;fj_csv(out,'records',C)
    [ri,pi0,bi]=ndgrid(1:n,P,0:4);
    names="variance cycles first third peak air cp free low_air middle_air high_air low_cp middle_cp high_cp low_free middle_free high_free";
    fj_csv(out,'terms',[ri(:) pi0(:) bi(:) reshape(W,[],17)],"slot position branch "+names)
    G=reshape(sum(W.*reshape(d.w,n,1,1,1),1),m,5,17);G(:,:,1)=G(:,:,1)/sum(d.w);
    G(:,:,5)=reshape(max(W(:,:,:,5),[],1),m,5);
    [pi0,bi]=ndgrid(P,0:4);
    R=sqrt(G(:,:,1));N=G(:,:,2);T=G(:,:,3);F=G(:,:,4);
    v=T./R;h=F./(T.*R.^2);b=G(:,:,6:8).*(10.^reshape([12.48 12.18 12.03],1,1,[]))./F;
    assert(max(abs(b(:,:,3)-1),[],'all')<1e-9&&max(b,[],'all')<1+1e-9)
    fj_csv(out,'annual',[pi0(:) bi(:) reshape(G,[],17) R(:) v(:) h(:) reshape(b,[],3)],...
        "position branch "+names+" rms variation shape eta_air eta_cp eta_free")
    [bins,pi0,bi]=ndgrid(0:500,P,0:4);
    fj_csv(out,'ranges',[pi0(:) bi(:) bins(:) reshape(permute(S,[1 3 4 2]),[],6)],...
        'position branch lower_MPa cycles first third air cp free')
    out0=[];
    for l=1:3
        for source=1:4
            j=D(D(:,1)==source&D(:,2)==l,3:5);assert(size(j,1)==1)
            [~,i]=ismember(j(1),P);[~,t]=ismember(j(3),P);
            for k=1:5
                Y=G(:,:,5+l);a0=Y(t,1)/Y(i,1);a1=Y(t,k)/Y(i,k);
                rr=@(a)log(a(t,k)/a(i,k))-log(a(t,1)/a(i,1));
                items=[3*rr(R) rr(v) rr(h) rr(b(:,:,l))];err=log(a1/a0)-sum(items);
                assert(abs(err)<1e-9&&abs(items(1))<1e-9)
                out0=[out0;source l k-1 j(1) j(3) a0 a1 log(a1/a0) items err rr(N) rr(T./N./R)];
            end
        end
    end
    fj_csv(out,'contrast',out0,'source law branch reference rival ratio_D ratio_comparison log_change rms variation shape knee residual count mean_standardized_range')
end
end
