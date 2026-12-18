function [V,Y,L]=fj_mapcount(c,d)
t=fj_key(c,d);name="fj_mapcount.m";key=fj_codekey(c,name);
f=fj_section(c.data);factors=f.tab(:,8:10);h=f.dim(:,5);
m=length(h);N=d.g*m;assert(all(factors>0,'all') && all(h>=1))
V=zeros(N,3,4,d.nr);L=zeros(d.nr,5);
root=fullfile(c.cache,'mapping');if ~isfolder(root),mkdir(root);end
a=load(fullfile(d.dest,'reference.mat'),'t','Q');
assert(isequal(a.t.counts,t.counts))
for r=1:d.nr
    tm=tic;tag=fj_hash(key+"|"+t.counts(r),"text");p=fullfile(root,tag);
    reused=false;
    if isfile(p+".json") && isfile(p+".mat")
        rec=jsondecode(fileread(p+".json"));
        if string(rec.id)==tag && fj_hash(p+".mat")==string(rec.sha256)
            u=load(p+".mat",'q','id','res','delta');
            assert(u.id==tag);q=u.q;res=u.res;delta=u.delta;reused=true;
        end
    end
    if ~reused
        wave=fj_binary(d.files(r),f,d.short);
        if d.type=="D",T=wave.X;else,T=fj_project(wave.I,f.He);end
        clear wave
        Z=T./reshape((factors.*h)',1,3,m);
        delta=max(abs(Z.*reshape((factors.*h)',1,3,m)-T),[],'all')/max(abs(T),[],'all');
        assert(delta<2e-14)
        [no,R]=fj_direct(Z,d.g);
        p0=fullfile(c.cache,'oracles',t.counts(r));info=jsondecode(fileread(p0+".json"));
        assert(string(info.key)==t.counts(r) && string(info.sha256)==fj_hash(p0+".mat"))
        z=load(p0+".mat",'s','tag','q');
        assert(z.tag==t.counts(r)&&isequal(z.q,a.Q(:,:,r)));
        q=zeros(N,3,4);q(:,:,1)=no(:,3:5);q(:,:,4)=z.q(:,3:5);
        for j=1:N
            g=h(ceil(j/d.g));q(j,:,2)=scored(R{j},g);q(j,:,3)=scored(z.s{j},1/g);
        end
        sites=unique(round([0 d.g/8 d.g/4 d.g/2 3*d.g/4 7*d.g/8]));
        pick=reshape((0:m-1)'*d.g+1+sites,[],1);
        res=0;
        for mask=[2 3]
            if mask==2,A=Z.*reshape(h,1,1,m);else,A=T./reshape(h,1,1,m);end
            check=fj_direct(A,d.g,pick);
            diff=abs(check(:,3:5)-q(pick,:,mask))./max(abs(check(:,3:5)),1e-36);
            res=max(res,max(diff,[],'all'));clear A
        end
        assert(res<1e-7 && all(isfinite(q),'all') && all(q>=0,'all'))
        id=tag;save(p+".mat",'q','id','res','delta','-v7')
        fj_json(p+".json",struct('id',tag,'record',d.jobs.record(r),'seconds',toc(tm),'sha256',fj_hash(p+".mat")));
        clear T Z R z
    end
    assert(isequal(q(:,:,4),a.Q(:,3:5,r)) && res<1e-7 && delta<2e-14)
    V(:,:,:,r)=q;L(r,:)=[r reused delta res toc(tm)];
    fprintf('Mapping controls %s %d/%d, reused %d, %.3f s.\n',d.name,r,d.nr,reused,L(r,end))
end
Y=sum(V.*reshape(d.w,1,1,1,[]),4);
end
function v=scored(s,x)
    R=x*s(:,1);w=s(:,2);f=R.^5/10^16.13;t=R.^3;
    v=w'*[min(t/10^12.48,f),min(t/10^12.18,f),t/10^12.03];
end
