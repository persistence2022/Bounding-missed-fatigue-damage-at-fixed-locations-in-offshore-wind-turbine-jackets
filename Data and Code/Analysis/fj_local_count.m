function [Q,h,cached]=fj_local_count(c,M,file,variants,short,record,series)
n=height(M.J);m=numel(variants);
hash=fj_hash(file);signature=fj_hash(strjoin([hash,M.mapkey,string(short),string(variants)],"|"),"text");
folder=fullfile(c.cache,'local');if ~isfolder(folder),mkdir(folder);end
f=fullfile(folder,signature);cached=false;
if isfile(f+".mat") && isfile(f+".json")
    a=jsondecode(fileread(f+".json"));
    if string(a.key)==signature && string(a.sha256)==fj_hash(f+".mat")
        v=load(f+".mat",'Q','h');Q=v.Q;h=v.h;
        assert(h.key==signature&&h.source==hash&&isequal(h.variants,variants)&&isequal(size(Q),[n,3,m]))
        cached=true;return
    end
end
t0=tic;Y=fj_binary(file,M.frame,short);
[X,t,R]=fj_local_loads(Y,M);clear Y
Q=zeros(n,3,m);swt=zeros(1,m);probe=zeros(m,4);
for k=1:m
    tv=tic;j=variants(k);
    type=M.variants.path(j);U=X.(type);cols=7:36;if type=="I",cols=1:6;end
    V=M.W(:,cols,M.level(j));
    for i=1:24:n
        ix=i:min(n,i+23);Z=U*V(ix,:)';
        for l=1:numel(ix)
            q=fj_range(Z(:,l));Q(ix(l),:,k)=q(3:5);
        end
    end
    test=unique(round(linspace(1,n,17)));error=0;
    for a=test
        q=fj_range(sum(U.*V(a,:),2));
        error=max(error,max(abs(q(3:5)-Q(a,:,k))./max(1e-28,Q(a,:,k))));
    end
    assert(error<1e-7 && all(isfinite(Q(:,:,k)) & Q(:,:,k)>=0,'all'))
    probe(k,:)=[j numel(test) error max(Q(:,:,k),[],'all')];swt(k)=toc(tv);
end
h=struct('key',signature,'source',hash,'maps',M.mapkey,'record',record,'series',series,'variants',variants,...
    'grid',n,'checks',probe,'time_each_s',swt,'seconds',toc(t0),'samples',numel(t),...
    'rms_residual',sqrt(mean(R.^2,1)),'peak_residual',max(abs(R),[],1));
save(f+".mat",'Q','h','-v7')
fj_json(f+".json",struct('sha256',fj_hash(f+".mat"),'key',signature,'details',h))
end
