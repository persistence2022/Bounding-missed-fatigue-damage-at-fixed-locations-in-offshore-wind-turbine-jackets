function [a,h,cached]=fj_exchange_count(c,M,code,path,arms,demo,record,series)
sig=fj_hash(strjoin([fj_hash(path),M.mapkey,code,string(arms),string(demo)],"|"),"text");
dir0=fullfile(c.cache,'exchange');if ~isfolder(dir0),mkdir(dir0);end
base=fullfile(dir0,sig);cached=false;
if isfile(base+".json")&&isfile(base+".mat")
    z=jsondecode(fileread(base+".json"));
    if string(z.key)==sig&&string(z.hash)==fj_hash(base+".mat")
        m=load(base+".mat",'a','h');a=m.a;h=m.h;
        assert(h.key==sig&&isequal(h.arms,arms)&&h.record==record&&h.series==series&&isequal(size(a),[height(M.J),3,numel(arms),10]))
        cached=true;return
    end
end
start=tic;J=fj_binary(path,M.frame,demo);
[Y,tab]=fj_exchange_field(J,M);clear J
R=Y{12};V=M.W(:,7:36,4);
n=height(M.J);a=zeros(n,3,numel(arms),10);
probes=round(linspace(1,n,7));err=0;
for k=1:10
    raw=Y{k+1};
    for j=1:numel(arms)
        X=raw;
        if arms(j)==9,X(:,25:30)=X(:,25:30)-R;
        elseif arms(j)==10,X=X-repmat(R/6,1,5);
        else,assert(arms(j)==8);end
        for p=1:24:n
            ix=p:min(n,p+23);v=X*V(ix,:)';
            for l=1:numel(ix)
                q=fj_range(v(:,l));a(ix(l),:,j,k)=q(3:5);
            end
        end
        for p=probes
            u=fj_range(sum(X.*V(p,:),2));
            err=max(err,max(abs(a(p,:,j,k)-u(3:5))./max(realmin,u(3:5))));
        end
        assert(err<1e-7)
    end
end
assert(all(isfinite(a)&a>=0,'all'))
h=struct('key',sig,'arms',arms,'record',record,'series',series,'test',tab,'probe',err,'seconds',toc(start),'maps',M.mapkey,'code',code);
save(base+".mat",'a','h','-v7');fj_json(base+".json",struct('key',sig,'hash',fj_hash(base+".mat"),'summary',h))
end
