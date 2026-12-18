function H=fj_transfer(ref,proxy,governing,possible,memMb)
if nargin<5,memMb=1050;end
start=tic;ids=unique([governing(:);possible(:)]);M=numel(ids);
tgt=governing(:);src=possible(:);
[ok,ir]=ismember(tgt,ids);assert(all(ok))
[ok,ip]=ismember(src,ids);assert(all(ok))
D=fj_bank(ref(ids,:));P=fj_bank(proxy(src,:));
n=numel(src);m=numel(tgt);count=0;rows=zeros(n*m,10);
Wp=cell(n*m,1);Wq=Wp;
bound=max(sum(cellfun(@(a) numel(a.z),D(ir,:)),2))*(M+n+2)*8;
block=max(1,min(m,floor(memMb*1e6/bound)));
for first=1:block:m
    last=min(first+block-1,m);V=cell(1,last-first+1);T=V;
    for j=first:last
        [V{j-first+1},T{j-first+1}]=fj_events(D,P,D,ir(j));
    end
    for i=1:n
        [v,t]=fj_events(D,P,P,i);
        for j=first:last
            count=count+1;pref=[src(i) tgt(j)];
            if src(i)==tgt(j)
                rows(count,:)=[pref 1 1 0 0 0 0 0 0];continue
            end
            ij=j-first+1;
            A=[V{ij};v];rz=[T{ij};t];
            [row,e]=fj_bridge(A(:,1:M),A(:,M+1:end),rz(:,1),rz(:,2),ip(i),ir(j),i);
            rows(count,:)=[pref row];
            Wp{count}=[repmat(pref,size(e.p,1),1) e.p];
            ix=e.q(:,2)>0;
            Wq{count}=[repmat(pref,nnz(ix),1) src(e.q(ix,1)) e.q(ix,2)];
        end
    end
end
[hi,k]=min(rows(:,4));lo=min(rows(:,3));
H=struct('pairs',rows,'L',lo,'U',hi,'proxy',rows(k,1),'target',rows(k,2),'p',vertcat(Wp{:}),'q',vertcat(Wq{:}),...
    'maxGap',max(rows(:,4)-rows(:,3)),'error',max(rows(:,8)),'time',toc(start));
end
