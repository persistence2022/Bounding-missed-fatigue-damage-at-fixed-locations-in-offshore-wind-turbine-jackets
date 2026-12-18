function U=fj_response(S,G,w,cp,out)
ids=G.active;n=length(ids);m=3:.01:5;
a=10.^((16.13-[12.48 12.18])/2);
knee=unique([logspace(-1,3,241),a]);z=knee.^2;
V=zeros(n,length(z));H=V;M=zeros(n,length(m));
for j=1:n
    h=S(ids(j),:);A=cell(numel(h),1);
    for r=1:numel(h)
        t=h{r};A{r}=[t(:,1) t(:,2)*w(r)];
    end
    t=vertcat(A{:});R=t(:,1);L=t(:,2);
    V(j,:)=fj_kernel(t,z);
    for i=1:8192:numel(R)
        ix=i:min(i+8191,numel(R));
        H(j,:)=H(j,:)+(L(ix).*R(ix).^5)'*(z./(R(ix).^2+z));
        M(j,:)=M(j,:)+L(ix)'*exp(log(R(ix))*m);
    end
end
assert(max(abs(max(V,[],1)./fj_eval(cp,z)-1))<1e-7)
if size(ids,1)==1,ids=ids(:);end
[f,j]=max(V,[],1);[h,g]=max(H,[],1);[p,q]=max(M,[],1);
lin=sub2ind(size(V),j,1:numel(j));lin2=sub2ind(size(H),g,1:numel(g));
U.smooth=[knee(:),reshape(ids(j),[],1),reshape(ids(g),[],1),f(:)/10^16.13,h(:)/10^16.13,...
    reshape(H(lin)./h,[],1),reshape(V(lin2)./f,[],1)];
U.powers=[m(:),reshape(ids(q),[],1),p(:),p(:).^(1./m(:))];
U.powerSet=ids(any(M>=p*(1-1e-10),2));U.smoothSet=ids(any(H>=h*(1-1e-10),2));
U.bilinearSet=cp.possible;U.full=ids;U.atCommon=U.smooth(ismember(knee,a),:);
fj_csv(out,'smooth',U.smooth,'knee sharp_position smooth_position sharp_score smooth_score smooth_at_sharp_fraction sharp_at_smooth_fraction')
fj_csv(out,'powers',U.powers,'order position score root')
fj_csv(out,'curves',[(1:n)' ids(:) V/10^16.13],strjoin(["index","position","k"+string(1:numel(z))]," "))
fj_csv(out,'curves_smooth',[(1:n)' ids(:) H/10^16.13],strjoin(["index","position","k"+string(1:numel(z))]," "))
fj_csv(out,'slope_scores',[ids(:) M],strjoin(["position","m"+string(1:numel(m))]," "))
end
