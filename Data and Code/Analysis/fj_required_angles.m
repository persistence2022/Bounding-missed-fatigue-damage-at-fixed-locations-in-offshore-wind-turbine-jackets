function R=fj_required_angles(c,b,X,m,out)
g=.999;guard=2e-9;
src=fullfile(c.out,'readings','frontier');
a=readmatrix(fullfile(src,'cover.csv'),'NumHeaderLines',1);
ad=readmatrix(fullfile(src,'adverse.csv'),'NumHeaderLines',1);
assert(size(a,1)==64512&&all(ad(1:5,1)==(1:5)'))
R=zeros(7,9);
for h=1:5
    keep=a(:,3+h)>=g;sec=unique(a(keep,1));assert(isscalar(sec))
    R(h,:)=[h ad(h,2:3) -1 sec min(a(keep,2)) max(sum(a(keep,2:3),2)) ...
            max(a(a(:,1)~=sec,3+h)) max(a(~keep,3+h))];
end
assert(isequal(R(1:5,5),[18;46;52;52;52]))
assert(all(R(3:4,7)<R(4:5,6)))
key=[4005 155789];sel=X(:,key+1);n=b.n;N=size(m,1);assert(N==8192)
[u,~,prior]=fj_design_upper(c,b,[1 2;1 2],sel');
ids=17*n+(1:n);other=setdiff(1:size(u,1),ids);
low=reshape(m(:,:,2,4:7),N,33,4);up=reshape(m(:,:,2,8:11),N,33,4);
grid=(0:N-1)'*360/N;y=m(:,:,2,1)*sel;
Y=reshape(permute(up,[1 3 2]),[],33)*sel;cap=max(reshape(Y,N,4,2),[],2);
den=max([prior;y],[],1);top=min(reshape(cap,N,2),m(:,:,2,3)*sel)./den+guard;
top=min(repelem(u(ids,:),N/n,1),top);assert(all(y./den<=top+1e-9,'all'))
W=[0 355.555;357.625 360];t=zeros(2,8);
for h=1:2
    take=top(:,h)>=g;
    assert(max(u(other,h))<g&&any(take))
    left=min(grid(take));right=max(grid(take))+360/N;
    if h==1
        r=left;s=W(h,2);left=s;
    else
        r=W(h,1);s=right;right=r;
    end
    assert(s>r&&s-r<360/N)
    [~,H,angles]=fj_interval(low,up,(r+s)/2,(s-r)/2+1e-8);
    assert(min(angles)<=r&&max(angles)>=s)
    extra=max(H*sel(:,h))/den(h)+guard;assert(extra<g)
    R(5+h,:)=[h+5 1 2 key(h) 18 left right max(u(other,h)) max([top(~take,h);extra;u(other,h)])];
    t(h,:)=[key(h) r s prior(h) den(h) extra max(u(other,h)) max(top(~take,h))];
end
assert(all(R(:,8:9)<g,'all'))
fj_csv(out,'necessary',R,'scenario map law vertex section lower_deg upper_deg other_cap exterior_cap')
fj_csv(out,'endcaps',t,'vertex start_deg stop_deg coarse_reference reference clipped_cap other_cap outside_cap')
sel=[1 6 7];left=max(R(sel,6));right=min(R(sel,7));assert(left<right)
width=[0 .5 .61 .625 1 1.025 1.035];req=[];summary=[];
for w=width
    lo=R(:,6)+w;hi=R(:,7)-w;
    req=[req;repmat(w,7,1) R(:,[1 5]) lo hi ceil(lo) floor(hi)];
    realok=(left+w<=right-w);intok=(ceil(left+w)<=floor(right-w));
    summary=[summary;w left+w right-w realok intok 6-realok 6-intok];
end
assert(isequal(summary(2:3,4:5),ones(2))&&isequal(summary(5,4:5),[1 0]))
assert(ceil(left+.5)==357&&floor(right-.5)==357)
fj_csv(out,'requirements',req,'radius_deg scenario section real_left real_right first_integer last_integer')
fj_csv(out,'intersection',summary,'radius_deg left_deg right_deg overlap integer_overlap minimum_real_bound minimum_integer_bound')
fj_csv(out,'caps',[grid top y./den],'start_deg cap_low_case cap_high_case node_low_case node_high_case')
end
