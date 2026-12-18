function [Y,k]=fj_values(d,Q)
w=d.w;[n,~,nr]=size(Q);ids=(1:n)';
header='M3 M5 air cp free largest_range cycles total_variation above_air above_cp';
rows=cell(nr,1);
for r=1:nr
    rows{r}=[ids repmat(r,n,1) Q(:,:,r)];
end
fj_csv(d.dest,'record_values',vertcat(rows{:}),"position slot "+header)
Y=sum(Q.*reshape(w,1,1,nr),3);Y(:,6)=max(Q(:,6,:),[],3);
fj_csv(d.dest,'fixed', [ids Y],"position "+header)
Y=Y(:,1:5);[a,p]=max(Y,[],1);individual=max(Q(:,1:5,:),[],1);
b=sum(individual.*reshape(w,1,1,nr),3);c=zeros(1,5);
for i=unique(d.jobs.group(:))'
    mask=d.jobs.group==i;F=sum(Q(:,1:5,mask).*reshape(w(mask),1,1,[]),3);
    c=c+max(F,[],1);
end
k=[(1:5)' p(:) a(:) c(:) b(:) c(:)./a(:) b(:)./a(:)];
assert(all(k(:,5)>=k(:,4)*(1-1e-8)) && all(k(:,4)>=k(:,3)*(1-1e-8)))
fj_csv(d.dest,'fixed_vs_moving',k,'law position fixed by_group by_record group_ratio record_ratio')
end
