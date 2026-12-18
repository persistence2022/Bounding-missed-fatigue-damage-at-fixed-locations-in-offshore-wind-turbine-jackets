function err=fj_reference_guard(d,z)
B=readtable(fullfile(d.dest,'records.csv'),'TextType','string','VariableNamingRule','preserve');
assert(isequal(B(:,1:4),d.jobs(:,1:4))&&isequal(B.slot,d.jobs.slot),'fj:records','Changed record identities or order')
assert(isequal(B.weight,d.w)&&isequal(z.A.w,d.w)&&z.A.g==d.g,'fj:weight','Exposure or resolution no longer matches saved outputs')
Q=z.Q;
assert(size(Q,2)==10&&size(Q,3)==d.nr&&all(isfinite(Q)&Q>=0,'all'))
Y=sum(Q(:,1:5,:).*reshape(d.w,1,1,d.nr),3);
err=max(abs(Y-z.Y)./max(abs(Y),1e-30),[],'all');
assert(err<1e-12&&all(z.A.called(z.G.active))&&isequal(z.G.ids(:),z.A.sites(:)),'fj:derived','Saved annual values or membership are inconsistent')
assert(isequaln(z.A.Q(z.A.called,:,:),Q(z.A.called,:,:))||...
    max(abs(z.A.Q(z.A.called,:,:)-Q(z.A.called,:,:))./max(1e-25,Q(z.A.called,:,:)),[],'all')<1e-7)
end
