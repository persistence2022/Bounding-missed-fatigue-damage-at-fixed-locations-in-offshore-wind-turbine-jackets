function [S,Q,d,G]=fj_restore(c,name)
d=fj_cases(c,name);z=load(fullfile(d.dest,'reference.mat'),'Q','t','G','A','Y');
fj_reference_guard(d,z);
Q=z.Q;G=z.G;S=cell(size(Q,1),size(Q,3));t=fj_key(c,d);
assert(isequal(z.t.counts,t.counts),'Inputs, code or platform changed. Regenerate %s.',name)
for r=1:d.nr
    p=fullfile(c.cache,'oracles',t.counts(r));v=jsondecode(fileread(p+".json"));
    assert(v.key==t.counts(r) && string(v.sha256)==fj_hash(p+".mat"))
    a=load(p+".mat",'s','tag','q');
    assert(a.tag==t.counts(r) && isequal(a.q,Q(:,:,r)));S(:,r)=a.s(:);
end
end
