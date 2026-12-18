function fj_extension(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if isscalar(selector)&&selector=="",selector=["X","T_D","T_I","R_D","R_I","W_D","W_I"];end
if isscalar(selector)&&selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');selector=["pilot_D","pilot_I"];
end
for name=selector
    [S,Q,d,G]=fj_restore(c,name);a=load(fullfile(d.dest,'families.mat'),'E');
    fprintf('Material and exposure decompositions on %s.\n',name)
    fj_scope(S,Q,d.w,G,a.E,fullfile(d.dest,'scope'),c.margin);
    fj_minset(S,Q,G,[.99 .95 .90],fullfile(d.dest,'budget'));
    clear S Q G a
end
end
