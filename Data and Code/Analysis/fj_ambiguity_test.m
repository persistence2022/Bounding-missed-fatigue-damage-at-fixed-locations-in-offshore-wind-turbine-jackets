function fj_ambiguity_test()
[d,w]=fj_error_ball(ones(3)-eye(3));
assert(max(abs(w(7,:)-1/3))<1e-13&&max(abs(d(7,:)-sqrt(1/3)))<1e-12)
assert(max(abs(d([3 5 6],:)-.5),[],'all')<1e-12)
u=[0;0;1;2;5];a=fj_error_ball((u-u').^2);
assert(all(a(3,:)==0)&&max(abs(a(31,:)-2.5))<1e-13)
Y=[1 1 .5;.5 1 1;1 .5 1];[bad,ok]=fj_conflicts(Y,.95);
assert(isequal(bad,7)&&all(ok(1:7))&&~ok(8))
assert(isequal(fj_conflicts(eye(3),.99),[3;5;6]))
assert(isempty(fj_conflicts(Y,.5)))
fprintf('All pairwise overlaps with a joint conflict. Verified radius %.10f.\n',d(7,1))
end
