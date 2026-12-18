function fj_window_tests(c)
P=[1 0 1;0 1 2];y=[1 1 .5];
[a,w,i,t]=fj_row_game(P,y,[1 0],1);
assert(abs(a-.5)<1e-10&&max(abs(w-.5))<1e-10&&i==0&&t>=2)
[b,v,h,n]=fj_row_game([P;.25 .25 .25],y,[0 0 1],.4999);
assert(abs(b-.5)<1e-10&&h==.25&&v(3)<1e-10)
[d,u,~,k]=fj_row_game([P;ones(1,3)],y,[0 0 1],.999);
assert(d==1&&u(3)==1&&k==0)
r=[.5;1];left=355.555+r;right=357.625-r;
assert(all(left<=right)&&isequal(ceil(left)<=floor(right),[true;false]))
fj_csv(fullfile(c.record,'analytic','shares'),'row_game',[.5 a i t;.5 b h n;1 d 1 k],...
    'truth attained initial solves')
end
