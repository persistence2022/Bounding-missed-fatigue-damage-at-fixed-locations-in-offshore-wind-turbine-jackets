function fj_exchange_test()
Y=[1 .5;.4 1;.8 .7];Y=[Y repmat(Y(:,1),1,9)];
[U,V,P]=fj_exchange_rule(Y,[22;33;44]);
assert(U(1,4)==44&&U(1,5)==.7&&U(1,7)==.5&&U(2,5)==1&&U(3,5)==1&&U(5,5)==.7)
assert(V(2,2)==33 && P(1,3)==.7)
M=struct('B',repmat(eye(6),1,1,6),'G',zeros(36,6));
x=reshape(sin((1:3600)*sqrt(2)),100,6,6);q=struct('I',zeros(100,6),'J6',x.*1e6);
[Z,L]=fj_exchange_field(q,M);assert(max(L(:,4:6),[],'all')<1e-10)
for k=1:10
    u=reshape(Z{k+1},100,6,5);v=cat(3,u,Z{12}-sum(u,3));v=v-mean(v,1);w=x-mean(x,1);
    h=reshape(v,600,6);g=reshape(w,600,6);
    assert(norm(h*h'-g*g','fro')<1e-8)
end
fprintf('Cut exchange partitions, common decisions and lag identities passed.\n')
end
