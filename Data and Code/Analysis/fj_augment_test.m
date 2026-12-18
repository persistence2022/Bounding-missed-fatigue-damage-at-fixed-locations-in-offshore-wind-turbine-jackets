function fj_augment_test(c)
A=[100 1;1 100;67 67;50 50];n=size(A,1);S=cell(n,2);Q=zeros(n,10,2);
for i=1:n
    for j=1:2
        x=[repmat([0 1],1,A(i,j)) 0]';[Q(i,:,j),S{i,j}]=fj_range(x);assert(Q(i,1,j)==A(i,j))
    end
end
K={};test=[1 0;0 1;1 1];
for b=1:3
    t=logical(test(b,:));K{b}=struct('S',{S(:,t)},'Q',Q(:,:,t),'active',(1:n)');
end
goals=[.99 .95 .90];record=[];
for u=goals
    [x,z]=fj_augment_solve(K,[1,2],[],u);assert(isequal(x,[1;2]) && z(7))
    v=fj_retain(S,Q,(1:n)',x);expect=101/134;
    assert(abs(v.U-expect)<1e-10&&abs(v.L-expect)<1e-10)
    [y,h]=fj_augment_solve(K,3,x,u);assert(isequal(y,[1;2;3]) && h(4)==1 && h(7))
    [t,d]=fj_augment_solve(K,3,[1;2;4],u);assert(numel(t)==4&&d(4)==1&&d(7))
    [free,g]=fj_augment_solve(K,3,[],u);assert(numel(free)==3&&g(7))
    [same,q]=fj_augment_solve(K,3,y,u);assert(isequal(y,same)&&q(4)==0&&q(7))
    record=[record;u,numel(x),v.L,v.U,numel(y),d(4),numel(t),numel(free),q(4)];
end
fj_csv(fullfile(c.record,'analytic','augmentation'),'proof',record,'threshold separate pooled_lower pooled_upper repaired addition pinned free already_sufficient')
fprintf('Mixture example. Separate 2, joint 3, ratio 101/134. Pinned nonwinner costs one more.\n')
end
