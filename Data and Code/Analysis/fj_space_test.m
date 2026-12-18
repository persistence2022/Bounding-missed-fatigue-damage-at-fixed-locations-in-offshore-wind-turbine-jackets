function fj_space_test(c)
root=fullfile(c.out,'theory','transfer');
z=linspace(.75,1.12,371)';[~,lim,k]=fj_dilation(1);z=unique([z;lim;1/k(2);1/k(1);200/201]);
[m,~,~]=fj_dilation(z);x=unique([logspace(-2,2,1901)';k(1:2)';1./z]);a=k(1);b=k(2);
f=@(u)min(u.^3,u.^5);g=f(x);ix=x>a&x<b;g(ix)=k(3)*x(ix)-k(4);
truth=max(f(x*z')./g,[],1)';
assert(max(abs(m-truth))<5e-13 && abs(fj_dilation(lim)-1)<1e-12)
assert(all(diff(m)>0)&all(m(z<lim)<1)&all(m(z>lim)>1))
fj_csv(root,'factor',[z m truth z.^3 z.^5],'gauge sharp_factor direct cubic fifth')
fj_csv(root,'tangent',[x f(x) g k(3)*x-k(4)],'range sharp minorant tangent')
P=[0 0;.94 1.07;0 0;1.07 .94;0 0];W=[1 0;0 1;100/201 100/201];H=P*W';
score=zeros(3,4);r=cell(3,1);
for i=1:3
    [q0,r{i}]=fj_range(H(:,i));
    score(i,:)=[i q0(1:2) fj_law(r{i},1)];
end
assert(score(3,2)<min(score(1:2,2))&&score(3,3)<min(score(1:2,3)))
assert(score(3,4)>max(score(1:2,4)) && abs(score(3,4)-2)<1e-13)
fj_csv(root,'opposed',[(0:4)' H],'sample first second target')
fj_csv(root,'loss',score,'row third fifth sharp')
B=zeros(3,6,7);B(1,:,1)=[100/201 -100/201 0 0 0 0];
for j=1:6,B(1,j,j+1)=1;end
[L,~,~,U]=fj_spacegauge(B,1,8);assert(max(abs(L(:,4)-200/201))<1e-8 && abs(U(3)-200/201)<1e-8)
ext=unique([.85;.92;.965;.988;.99;1;1.05;1.12;lim]);
check=[];
for j=1:length(ext)
    y=ext(j);
    for n=[5 12 32 100 1000 10000]
        alpha=max(0,min(1,(1/y-a)/(b-a)));
        t=round(n*alpha)/n;
        ratio=f(y*((1-t)*a+t*b))/((1-t)*f(a)+t*f(b));
        v=fj_dilation(y);
        if y<=1/b,ratio=f(1)/f(1/y);end
        if y>=1/a,ratio=f(1)/f(1/y);end
        assert(ratio<=v+1e-12);
        if n==10000,assert(abs(ratio-v)<5e-5);end
        check=[check;y n alpha t ratio v v-ratio];
    end
end
fj_csv(root,'attainment',check,'gauge dimension fraction exact_fraction ratio upper gap')
fj_json(fullfile(root,'sharp.json'),struct('a',a,'b',b,'slope',k(3),'offset',k(4),'threshold',lim,...
    'gauge',200/201,'scores',score,'loss',1-score(1,end)/2,'grid_error',max(abs(m-truth))));
fprintf('Sharp transfer threshold %.12g. Interior-row sharp-law loss %.9g.\n',lim,1-score(1,end)/2)
end
