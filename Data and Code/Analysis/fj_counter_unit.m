function fj_counter_unit(c)
rng(15127,'twister')
f=fj_section(c.data);s=diag([1e6 1e6 1e6 1e8 1e8 1e8]);
H=reshape(permute(f.He,[1 3 2]),180,6);w=repmat([1 sqrt(.5) sqrt(.5)],1,60);
[Q,~]=qr((H.*w')*s,0);t=[0;1;0];L=randn(2,6)*s;P=L*H';
b=17*randn(1,180);b=(b-b*Q*Q')./w;
obj=struct('X',reshape(t*(P(2,:)+b),3,3,60),'I',t*L(1,:));
[X,E]=fj_counter_record(obj,f,32,2,true);
Z=[P(1,:);P(2,:);P(1,:)+b;P(2,:)+b;P(1,:)-b;P(2,:)-b;diff(P);b];
ang=(0:31)'*(2*pi/32);V=[ones(size(ang)) cos(ang) sin(ang)];
r=reshape(abs(V*reshape(Z',3,[])),[],8);
expect=zeros(size(r,1),3,8);
for k=1:3
    v=r.^3/10^c.intercepts(k);
    if k~=3,v=min(v,r.^5/10^c.low_range_intercept);end
    expect(:,k,:)=v;
end
err=max(abs(X(:,:,:,2)-expect),[],'all')/max(expect,[],'all');
assert(err<1e-10)
dest=fullfile(c.record,'analytic','factorial');
fj_csv(dest,'fixture',[err max(E(:,11)) max(E(:,12)) numel(expect)],'max_scaled_error orthogonality closure scores')
end
