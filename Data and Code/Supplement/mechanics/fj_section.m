function f=fj_section(inp)
f=j6_frame(inp,1);
T=readmatrix(fullfile(inp,'table_A1.csv'),'NumHeaderLines',1);
assert(size(T,1)==60 && isequal(T(:,1),(1:60)'))
M=zeros(3,6,60);S=M;H=M;B=M;E=M;
a=zeros(60,3);v=a;z0=a;dim=zeros(60,6);ind=zeros(60,3);
for j=1:60
    node=T(j,2);e=T(j,3);k=T(j,4);toward=T(j,7);
    assert(f.M(e,1+k)==node && f.M(e,4)>0)
    D=T(j,11);t=T(j,12);p=f.P(f.M(e,4),:);
    assert(D>2*t && t>0 && abs(D-p(5))+abs(t-p(6))<1e-11);
    A=pi*t*(D-t); W=pi*(D^4-(D-2*t)^4)/(32*D);
    U=f.ABC(:,:,e); z=U(3,:);
    b=f.X(toward,:)-f.X(node,:);c=b-(b*z')*z;c=c/norm(c);s=cross(z,c);
    assert(norm([c;s;z]*[c;s;z]'-eye(3),'fro')<1e-12)
    M(1,3,j)=1e-6/A;
    M(2:3,4:5,j)=[cross(c,z);c]*U(1:2,:)'*(1e-6/W);
    S(:,:,j)=T(j,8:10)'.*M(:,:,j);
    h=f.Hb(:,:,e,k);
    H(:,:,j)=S(:,:,j)*h;
    B(:,:,j)=M(:,:,j)*h;
    gain=max(1,1000*t/16)^.25;
    E(:,:,j)=gain*S(:,:,j);
    a(j,:)=c;v(j,:)=s;z0(j,:)=z;
    dim(j,:)=[D t A W gain norm(b)];
    ind(j,:)=[node e k];
    r=[c;s;-c;-s]*U(1:2,:)';
    ref=[r(:,2),-r(:,1)]*(1e-6/W);
    assert(norm(ref-[eye(2);-eye(2)]*M(2:3,4:5,j),'fro')<1e-14)
end
f.tab=T;f.nom=M;f.sec=S;f.eff=E;f.H3=H;f.H0=B;
f.He=H.*reshape(dim(:,5),1,1,[]);
f.crown=a;f.quad=v;f.normal=z0;f.dim=dim;f.key=ind;
f.hj=[16 15 17 18];
for l=1:4
    ref=j6_maps(f,l);idx=f.hj(l);
    assert(ref.member==T(idx,3)&&T(idx,2)==6)
    assert(norm(ref.Q-M(:,:,idx),'fro')<1e-13);
end
assert(max([f.eq f.balance f.mixErr f.rigid])<1e-8 && max([f.diagErr f.relK])<1e-6)
end
