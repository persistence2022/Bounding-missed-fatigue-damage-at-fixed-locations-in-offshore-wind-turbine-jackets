function f=fj_xframe(inp,ndiv,center)
if nargin<2,ndiv=1;end
if nargin<3,center=false;end
inp=fullfile(inp,'innwind');
settings=jsondecode(fileread(fullfile(inp,'options.json')));
A=readtable(fullfile(inp,'leg.csv'),'TextType','string');
B=readtable(fullfile(inp,'brace.csv'),'TextType','string');
pos=zeros(52,3);M=zeros(100,7);e=0;
ll=@(face,row)9*mod(face,4)+row;cc=@(face,row)36+4*mod(face,4)+row;
off=zeros(4,5);
for side=0:3
    C=[cosd(side*90) sind(side*90) 0;-sind(side*90) cosd(side*90) 0;0 0 1];
    pos(ll(side,1:9),:)=[A.radius_m zeros(9,1) A.elevation_LAT_m]*C;
    pos(cc(side,1:4),:)=[B.x_m B.y_m B.elevation_LAT_m]*C;
    for h=1:8
        e=e+1;M(e,:)=[ll(side,h) ll(side,h+1) A.segment_below_mm(h) A.thickness_mm(h) 1 side+1 h];
    end
    h=settings.base_chord_level;e=e+1;
    M(e,:)=[ll(side,h) ll(side+1,h) settings.base_chord_D_mm settings.base_chord_t_mm 2 side+1 h];
end
for side=0:3
    for j=1:4
        p=[ll(side,j+1),ll(side+1,j+2),ll(side+1,j+1),ll(side,j+2)];
        m=cc(side,j);
        x=A.radius_m(j+1);y=A.radius_m(j+2);
        exact=(y*pos(p(1),:)+x*pos(p(2),:))/(x+y);
        if side==0
            dz=pos(m,:)-exact;off(j,:)=[j dz norm(dz)];
        end
        if center,pos(m,:)=exact;end
        for k=1:4
            e=e+1;M(e,:)=[p(k) m B.core_D_mm(j) B.core_t_mm(j) 3 side+1 j];
        end
    end
end
assert(e==100 && size(unique(sort(M(:,1:2),2),'rows'),1)==100)
M(:,3:4)=M(:,3:4)*1e-3;assert(all(M(:,3)>2*M(:,4)))
E=settings.young_Pa;nu=settings.poisson;G=E/(2*(1+nu));
ids=@(j)6*(j-1)+(1:6);
n0=size(pos,1);n=n0+e*(ndiv-1);xyz=[pos;zeros(n-n0,3)];K=sparse(6*n,6*n);
arms=zeros(128,8);m=0;readout=cell(128,1);mapid=readout;mass=0;
for j=1:e
    p=M(j,1);q=M(j,2);
    v=pos(q,:)-pos(p,:);L=norm(v);z=v/L;
    x=[0 0 1]-z(3)*z;if norm(x)<1e-10,x=[1 0 0];end
    x=x/norm(x);U=[x;cross(z,x);z];assert(abs(det(U)-1)<1e-12)
    D=M(j,3);t=M(j,4);d=D-2*t;a=pi*(D^2-d^2)/4;I=pi*(D^4-d^4)/64;
    mass=mass+L*a*settings.steel_density_for_check_kgm3;r=(d/D)^2;
    eta=6*(1+nu)^2*(1+r)^2/((1+r)^2*(7+14*nu+8*nu^2)+4*r*(5+10*nu+4*nu^2));
    T=kron(eye(4),U);P=beam(E,G,a,I,eta,L/ndiv)*T;
    group=n0+(j-1)*(ndiv-1)+(1:ndiv-1);
    if ndiv>1,xyz(group,:)=pos(p,:)+(1:ndiv-1)'/ndiv.*v;end
    chain=[p group q];
    for h=1:ndiv
        ii=[ids(chain(h)),ids(chain(h+1))];K(ii,ii)=K(ii,ii)+T'*P;
    end
    if M(j,5)~=3,continue,end
    Q=zeros(3,6);Q(1,3)=1/a;Q(2,5)=-D/(2*I);Q(3,4)=-Q(2,5);
    for k=1:2
        m=m+1;
        if k==1,hh=1;else,hh=ndiv;end
        gain=max(1,t/.016)^.25;
        mapid{m}=[ids(chain(hh)),ids(chain(hh+1))];
        readout{m}=gain*1e-6*(2*k-3)*Q*P(6*(k-1)+(1:6),:);
        arms(m,:)=[m,j,k,M(j,k),M(j,6:7),t*1e3,gain];
    end
end
assert(m==128)
top=ll(0:3,1);base=ll(0:3,9);free=setdiff(1:n,[top base]);
L=sparse(6*n,6+6*numel(free));R=zeros(6*n,6);
for j=1:n
    x=xyz(j,:)-settings.load_point_m(:)';s=[0 -x(3) x(2);x(3) 0 -x(1);-x(2) x(1) 0];
    R(ids(j),:)=[eye(3) -s;zeros(3) eye(3)];
end
for j=top,L(ids(j),1:6)=R(ids(j),:);end
for j=1:numel(free),L(ids(free(j)),6+ids(j))=eye(6);end
rigid=norm(K*R,'fro')/(norm(K,'fro')*norm(R,'fro'));
A=L'*K*L;A=(A+A')/2;[~,ok]=chol(A);assert(ok==0)
u=1:6;w=7:size(A,1);k=full(A(u,u)-A(u,w)*(A(w,w)\A(w,u)));
T=diag([1e6 1e6 1e6 1e8 1e8 1e8]);g=[T;zeros(numel(w),6)];
q=A\g;V=L*q;P=K*V;reaction=zeros(6);
for j=base,reaction=reaction-R(ids(j),:)'*P(ids(j),:);end
balance=norm(T\(reaction-T),'fro');eq=norm((A*q-g)/T,'fro');
sym=norm(k-k','fro')/norm(k,'fro');
U=[0 -1 0;1 0 0;0 0 1];J=blkdiag(U,U);
W=diag(1./sqrt(diag(k)));cyclic=norm(W*(k-J'*k*J)*W,'fro');
assert(max([rigid balance eq sym cyclic])<1e-8)
H=zeros(3,6,128);
for h=1:128,H(:,:,h)=readout{h}*V(mapid{h},:)/T;end
f=struct('key',arms,'He',H,'xyz',pos,'members',M,'offset',off,'K',k,'mass',mass,...
    'conditions',settings,'checks',[rigid balance eq sym cyclic]);
end
function K=beam(E,G,A,I,kappa,L)
K=zeros(12); D=[1 -1;-1 1];
K([3 9],[3 9])=E*A/L*D;
K([6 12],[6 12])=G*2*I/L*D;
f=12*E*I/(kappa*G*A*L^2);
B=E*I/(L^3*(1+f))*[12 6*L -12 6*L;6*L (4+f)*L^2 -6*L (2-f)*L^2;...
    -12 -6*L 12 -6*L;6*L (2-f)*L^2 -6*L (4+f)*L^2];
ix=[1 5 7 11]; iy=[2 4 8 10]; S=diag([1 -1 1 -1]);
K(ix,ix)=B; K(iy,iy)=S*B*S;
end
