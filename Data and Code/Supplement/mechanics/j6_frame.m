function f = j6_frame(inputDir,ndiv)
if nargin<2, ndiv=1; end
assert(ndiv>0 && mod(ndiv,1)==0)
get=@(name) readmatrix(fullfile(inputDir,'structure',[name,'.csv']),'NumHeaderLines',1);
J=get('nodes'); M=get('members'); P=get('properties'); Kp=get('foundation');
RK=get('KBBt'); RC=get('rotations'); slots=get('output_slots');
X=J(:,2:4); nd0=size(X,1); nm=size(M,1); n=nd0+nm*(ndiv-1);
assert(isequal(M(26,2:4),[21 6 6]) && isequal(slots(1,2:4),[26 2 6]))
assert(isequal(J(:,1),(1:nd0)') && isequal(M(:,1),(1:nm)'))
K=sparse(6*n,6*n); C=zeros(3,3,nm); L=zeros(nm,1); kg=zeros(nm,1);
kap=kg; Erec=cell(nm,2); idrec=cell(nm,2);
dof=@(i)(i-1)*6+(1:6);
for e=1:nm
    j=M(e,2); b=M(e,3); v=X(b,:)-X(j,:); L(e)=norm(v); ez=v/L(e);
    ex=cross(ez,[0 0 1]);
    if norm(ex)<1e-12, ex=[1 0 0]; end
    ex=ex/norm(ex); ey=cross(ez,ex);
    U=[ex;ey;ez]; known=reshape(RC(e,2:10),3,3)';
    if U(1,:)*known(1,:)'<0, U(1:2,:)=-U(1:2,:); end
    assert(norm(U-known,'fro')<3e-6,'Direction cosine mismatch on M%d',e)
    C(:,:,e)=U;
    pr=P(M(e,4),:); E=pr(2); G=pr(3); D=pr(5); t=pr(6); d=D-2*t;
    A=pi*(D^2-d^2)/4; I=pi*(D^4-d^4)/64; kg(e)=A*L(e)*pr(4);
    nu=E/(2*G)-1; r=(d/D)^2;
    kap(e)=6*(1+nu)^2*(1+r)^2 / ((1+r)^2*(7+14*nu+8*nu^2)+4*r*(5+10*nu+4*nu^2));
    h=L(e)/ndiv; k=beam(E,G,A,I,kap(e),h);
    T=kron(eye(4),U); H=k*T; q=T'*H;
    mid=nd0+(e-1)*(ndiv-1)+(1:ndiv-1);
    path=[j mid b];
    for a=1:ndiv
        ii=[dof(path(a)),dof(path(a+1))];
        K(ii,ii)=K(ii,ii)+q;
        if a==1
            Erec{e,1}=-H(1:6,:); idrec{e,1}=ii;
        end
        if a==ndiv
            Erec{e,2}=H(7:12,:); idrec{e,2}=ii;
        end
    end
end
origin=[0 0 30];
T=sparse(6*n,6*n-12); R=zeros(6*n,6);
XX=[X;zeros(n-nd0,3)];
if ndiv>1
    for e=1:nm
        rows=nd0+(e-1)*(ndiv-1)+(1:ndiv-1);
        XX(rows,:)=X(M(e,2),:)+(1:ndiv-1)'/ndiv.*(X(M(e,3),:)-X(M(e,2),:));
    end
end
for j=1:n
    r=XX(j,:)-origin;
    S=[0 -r(3) r(2);r(3) 0 -r(1);-r(2) r(1) 0];
    R(dof(j),:)=[eye(3) -S;zeros(3) eye(3)];
end
T(1:18,1:6)=R(1:18,:); T(19:end,7:end)=speye(6*n-18);
rigid=norm(K*R,'fro')/(norm(K,'fro')*norm(R,'fro'));
for j=16:18
    ii=dof(j); K(ii,ii)=K(ii,ii)+Kp;
end
A=T'*K*T; A=(A+A')/2;
[~,s]=chol(A); assert(s==0);
a=1:6; b=7:size(A,1); W=-(A(b,b)\A(b,a));
Kt=full(A(a,a)+A(a,b)*W);
Scale=diag([1e6 1e6 1e6 1e8 1e8 1e8]);
Y=[eye(6);W]*(Kt\Scale); V=T*Y; reactions=zeros(6);
for j=16:18
    ii=dof(j); reactions=reactions+R(ii,:)'*Kp*V(ii,:);
end
balance=norm(Scale\(reactions-Scale),'fro');
eq=norm((A*Y-[Scale;zeros(numel(b),6)])/Scale,'fro');
diagErr=max(abs(diag(Kt)./diag(RK)-1));
relK=norm(diag(1./sqrt(diag(RK)))*(Kt-RK)*diag(1./sqrt(diag(RK))),'fro');
H=zeros(6,6,size(slots,1)); Hb=zeros(6,6,nm,2);
for e=1:nm
    for side=1:2
        Hb(:,:,e,side)=Erec{e,side}*V(idrec{e,side},:)/Scale;
    end
end
for i=1:size(slots,1),H(:,:,i)=Hb(:,:,slots(i,2),slots(i,3));end
ta=(0:60)'*0.17;
combo=[sin(ta),cos(1.9*ta),0.5+sin(2.3*ta),cos(ta+1),sin(3*ta),cos(4.1*ta)]*Scale;
ref=T*(A\[combo';zeros(numel(b),size(combo,1))]);
mixErr=0;
for i=1:size(slots,1)
    e=slots(i,2); side=slots(i,3);
    exact=Erec{e,side}*ref(idrec{e,side},:);
    mixErr=max(mixErr,norm(exact-H(:,:,i)*combo','fro')/norm(exact,'fro'));
end
f=struct('H',H,'Hb',Hb,'J',J,'X',X,'ABC',C,'M',M,'P',P,'L',L,'mass',kg,...
    'kappa',kap,'slots',slots,'K',Kt,'refK',RK,'rigid',rigid,'balance',balance,...
    'eq',eq,'mixErr',mixErr,'diagErr',diagErr,'relK',relK,'basis',V(1:nd0*6,:)/Scale);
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
