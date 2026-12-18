function [U,A,C,info]=fj_sector(S,w)
g=size(S,1);nr=size(S,2);w=w(:);assert(nr==numel(w) && all(w>0) && mod(g,2)==0 && g>=4)
D=2*pi/g;scale=1/cos(D/2);L=(1:g)';R=[2:g 1]';O=mod(L-1+g/2,g)+1;
Az=10^16.13;A3=10.^[12.48 12.18 12.03];K=sqrt(Az./A3(1:2));
A=zeros(g,3);u=zeros(g,3);third=zeros(g,1);fifth=third;
Ha=zeros(g,3,2);Hb=Ha;
for r=1:nr
    top=cell(g,1);h=zeros(g,2);
    for j=1:g
        s=S{j,r};if isempty(s),top{j}=0;continue,end
        y=s(:,1);n=s(:,2);a=n'*y.^3;b=n'*y.^5;
        third(j)=third(j)+w(r)*a;fifth(j)=fifth(j)+w(r)*b;
        d=n'*min(y.^3./A3(1:2),y.^5/Az);
        A(j,:)=A(j,:)+w(r)*[d a/A3(3)];
        yl=scale*y;
        z=min(yl.^3./A3(1:2),yl.^5/Az)+2*max(yl-K,0).*(K.^4/Az);
        u(j,:)=u(j,:)+w(r)*[(n'*z)/scale a*scale^2/A3(3)];
        h(j,:)=2*n'*(y>K);
        top{j}=[0;cumsum(sort(repelem(y,2*n),'descend'))];
    end
    for j=1:g
        prev=mod(j-2,g)+1;next=R(j);
        for e=1:2
            k=h(j,e);if k==0,continue,end
            p=top{j}(k+1);h0=(p+top{O(j)}(min(k+1,end)))/2;
            lp=top{prev}(min(k+1,end));rp=top{next}(min(k+1,end));
            fac=w(r)*K(e)^4/Az;
            co=fac*(p+h0);base=fac*(-h0-k*K(e));
            sgn=(cos(D)*p-(1-cos(D))*h0)/sin(D);
            Ha(j,:,e)=Ha(j,:,e)+[co fac*(sgn-lp/sin(D)) base];
            Hb(j,:,e)=Hb(j,:,e)+[co fac*(sgn-rp/sin(D)) base];
        end
    end
end
U=zeros(g,3);C=zeros(g,8);
U3=peak(lift(third*scale^2,D,R,O),D);U5=peak(lift(fifth*scale^4,D,R,O),D);
C(:,1:2)=[U3 U5];guard=[0,0,0];
for e=1:3
    q=lift(u(:,e),D,R,O);
    if e==3,U(:,e)=peak(q,D);continue,end
    left=Ha(:,:,e);right=Hb(R,:,e);
    right=right*[cos(D) sin(D) 0;sin(D) -cos(D) 0;0 0 1];
    p0=peak(q,D);p1=peak(q-left,D);p2=peak(q-right,D);
    bare=min(U3/A3(e),U5/Az);
    U(:,e)=min([p0,p1,p2,bare],[],2);
    C(:,3*e:3*e+2)=[bare,p0,min(p1,p2)];
    guard(e)=min(U(:,e)-max(A(:,e),A(R,e)));
end
floor0=max(A,A(R,:));
assert(all(floor0<=U+1e-9*max(floor0,realmin),'all'))
U=max(U,floor0);info=struct('scale',scale,'gap',guard);
end
function q=lift(v,D,R,O)
c=min(v(O)-v,v(O(R))-v(R))/2;
a=v+c;b=v(R)+c;
q=[a (b-a*cos(D))/sin(D) -c];
end
function y=peak(q,D)
a=q(:,1);b=q(:,2);c=q(:,3);
y=max(a+c,a*cos(D)+b*sin(D)+c);
t=mod(atan2(b,a),2*pi);ii=t<=D;
y(ii)=max(y(ii),hypot(a(ii),b(ii))+c(ii));
y=y+5e-11*(abs(a)+abs(b)+abs(c));
end
