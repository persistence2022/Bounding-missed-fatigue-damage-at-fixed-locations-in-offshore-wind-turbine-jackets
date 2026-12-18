function [Q,trace]=fj_sector_game(X,f,y,l,initial,J,p36,a,w,short)
g=.999003;goal=.999020;N=4096;
A=reshape(y(:,:,l,4:7),N,33,4);H=reshape(y(:,:,l,8:11),N,33,4);
Z=f{2}.hi{l};arcs=f{2}.arc{l};col=f{2}.col{l};
assert(isequal(J(:,3:4),[arcs col])&&isequal(unique(arcs),f{2}.ix{l}))
nv=size(X,2);s=size(p36,1);n=s+3;M=zeros(3,nv,3);
for j=1:3
    M(j,:,1)=read_min(A,H,X,a(j),w);
end
P=[p36;M(:,:,1)];initial=initial./sum(initial,2);
if s==2,initial=[initial(:,1)/2 initial(:,1)/2 initial(:,2:4)];end
assert(size(initial,2)==n&&max(abs(sum(initial,2)-1))<1e-12)
use=1:size(Z,1);
if short,use=find(arcs>=895&arcs<=899);end
assert(~isempty(use));Q0=zeros(numel(use),18);
for b=1:numel(use)
    i=use(b);z=Z(i,:)*X;
    [v,L,v0,t,k]=fj_row_game(P,z,initial(i,:),goal);
    Q0(b,:)=[arcs(i) col(i) 1024 arcs(i) col(i) 0 0 0 v0 v t k-1 L zeros(1,6-n)];
end
need=unique(Q0(Q0(:,10)<g,1));
trace=Q0;Q=Q0(~ismember(Q0(:,1),need),:);
if isempty(need),return,end
for j=1:3
    for dir=1:2
        M(j,:,dir+1)=read_min(A,H,X,a(j)+(dir-1.5)*w,w/2);
    end
    assert(max(abs(min(M(j,:,2:3),[],3)-M(j,:,1)))<1e-9)
end
boxes=1+double(dec2bin(0:7,3)-'0');U=zeros(8*16*numel(need),18);h=0;
for par=reshape(need,1,[])
    for sub=(par-1)*4+(1:4)
        for j=1:4
            ix=find(arcs==par&col==j);assert(isscalar(ix))
            z=H(sub,:,j)*X;
            [v,L,v0,t,k]=fj_row_game(P,z,initial(ix,:),goal);
            line=[par j 4096 sub j 0 0 0 v0 v t k-1 L zeros(1,6-n)];
            trace=[trace;line];
            if v>=g
                h=h+1;U(h,:)=line;
            else
                for m=1:8
                    q=boxes(m,:);
                    B=[p36;M(1,:,1+q(1));M(2,:,1+q(2));M(3,:,1+q(3))];
                    [r,z0,v1,t1,k1]=fj_row_game(B,z,L,goal);
                    h=h+1;U(h,:)=[par j 4096 sub j q v1 r t1 k1-1 z0 zeros(1,6-n)];
                end
            end
        end
    end
end
Q=[Q;U(1:h,:)];
end

function v=read_min(A,H,X,centre,w)
L=fj_interval(A,H,centre,w+1e-10);v=zeros(1,size(X,2));
for i=1:16384:numel(v)
    ix=i:min(i+16383,numel(v));v(ix)=min(L*X(:,ix),[],1);
end
end
