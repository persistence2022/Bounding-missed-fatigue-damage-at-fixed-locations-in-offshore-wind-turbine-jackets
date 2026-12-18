function z=fj_joint_margin(A,forced,opt)
assert(size(A,2)==33 && ~isempty(A))
E=kron(eye(11),ones(1,3));ones11=ones(11,1);
[v,~,flag,~,d]=linprog([zeros(1,33) -1],[-A ones(height(A),1)],zeros(height(A),1),...
    [E zeros(11,1)],ones11,[zeros(33,1);-Inf],[],opt);
assert(flag==1)
w=normal(v(1:33));lo=min(A*w);
lambda=max(0,d.ineqlin);lambda=lambda/sum(lambda);
hi=sum(max(reshape(lambda'*A,3,11),[],1));assert(hi>=lo-1e-10&&hi-lo<1e-8)
left=w;right=w;r=0;other=lo;pair=0;
if lo>2e-9
    k=1;
elseif hi<-2e-9
    k=0;
else
    assert(numel(forced)==2);pair=forced(1);g=A(pair,:);
    assert(isequal(g,-A(forced(2),:)))
    H=A;H(forced,:)=[];
    if isempty(H)
        [x,~,flag0]=linprog(zeros(1,33),[],[],[E;g],[ones11;0],zeros(33,1),[],opt);
        assert(flag0==1)
    else
        [x,~,flag]=linprog([zeros(1,33) -1],[-H ones(height(H),1)],zeros(height(H),1),...
            [E zeros(11,1);g 0],[ones11;0],[zeros(33,1);-Inf],[],opt);
        assert(flag==1)
    end
    w=normal(x(1:33));assert(abs(g*w)<1e-9)
    left=turn(w,g,H,-1);right=turn(w,g,H,1);
    r=-(g*left)/(g*right-g*left);assert(r>0&&r<1)
    w=(1-r)*left+r*right;k=2;
    other=min([1;H*left;H*right]);assert(other>2e-9&&abs(g*w)<1e-10)
end
z=struct('status',k,'primal',lo,'dual',hi,'lambda',lambda,'w',w,'pair',pair,...
    'left',left,'right',right,'fraction',r,'other',other);
end

function x=turn(w,g,H,sgn)
[~,q]=max(reshape(sgn*g,3,11),[],1);m=zeros(33,1);m(q+3*(0:10))=1;
a=.15;
for j=1:40
    x=(1-a)*w+a*m;
    if min([1;H*x])>2e-9&&sgn*g*x>2e-9,return,end
    a=a*.5;
end
error('Failed to bracket a forced tie.')
end

function v=normal(x)
v=reshape(max(0,x),3,11);v=v./sum(v,1);v=v(:);
end
