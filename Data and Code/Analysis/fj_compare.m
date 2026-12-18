function D=fj_compare(j,others,B,Y,rv,zv,mode,tol)
if nargin<8,tol=2e-8;end
if nargin<7,mode="classify";end
classify=mode=="classify";k=numel(others);ncheck=0;lp=0;
if k==0
    [v,r]=max(Y(:,j));D=struct('status',1,'L',0,'U',0,'q',[],...
        'weight',[rv(r) zv(r) 1 v 1/v],'cuts',0,'knots',0,'lp',0,'stop',"sole");
    return
end
pos=Y(:,j)>0;Z=Y(pos,j);A=Y(pos,others)./Z;r=rv(pos);z=zv(pos);
assert(all(isfinite(A),'all') && all(A>=0,'all') && ~isempty(A))
lo=0;hi=Inf;qbest=zeros(k,1);qbest(1)=1;W=[];source="gap";
for it=1:500
    bestsingle=false;
    if it==1
        [ua,rr]=min(max(A,[],2));
        if classify && ua<1-tol
            hi=ua;W=[r(rr),z(rr),1,Z(rr),1/Z(rr)];source="one law";break
        end
        [ma,l]=max(min(A,[],1));
        if classify && ma>1+tol
            q=zeros(k,1);q(l)=1;bestsingle=true;
            hi=ua;W=[r(rr),z(rr),1,Z(rr),1/Z(rr)];
        end
    end
    if ~bestsingle
        [q,~,p,u]=fj_game(A);lp=lp+1;
        if u<hi
            hi=u;ix=p>0;W=[r(ix),z(ix),p(ix),Z(ix),p(ix)./Z(ix)];
        end
        if classify && hi<1-tol,source="mixture";break,end
    end
    [v,c,kn]=fj_separate(B(j,:),B(others,:),q);ncheck=ncheck+kn;
    if v>=lo,lo=v;qbest=q;end
    if classify && lo>1+tol,source="common bound";break,end
    if hi-lo<=1e-9*max(1,hi),break,end
    c=c(c(:,3)<hi-1e-10*max(1,hi),:);
    c=c(~ismember(c(:,1:2),[r,z],'rows'),:);
    if isempty(c)
        if bestsingle,continue,end
        source="numerical bracket";break
    end
    V=zeros(size(c,1),k);J=zeros(size(c,1),1);
    for m=1:size(c,1)
        d=fj_row(B(j,:),c(m,1),c(m,2));
        V(m,:)=fj_row(B(others,:),c(m,1),c(m,2))/d;J(m)=d;
    end
    A=[A;V];Z=[Z;J];r=[r;c(:,1)];z=[z;c(:,2)];
end
assert(hi>=lo-1e-7*max(1,hi) && ~isempty(W) && abs(sum(W(:,3))-1)<1e-9)
s=0;if lo>1+tol,s=-1;elseif hi<1-tol,s=1;end
if it==500,source="iteration bracket";end
D=struct('status',s,'L',lo,'U',hi,'q',qbest,'weight',W,'cuts',size(A,1)-nnz(pos),...
    'knots',ncheck,'lp',lp,'stop',source);
end
