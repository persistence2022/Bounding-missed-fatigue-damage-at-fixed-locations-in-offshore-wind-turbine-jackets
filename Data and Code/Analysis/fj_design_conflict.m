function [bound,proof,edges]=fj_design_conflict(U,S)
m=size(S,1);H=ones(m);edges=zeros(m*(m-1)/2,4);t=0;
for j=1:m
    a=(j+1):m;if isempty(a),continue,end
    [v,k]=max(min(U(:,j),U(:,a)),[],1);
    H(j,a)=v;H(a,j)=v';
    h=numel(a);edges(t+(1:h),:)=[repmat(j,h,1) a' v' k'];t=t+h;
end
joint=min(U,[],2);I=S(:,1)==1;D=S(:,1)==2;
bound=[max(min(U(:,I),[],2)),1,max(min(U(:,D),[],2)),max(joint),1,1];
proof=zeros(6,4);
for k=[2 5 6]
    if k==2,valid=find(I)';degree=3;
    else,valid=1:m;degree=k-2;end
    best=1;sol=valid(1:degree);
    walk([],valid,0);
    bound(k)=best;proof(k,1:degree)=sol;
end
    function walk(cur,available,current)
        m0=degree-numel(cur);
        if m0==0
            if current<best,best=current;sol=cur;end
            return
        end
        if current>=best||numel(available)<m0,return,end
        for a0=1:(numel(available)-m0+1)
            q=available(a0);
            b=available(a0+1:end);b=b(H(q,b)<best);
            x=max([current,H(q,cur)]);
            if x<best,walk([cur,q],b,x);end
        end
    end
end
