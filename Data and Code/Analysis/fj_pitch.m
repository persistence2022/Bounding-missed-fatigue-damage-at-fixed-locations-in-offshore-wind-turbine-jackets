function fj_pitch(c,selector)
if nargin<2,selector="";end
if selector=="test",small();return,end
if selector=="demo",c.out=fullfile(c.record,'pilot');selector="pilot";end
if selector=="",selector=["R","T"];end
for source=selector
    timer=tic;root=fullfile(c.out,'local','clearance',source);out=fullfile(root,'pitch');
    z=readmatrix(fullfile(root,'scores.csv'),'NumHeaderLines',1);
    m=readmatrix(fullfile(root,'summary.csv'),'NumHeaderLines',1);
    comparison=[];leave=[];bound=[];shown=[];phases=[];n=1024;
    for cap=[0 20]
        F=[];
        for k=1:3
            q=z(z(:,2)==k,:);
            for j=7:size(q,2)
                M=fj_gate_rows(q(:,j),q(:,3),q(:,5),q(:,6),cap);
                F=[F;M];
            end
        end
        r=m(m(:,1)==cap&m(:,2)==2,:);
        assert(height(r)==3 && all(height(F)==r(:,5)))
        [mx,index]=maxk(F,2,2);assert(all(mx(:,1)==1))
        omit=ones(n,1);why=zeros(n,1);
        for i=1:size(F,1)
            s=index(i,1);
            if mx(i,2)<omit(s),omit(s)=mx(i,2);why(s)=i;end
        end
        leave=[leave;repmat(cap,n,1) (1:n)' (0:n-1)'*360/n omit why];
        sizes=unique([r(:,8);8;16;32;64])';
        for k=sizes
            ix=round((0:k-1)*n/k);
            phase=0:n-1;idx=1+mod(phase'+ix,n);
            w=ones(n,1);[~,ord]=sort(sum(F,2),'ascend');
            for j=reshape(ord,1,[])
                cur=reshape(F(j,idx(:)),n,k);
                w=min(w,max(cur,[],2));
            end
            [v,best]=max(w);
            comparison=[comparison;cap k v best-1 median(w) min(w) w(1)];
            phases=[phases;repmat([cap k],n,1) phase' w];
        end
        x=unique(F(:));v0=1;
        for h=[1 2 3 4 6 8 12 16 24 32 64]
            [v,sol,nodes,steps]=highest(F,h,x,v0);
            assert(v<=v0 && min(max(F(:,sol),[],2))==v && valid(n,sol,h))
            [~,ii]=min(max(F(:,sol),[],2));
            bound=[bound;cap h h*360/n v numel(sol) ii nodes steps];
            shown=[shown;repmat([cap h],numel(sol),1) sol(:) (sol(:)-1)*360/n];
            v0=v;
        end
        fprintf('%s cap %g. Loss after one exclusion %.5g, separation 2 to 64 recovery %.5g to %.5g. %.1f s.\n',...
            source,cap,1-min(omit),bound(end-9,4),v0,toc(timer))
    end
    fj_csv(out,'grid',comparison,'cap_mm count best shift median worst origin')
    fj_csv(out,'phases',phases,'cap_mm count shift recovery')
    fj_csv(out,'leave',leave,'cap_mm station angle_deg recovery_without critical_row')
    fj_csv(out,'bound',bound,'cap_mm separation angle_deg optimal count_one_solution critical_row nodes iterations')
    fj_csv(out,'shown',shown,'cap_mm separation station angle_deg')
end
end
function [v,sol,nodes,steps]=highest(F,h,x,v0)
lo=1;hi=find(x<=v0,1,'last');sol=1;nodes=0;steps=0;
while hi>lo
    a=ceil((hi+lo)/2);
    if x(a)<(x(hi)+x(lo))/2,a=find(x>=(x(hi)+x(lo))/2,1);a=max(lo+1,a);end
    [s,t]=feasible(F>=x(a),h);nodes=nodes+t;steps=steps+1;
    if isempty(s)
        hi=a-1;
    else
        sol=sort(s);lo=find(x==min(max(F(:,sol),[],2)),1);
    end
end
v=x(lo);
if v==x(1) && min(F(:,1))>x(1),error('Initial solution violation');end
end
function [s,depth]=feasible(A,h)
n=size(A,2);depth=0;
s=visit((1:size(A,1))',true(1,n),[]);
    function z=visit(left,ok,chosen)
        depth=depth+1;
        if isempty(left),z=chosen;return,end
        avail=find(ok);[best,b]=min(sum(A(left,avail),2));z=[];
        if best==0,return,end
        options=avail(A(left(b),avail));[~,o]=sort(sum(A(left,options),1),'descend');
        for j=reshape(options(o),1,[])
            go=ok;go(1+mod(j-1+(1-h:h-1),n))=false;
            z=visit(left(~A(left,j)),go,[chosen j]);
            if ~isempty(z),return,end
        end
    end
end
function k=valid(n,j,h)
t=sort(j(:));k=all(diff([t;t(1)+n])>=h);
end
function small()
rng(38947,'twister');cnt=0;
for n=6:10
    for j=1:4
        F=randi([0 8],7,n)/8;F(:,1:j)=max(F(:,1:j),.125);F=F./max(F,[],2);
        F(1,:)=0;F(1,n)=1;
        F(2,:)=0;F(2,1)=1;
        if j==4,F(1,1:n-1)=.4;F(2,2:n)=.6;end
        top=1;
        for h=1:floor(n/2)
            [v,S]=highest(F,h,unique(F(:)),top);
            top=v;best=0;
            for w=1:(2^n-1)
                t=find(bitget(w,1:n));
                if valid(n,t,h),best=max(best,min(max(F(:,t),[],2)));end
            end
            assert(best==v && valid(n,S,h) && min(max(F(:,S),[],2))==v);cnt=cnt+1;
        end
    end
end
fprintf('%d small circular spacing cases passed.\n',cnt)
end
