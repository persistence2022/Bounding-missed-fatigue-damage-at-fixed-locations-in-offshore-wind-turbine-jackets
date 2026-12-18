function fj_rounding(c,mode)
if nargin<2,mode="";end
if mode=="test"
    L=ones(8,3,4);L(:,:,1)=0;L(:,:,3)=0;
    [B,C,t]=fj_interval(L,L,0,10);
    assert(isequal(B,C)&&min(B,[],'all')==0&&min(t)==-10&&max(t)==10)
    assert(abs(max(B,[],'all')-sind(10)/sind(22.5))<1e-14)
    [B,C,t]=fj_interval(L,2*L,12.25,0);
    assert(all(abs(B-sind(12.25)/sind(22.5))<1e-13,'all')&&isequal(C,2*B)&&all(t==12.25))
    fj_csv(fullfile(c.record,'analytic','shares'),'window',[t B C],'degrees low1 low2 low3 high1 high2 high3')
    return
end
base=fullfile(c.out,'readings');folder=fullfile(base,'frontier');n=1024;N=4096;
out=fullfile(base,'precision');delta=[0 .25 .5 1 2 3];seq=1:3;
if mode=="demo",delta=.5;seq=2;out=fullfile(c.record,'reduced','precision');end
b=fj_share_bank(c,n);f=b.f;
a=readmatrix(fullfile(folder,'sites.csv'),'NumHeaderLines',1);sites=a(a(:,1)==5,[2 4]);
assert(isequal(sites(:,1),[18;52;52;52;46]))
q=[sites(:,2) round(sites(:,2))];fj_csv(out,'centres',[sites(:,1) q],'section exact_deg rounded_deg')
a=readmatrix(fullfile(base,'focus','I52.csv'),'NumHeaderLines',1);y=reshape(a(:,3:end),N,33,3,11).*b.w;
theta=readmatrix(fullfile(folder,'proof.csv'),'NumHeaderLines',1);
X=zeros(33,3^11);ids=0:size(X,2)-1;
for j=1:11
    idx=3*(j-1)+1+mod(floor(ids/(3^(j-1))),3);
    X(idx+ids*33)=1;
end
assert(all(sum(X,1)==11))
top=[];tags=[];weights=[];count=0;
for l=seq
    h=theta(theta(:,1)==5&theta(:,2)==l,:);
    assert(isequal(h(:,3),f{2}.arc{l})&&isequal(h(:,4),f{2}.col{l}))
    lam=h(:,8:11);assert(max(abs(sum(lam,2)-1))<1e-12&&min(lam,[],'all')>=0)
    lam=lam./sum(lam,2);
    Y=cell(3,1);peak=Y;
    for j=1:3
        Y{j}=f{j}.hi{l}*X;
        if j==2,nn=unique(reshape((f{j}.ix{l}-1)*4+(1:4),[],1));r=y(nn,:,l,1);
        else,r=f{j}.node{l};end
        peak{j}=max(r*X,[],1);
    end
    for a0=1:2
        for w=delta
            slots=[1 2 2 2 3];M=zeros(5,size(X,2));U=M;
            R=cell(5,1);T=R;
            for j=1:5
                code=slots(j);
                if code==2,A=reshape(y(:,:,l,4:7),N,33,4);H=reshape(y(:,:,l,8:11),N,33,4);
                else
                    A=reshape(f{code}.L(:,:,l,:),n,33,4);H=reshape(f{code}.U(:,:,l,:),n,33,4);
                end
                [L,R{j},T{j}]=fj_interval(A,H,q(j,a0),w);
                M(j,:)=min(L*X,[],1);U(j,:)=min(R{j}*X,[],1);
            end
            [m1,t1]=min(M(1,:)./max(Y{1},[],1));
            [m3,t3]=min(M(5,:)./max(Y{3},[],1));
            row=(lam*M(1:4,:))./Y{2};[m2,k]=min(row(:));
            [brow,t2]=ind2sub(size(row),k);clear row
            lo=min([m1 m2 m3])-2e-9;
            [~,pi0]=min(max(U(1:4,:),[],1)./max(peak{1},peak{2}));
            [~,pd]=min(U(5,:)./peak{3});ix=[pi0 pd];
            count=count+1;
            top(count,:)=[a0 l w m1 m2 m3 lo t1-1 t2-1 t3-1 brow];
            fprintf('Window %d law %d width %6.3f retained >= %.9f\n',a0,l,w,lo)
            for path=1:2
                x=X(:,ix(path));v=zeros(1,5);ang=q(:,a0)';
                for j=find([1 1 1 1 2]==path)
                    [v(j),ind]=min(R{j}*x);ang(j)=T{j}(ind);
                end
                tags=[tags;count path l ix(path)-1 ang v];
                weights=[weights;x'];
            end
        end
    end
end
[H,~,peak,pt]=fj_design_upper(c,b,tags(:,2:3),weights);
witness=[];
for j=1:numel(peak)
    sel=tags(j,5:9);v=tags(j,10:14)/peak(j);path=tags(j,2);
    for k=find([1 1 1 1 2]~=path)
        id=(sites(k,1)-1)*n+1+mod(floor(sel(k)*n/360),n);
        v(k)=H(id,j);
    end
    topval=min(1,max(v)+2e-9);
    witness=[witness;tags(j,1:9) peak(j) pt(j) v topval];
end
upper=min(reshape(witness(:,end),2,[]),[],1)';
assert(min(upper-top(:,7))>=-1e-9)
fj_csv(out,'coverage',[top upper],'design law radius_deg M36 M31 M58 lower vertex36 vertex31 vertex58 corner_row upper')
fj_csv(out,'witness',witness,'case_id map law vertex angle_1 angle_2 angle_3 angle_4 angle_5 reference position cap_1 cap_2 cap_3 cap_4 cap_5 upper')
fj_csv(out,'shares',[(1:size(weights,1))' weights],strjoin(["row" "share_"+string(1:33)]," "))
end
