function fj_frontier(c,which)
if nargin<2,which="";end
if which=="test"
    testmix(c);return
end
demo=which=="demo";
if demo,n=128;out=fullfile(c.record,'reduced','frontier');
else,n=1024;out=fullfile(c.out,'readings','frontier');end
b=fj_share_bank(c,n);f=b.f;
if demo,i=round(356.5*n/360)+1;z=round(183.2*n/360)+1;
else
    r=readmatrix(fullfile(c.out,'readings','design_1024','sets.csv'),'NumHeaderLines',1);r=r(r(:,1)==n&r(:,2)==6,:);
    i=r(r(:,3)==1,5);z=r(r(:,3)==3,5);
end
a={[319.0],[311.5 324.5],[309 318 327]};lower=zeros(3,3);choice=[];W=cell(3,3);
for k=1:3
    angle=round(a{k}*n/360)+1;S=[18 i;52*ones(k,1) angle';46 z];
    choice=[choice;repmat(k+2,k+2,1) S (S(:,2)-1)*360/n];
    for l=1:3
        q1=f{1}.v(i,:,l);q2=f{2}.v(angle,:,l);q3=f{3}.v(z,:,l);
        c1=fj_share_score(q1,f{1}.hi{l});c3=fj_share_score(q3,f{3}.hi{l});
        K=f{2}.hi{l};B=[q1;q2];nn=size(K,1);
        bounds=zeros(nn,9);X=zeros(nn,33);
        for j=1:nn
            [lo,coef,hi,x]=fj_place_mix(B,K(j,:));
            bounds(j,1:5)=[f{2}.arc{l}(j) f{2}.col{l}(j) lo hi hi-lo];
            bounds(j,6:(6+k))=coef';X(j,:)=x';
        end
        c2=min(bounds(:,3));
        W{k,l}=[repmat([k+2 l],nn,1) bounds X];
        lower(k,l)=min([c1 c2 c3]);
        fprintf('Size %d law %d. I18 %.9f I52 %.9f D46 %.9f.\n',k+2,l,c1,c2,c3)
        detail((k-1)*3+l,:)=[k+2 l c1 c2 c3 lower(k,l) nn];
    end
end
fj_csv(out,'sites',choice,'size section vertex angle_deg')
fj_csv(out,'proof',vertcat(W{:}),strjoin(["size law arc corner lower upper gap q36 q31_1 q31_2 q31_3" "share_"+string(1:33)]," "))
fj_csv(out,'performance',detail,'size law M36 M31 M58 lower inequalities')
if demo,return,end
root=fullfile(c.out,'readings','design_1024');
g=readmatrix(fullfile(root,'guarantees.csv'),'NumHeaderLines',1);
p=readmatrix(fullfile(root,'scenarios.csv'),'NumHeaderLines',1);
a=readmatrix(fullfile(root,'weights.csv'),'NumHeaderLines',1);
x=reshape(a(:,3),33,[])';
ix=[18 9];assert(isequal(p(ix,2:3),[1 2;2 1]))
S=p(ix,2:7);X=x(ix,:);
a=readmatrix(fullfile(c.out,'readings','focus','I52.csv'),'NumHeaderLines',1);
N=4096;assert(isequal(a(:,1),repelem((1:33)',N)))
y=reshape(a(:,3:end),N,33,3,11).*b.w;
targets=[3473 3624 3766];laws=[3 2 2];cuts={3555,[3555 3694],3694};
for j=1:3
    l=laws(j);B=[f{1}.v(1012:1019,:,l);y(cuts{j},:,l,1)];
    [~,~,~,v]=fj_place_mix(B,y(targets(j),:,l,1));
    S=[S;1 l 2 0 2 targets(j)];X=[X;v'];
end
key=50181;v=zeros(1,33);v(1+3*(0:10)+mod(floor(key./(3.^(0:10))),3))=1;
X=[X;v];S=[S;1 2 2 0 2 0];total=size(X,1);
assert(all(abs(sum(reshape(X,total,3,11),2)-1)<1e-14,'all')&&min(X,[],'all')>=0)
[U,~,peaks,ref]=fj_design_upper(c,b,S,X);
take=(52-1)*n+(1:n);H=repelem(U(take,:),4,1);extra=zeros(1,total);
for j=1:total
    if S(j,1)~=1,continue,end
    l=S(j,2);v=X(j,:)';A=y(:,:,l,1)*v;
    den=max([A;peaks(j)]);extra(j)=den;
    B=y(:,:,l,3)*v;top=reshape(permute(y(:,:,l,8:11),[1 4 2 3]),[],33)*v;
    H(:,j)=min(H(:,j),min(B,max(reshape(top,N,4),[],2))/den+2e-9);
    assert(all(A/den<=H(:,j)+1e-9))
end
ids=[(1:51*n)';(52*n+1:60*n)'];caps=[U(ids,:);H];
pos=[floor((ids-1)/n)+1 mod(ids-1,n)*360/n repmat(360/n,numel(ids),1); ...
    repmat(52,N,1) (0:N-1)'*360/N repmat(360/N,N,1)];
pairs=nchoosek(1:total,2);edge=zeros(size(pairs,1),6);
for j=1:size(pairs,1)
    [v,k]=max(min(caps(:,pairs(j,:)),[],2));
    edge(j,:)=[pairs(j,:) v pos(k,:)];
end
a=max(edge(all(pairs<=5,2),3));assert(a<.999&&min(lower(3,:))>.999)
fj_csv(out,'overlap',edge,'first second upper section start_deg width_deg')
fj_csv(out,'adverse',[(1:total)' S(:,1:2) peaks' ref' extra' X],strjoin(["scenario map law sampled reference additional" "share_"+string(1:33)]," "))
fj_csv(out,'cover',[pos caps],'section start_deg width_deg first second third fourth fifth sixth')
Unew=ones(5,1);
for k=1:5
    ind=nchoosek(1:total,k+1);v=ones(size(ind,1),1);
    for j=1:size(ind,1)
        y0=all(ismember(pairs,ind(j,:)),2);v(j)=max(edge(y0,3));
    end
    [Unew(k),h0]=min(v);trials(k,1:k+1)=ind(h0,:);
end
fj_csv(out,'cliques',[(1:5)' Unew trials],'size bound first second third fourth fifth sixth')
g=g(g(:,1)==1024&g(:,2)>=4,:);assert(isequal(g(:,2),[4;5;6]))
Unew(1:3)=min(Unew(1:3),g(:,6));r=[g(1:2,4);max(g(3,4),min(lower(1,:)));min(lower(2,:));min(lower(3,:))];
assert(all(Unew>=r)&&all(diff(r)>=0))
fj_csv(out,'frontier',[(1:5)' r Unew Unew-r],'points lower upper gap')
disp([(1:5)' r Unew])
end
function testmix(c)
B=[1 0 .5 1 0 .5;0 1 .5 0 1 .5];z=ones(1,6);
[lo,w,hi,~]=fj_place_mix(B,z);assert(lo<=.5&&hi>=.5&&hi-lo<1e-8&&max(abs(w-.5))<1e-8)
B=[3 1 2;1 3 2];z=[2 2 2];[a,~,b,~]=fj_place_mix(B,z);
assert(a<=1&&b>=1&&b-a<1e-8)
fj_csv(fullfile(c.record,'analytic','shares'),'game',[.5 lo hi;1 a b],'known lower upper')
end
