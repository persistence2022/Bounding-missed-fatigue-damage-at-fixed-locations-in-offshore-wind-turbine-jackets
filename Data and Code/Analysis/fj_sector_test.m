function Z=fj_sector_test(out)
if ~isfolder(out),mkdir(out);end
s=rng;reset=onCleanup(@()rng(s));rng(23878,'twister')
w=[1;2;3];Z=zeros(8,7);
for k=1:8
    X=cell(3,1);g=8*2^mod(k,3);
    for r=1:3
        x=7*k*randn(85+3*r,3);
        if mod(k,2)==0,x=round(x/3)*3;end
        if k==1,x=repmat([0 0 0;10^(1.825),0,0],10,1);end
        if k==3,x(:,1)=0;end
        if k==4,x(:,1)=200+x(:,1);end
        if k==6,x(:,2)=x(:,3);end
        X{r}=x;
    end
    [Q,~,S]=fj_exhaust(X,g);[U,Y]=fj_sector(S,w);
    off=linspace(0,360/g,13);off=off(2:end-1);
    ratio=zeros(g,3);n=0;
    for j=1:g
        a=(j-1)*360/g+off;H=[ones(size(a));cosd(a);sind(a)];
        t=zeros(numel(a),3);
        for r=1:3
            h=X{r}*H;
            for i=1:size(h,2)
                v=fj_range(h(:,i));t(i,:)=t(i,:)+w(r)*v(3:5);n=n+1;
            end
        end
        ratio(j,:)=max(t,[],1)./U(j,:);
    end
    err=max(abs(Y./sum(Q(:,3:5,:).*reshape(w,1,1,[]),3)-1),[],'all');
    assert(max(ratio,[],'all')<1+1e-8&&err<1e-8)
    Z(k,:)=[k g n max(ratio,[],1) err];
end
X={21*randn(121,3,3),17*randn(141,3,3),24*randn(145,3,3)};
[Q,~,S]=fj_exhaust(X,32);U=fj_angular(X,w,S,Q,fullfile(out,'ring'),2,256,.001);
writematrix(Z,fullfile(out,'sectors.csv'))
fprintf('Sector audit, %d off-grid queries, ratio %.12g, nested %.12g.\n',sum(Z(:,3)),max(Z(:,4:6),[],'all'),U.ratio)
end
