function fj_figopposite(c,id)
b=fj_plate(c,id,3,61);K=b.c;
tone={K.D,K.I};maps=["D","I"];groups={'M58','M36','M31','M26'};
loc=[2914;1152;3321;982];paired=zeros(4,4,2);
for j=1:2
    root="results/studies/T_"+maps(j)+"/";
    v=b.read(root+"spatial/reflections.csv");z=b.read(root+"spatial/components.csv");
    q=b.read(root+"locations.csv");assert(isequal(q(loc,4),[58;36;31;26]))
    r=v(v(:,1)==1,:);s=v(v(:,1)==4,:);
    a0=r(:,2)<r(:,6);ix=r(a0,2);x=r(a0,12)./(r(a0,3)+r(a0,11));y=s(a0,12)./(s(a0,3)+s(a0,11));
    assert(numel(ix)==1920 && all(ix+32==r(a0,6)))
    k=x.*y<0;u=char('a'+j-1);
    a=b.ax(u,j,1,'Opposite variance contrast',"Air damage contrast in "+maps(j),[16.5 4.3]);
    plot(a,[-1 1],[0 0],'-','LineWidth',.8,'Color',K.gray)
    plot(a,[0 0],[-1 1],'-','LineWidth',.8,'Color',K.gray)
    h(1)=b.dot(a,x(~k),y(~k),tone{j},'.',4.2);
    h(2)=plot(a,x(k),y(k),'o','Color',K.purple,'MarkerSize',2.6,'LineWidth',.48,'LineStyle','none');
    set(a,'XTick',-1:.5:1,'YTick',-1:.5:1,'XLim',[-1.055 1.055],'YLim',[-1.055 1.055])
    b.key(a,h(1:2),{'Same sign','Opposite signs'});
    b.data(string(u),[ix ix+32 x y k],'first opposite variance air reversed')
    for w=1:4
        p0=loc(w);t=z(z(:,2)==p0 & z(:,3)==3,:);
        paired(w,:,j)=t(:,4)'*[t(:,[5 6 7]) t(:,11)];
        assert(height(t)==33&&abs(s(p0,3)-paired(w,1,j))<1e-8)
    end
end
root="results/studies/T_D/spatial/";
edges=b.read(root+"range_bins.csv");L=b.read(root+"range_contributions.csv");
cut=[0 8 16 32 64 128 256 512]';m=zeros(7,4);
for j=1:2
    Z=L(L(:,2)==loc(j),:);f=edges(Z(:,3),2);
    assert(all(f<cut(end)))
    g=discretize(f,cut);
    assert(all(edges(Z(:,3),3)<=cut(g+1)))
    m(:,j)=accumarray(g,Z(:,4).*Z(:,5),[7 1])/1e6;
    m(:,j+2)=accumarray(g,Z(:,4).*Z(:,8),[7 1]);
    assert(abs(sum(m(:,j+2))-paired(j,1,1))<1e-8)
end
b.data('cd',[cut(1:end-1) cut(2:end) m],'min_MPa max_MPa M58_million M36_million M58_air M36_air')
for j=1:2
    if j==1,yl='Annual cycles (million)';else,yl='Annual damage in air';end
    a=b.ax(char('c'+j-1),j,2,'Lower range edge (MPa)',yl,[16.5 4.3]);
    y=m(:,2*j+(-1:0));h0=bar(a,1:7,y,.89,'EdgeColor','none');h0(1).FaceColor=K.D;h0(2).FaceColor=K.navy;
    set(a,'XTick',1:7,'XLim',[.45 7.55],'XTickLabel',string(cut(1:end-1)),'YLim',[0 1.09*max(y,[],'all')])
    b.key(a,h0,{'D at M58','D at M36'});
end
for j=1:2
    u=char('e'+j-1);z=paired(:,:,j);
    a=b.ax(u,j,3,'',"Annual damage in "+maps(j),[16.5 4.3 9 10]);
    x=(1:4)';v=z(:,2)+z(:,3);h=gobjects(3,1);
    for i=1:4,plot(a,x(i)+[-.22 .22],[z(i,1) z(i,4)],'-','Color',K.rule,'LineWidth',1.1);end
    h(1)=b.dot(a,x-.22,z(:,1),tone{j},'o',5.3);
    h(2)=b.dot(a,x,v,K.gray,'s',4.8,'white');
    h(3)=b.dot(a,x+.22,z(:,4),K.purple,'^',5.3,'white');
    set(a,'XLim',[.52 4.48],'XTick',x,'XTickLabel',groups,'YLim',[-.05 1.08]*max(z,[],'all'))
    b.key(a,h,{'Synchronous','Split sum','Opposite'});
    b.data(string(u),[loc z v z(:,1)-v],'position full axial bending antipode split interaction')
end
b.finish()
end
