function fj_figarm(c,id)
tag="T";b=fj_plate(c,id,3,57);K=b.c;
base="results/angles/"+tag+"/";core="results/studies/"+tag+"_";
X=b.read(base+"J6.csv");Y=b.read(base+"M26.csv");Z=b.read(base+"M26_groups.csv");
G=b.read(base+"nested.csv");L=b.read(base+"legacy.csv");
path=["I","D"];co={K.I,K.D};sty={'--','-'};marker={'s','o'};names={'I','D'};
a=b.ax('a',1,1,'Angle at M26 (°)','Annual damage in air',[17 4]);z=[];h=gobjects(1,2);
for j=1:2
    q=b.read(core+path(j)+"/fixed.csv");ix=(1:64)+15*64;y=q(ix,4);v=X(X(:,1)==j&X(:,2)==1&X(:,4)==26,:);
    assert(norm(y(1:8:end)-v(:,8))<1e-10)
    theta=(0:64)'*360/64;
    h(j)=b.line(a,theta,y([1:end 1]),co{j},sty{j},marker{j},1:8:64,1.12);
    [~,k]=max(y);b.dot(a,theta(k),y(k),co{j},marker{j},4.9);
    z=[z;repmat(j,64,1) ix' theta(1:end-1) y];
end
set(a,'XLim',[-5 365],'XTick',0:60:360,'YLim',[-.04 1.12]*max(z(:,4)))
b.key(a,h,names);b.data('a',z,'path position angle_deg air');
a=b.ax('b',2,1,'Mean wind speed (m/s)','Annual difference in air',[17 4]);
plot(a,[3 25],[0 0],':','Color',K.axis,'LineWidth',.95);
u=[];v=(4:2:24)';
for j=1:2
    r=Z(Z(:,1)==j & Z(:,2)==1,:);assert(all(r(:,3)==(1:11)'))
    w=r(:,12)-r(:,11);
    h(j)=b.line(a,v,w,co{j},sty{j},marker{j},1:11);
    u=[u;v r(:,[1 3 4 5 11 12]) w];
end
set(a,'XLim',[3.3 24.7],'XTick',v,'YLim',[min(0,min(u(:,end)))-.07*range(u(:,end)) max(u(:,end))+.13*range(u(:,end))])
b.key(a,h,{'I   P4 minus P3','D   P4 minus P3'});
b.data('b',u,'speed_mps path group n weight P3 P4 difference')
a=b.ax('c',1,2,'Brace at J6','Ratio to earlier peak',[17 4]);
plot(a,[.6 4.4],[1 1],':','Color',K.axis,'LineWidth',.9);
members=[26 23 33 36];r=[];x=(1:4)';
for j=1:2
    u=zeros(4,3);
    for k=1:4
        g=L(L(:,1)==j & L(:,3)==members(k),:);assert(all(g(:,2)==(1:3)'))
        u(k,:)=g(:,8)';
    end
    xx=x+.19*(j-1.5);
    h(j)=errorbar(a,xx,u(:,1),u(:,1)-min(u,[],2),max(u,[],2)-u(:,1),'LineStyle','none','CapSize',6,...
        'Color',co{j},'LineWidth',1.12,'Marker',marker{j},'MarkerFaceColor',co{j},'MarkerSize',4.65);
    r=[r;repmat(j,4,1) xx members' u];
end
set(a,'XLim',[.5 4.5],'XTick',1:4,'XTickLabel',"M"+string(members),'YLim',[.88*min([1;reshape(r(:,4:6),[],1)]) 1.07*max([1;reshape(r(:,4:6),[],1)])])
b.key(a,h,names);b.data('c',r,'path x member air cp free');
a=b.ax('d',2,2,'Equally spaced angles','Loss in air at M26 (%)',[17 4]);r=[];
for j=1:2
    q=G(G(:,1)==j&G(:,2)==1&G(:,3)==16,:);
    assert(all(q(:,4)==[8;16;32;64]))
    xx=(1:4)'+.12*(j-1.5);r=[r;repmat(j,4,1) xx q(:,[4 5 8 16 17 18 19])];
    for k=1:4,plot(a,[xx(k) xx(k)],100*q(k,[18 19]),'-','LineWidth',1.95,'Color',co{j});end
    h(j)=b.line(a,xx,100*q(:,19),co{j},sty{j},marker{j},1:4);
end
set(a,'XLim',[.5 4.5],'XTick',1:4,'XTickLabel',{'8','16','32','64'},'YLim',[-.04 1.1]*100*max(r(:,end)))
b.key(a,h,names);b.data('d',r,'path x grid position sampled lower upper loss_low loss_high');
a=b.ax('e',1,3,'Brace end rank within each path','Eight-angle loss in air (%)',[17 4]);r=[];
for j=1:2
    q=sortrows(G(G(:,1)==j & G(:,2)==1 & G(:,3)>0 & G(:,3)<=60 & G(:,4)==8,:),19,'descend');
    x=(1:60)';h(j)=b.line(a,x,100*q(:,19),co{j},sty{j},marker{j},j:5:60);
    k=find(q(:,3)==16);b.dot(a,k,100*q(k,19),co{j},marker{j},5.15);
    r=[r;repmat(j,60,1) x q(:,[3 8 16 17 18 19])];
end
set(a,'XLim',[0 61],'XTick',[1 10:10:60],'YLim',[-.04 1.12]*100*max(r(:,end)))
b.key(a,h,{'I   filled M26','D   filled M26'});b.data('e',r,'path rank section sampled lower upper loss_low loss_high');
a=b.ax('f',2,3,'','Peak relative to full grid (%)',[17 4 9 10]);
t=[];u=[];x=(1:3)';
for j=1:2
    v=zeros(3,3);
    for e=1:3
        s=G(G(:,1)==j & G(:,2)==e & G(:,4)==64,:);
        zz=s(s(:,3)==0,8);yy=s(s(:,3)==61,8);aa=s(s(:,3)==16,8);v(e,:)=[zz yy aa];
    end
    u=[u v(:,2:3)./v(:,1)];t=[t;j+zeros(3,1) x v];
end
z=bar(a,x,100*u,.86,'EdgeColor','none');
z(1).FaceColor=K.I;z(2).FaceColor=K.orange;z(3).FaceColor=K.D;z(4).FaceColor=K.aqua;
set(a,'XLim',[.5 3.5],'XTick',x,'XTickLabel',{'Air','CP','Free'},'YLim',[0 110*max(u,[],'all')]);
b.key(a,z,{'I   J6','I   M26','D   J6','D   M26'});
b.data('f',t,'path law complete J6 M26')
b.data('M26',Y,'path law member point angle_deg annual P3 P4 above moving moving_ratio matched lower upper best_deg residual grid loss_low loss_high')
b.finish()
end
