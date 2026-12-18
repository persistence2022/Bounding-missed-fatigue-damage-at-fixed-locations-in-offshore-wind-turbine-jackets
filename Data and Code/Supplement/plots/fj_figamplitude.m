function fj_figamplitude(c,id)
b=fj_plate(c,id,2,62.5);K=b.c;tags=["D","I"];p={'o','s','^'};
cs={K.red,K.purple,K.navy};leg={'Rotation','Mach','All records'};law={'Air','CP','Free'};
for m=1:2
    src="results/studies/T_"+tags(m)+"/amplitude/";
    files(m).C=b.read(src+"comparisons.csv");files(m).R=b.read(src+"limits.csv");
    files(m).G=b.read(src+"gains.csv");
    Q=files(m).C;assert(all(files(m).R(:,8)~=0));key=char('a'+m-1);
    a=b.ax(key,m,1,'',"Rival advantage in "+tags(m)+" (%)",[18 4 9 10]);
    out=[];h=gobjects(1,3);x=(1:3)';
    plot(a,[.5 3.5],[0 0],':','Color',K.gray,'LineWidth',.93)
    for g=1:3
        jx=x+.2*(g-2);y=x*0;
        for j=1:3
            r=Q(Q(:,2)==j & Q(:,3)==g & Q(:,4)==0,:);[v,ii]=max(r(:,11));y(j)=v*100;
            out=[out;r(ii,[1:7 10 11])];
            plot(a,[jx(j) jx(j)],[0 y(j)],'-','Color',cs{g},'LineWidth',1.15);
        end
        h(g)=b.dot(a,jx,y,cs{g},p{g},5.1,'white');
        if any(y>0),b.dot(a,jx(y>0),y(y>0),cs{g},p{g},5.05);end
    end
    z=out(:,9)*100;mn=min([0;z]);mx=max([0;z]);d=mx-mn;
    set(a,'XLim',[.5 3.5],'XTick',1:3,'XTickLabel',law,'YLim',[mn-.10*d mx+.12*d]);
    b.key(a,h,leg);b.data(key,out,'test law subset target incumbent rival status original_gap cap_gap');
end
a=b.ax('c',1,2,'Required loss in air (%)','Range allowance in I (%)',[18 4]);
R=files(2).R;T=[];plot(a,[.5 4.5],[20 20],':','Color',K.gray,'LineWidth',.96)
for j=1:3
    q=R(R(:,1)==1 & R(:,2)==j,:);assert(all(abs(q(:,3)-[0;.01;.05;.1])<1e-12))
    x=(1:4)'+.2*(j-2);ok=q(:,8)==1;y=100*q(:,9);y(~ok)=21.6;
    h(j)=b.dot(a,x,y,cs{j},p{j},5.0,'white');
    if any(ok),b.dot(a,x(ok),y(ok),cs{j},p{j},4.95);end
    T=[T;q x y];
end
set(a,'XLim',[.53 4.47],'XTick',1:4,'XTickLabel',{'Tie','1','5','10'},'YLim',[-.85 23.2],'YTick',0:5:20)
b.key(a,h,leg);b.data('c',T,'law subset loss incumbent score rivals records status radius test_id witness unresolved x y_display');
a=b.ax('d',2,2,'Mean wind speed (m/s)','Range gain at a tie (%)',[18 4]);
d=b.read("results/studies/T_D/records.csv");assert(height(d)==33)
cols={K.D,K.I};T=[];x=4:2:24;plot(a,[3 25],[0 0],'-','Color',K.rule,'LineWidth',.94)
for m=1:2
    R=files(m).R;G=files(m).G;
    q=R(R(:,1)==3-m & R(:,2)==3 & R(:,3)==0,:);assert(height(q)==1 && q(8)==1);
    w=G(G(:,1)==q(10),:);[~,ix]=sort(w(:,2));w=w(ix,:);
    assert(isequal(w(:,2),(1:33)'))
    v=w(:,5)-1;y=(2*d(:,3)+2)+.54*(d(:,4)-8);xx=y+.12*(m-1.5);
    h(m)=b.dot(a,xx,v*100,cols{m},p{m},4.2,'white');
    T=[T;m+0*xx d(:,3:4) w(:,1:5) xx v];
end
set(a,'YLim',[-22 22],'YTick',-20:10:20,'XLim',[3 25],'XTick',x)
b.key(a,h(1:2),{'D in CP','I in air'});b.data('d',T,'map group realization test slot weight variable gain plotted_speed change');
b.finish()
end
