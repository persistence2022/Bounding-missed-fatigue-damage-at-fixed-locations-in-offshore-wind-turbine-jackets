function fj_fignested(c,id)
b=fj_plate(c,id,3,60);K=b.c;
p="results/mapping/nested/";F=b.read(p+"pieces.csv");R=b.read(p+"pairs.csv");
S=b.read(p+"summary.csv");Q=b.read(p+"knots.csv");
Y=b.read("results/mapping/transfer/pieces.csv");
law={'Air','CP','Free'};tone={K.navy,K.purple,K.green};pt={'o','s','^'};
delta={'8 to 16','16 to 32','32 to 64'};n=[8 16 32];h=gobjects(1,3);
a=b.ax('a',1,1,'Path fraction','Static peak gain (bp)',[16.9 3.6]);
c0=b.ax('b',2,1,'Path fraction','Signed loss bound (pp)',[16.9 3.6]);
q=F(F(:,1)==1&F(:,2)==32&F(:,3)==0,:);x0=.453;x1=.473;
xlo=q(2,6);xhi=q(2,7);
for ax=[a c0]
    if ax==a,lim=[0 28];else,lim=[-3 33.5];end
    b.band(ax,xlo,xhi,lim,K.sand);set(ax,'XLim',[x0 x1],'XTick',.455:.005:.47,'YLim',lim);
    xtickformat(ax,'%.3f')
end
T=[];U=[];
for j=1:3
    t=linspace(max(q(j,6),x0),min(q(j,7),x1),101);
    s=Y(Y(:,1)==1&Y(:,3)==0&Y(:,2)==32&Y(:,8)==q(j,8),:);
    f=Y(Y(:,1)==1&Y(:,3)==0&Y(:,2)==64&Y(:,8)==q(j,9),:);
    assert(~isempty(s)&&~isempty(f))
    A=s(1,11:12)*[1-t;t];B=f(1,11:12)*[1-t;t];gain=max(0,1-A./B)*1e4;
    u=b.line(a,t,gain,K.I,'-','none',[],1.45);
    T=[T;t' A' B' gain' repmat(q(j,8:9),numel(t),1)];
    v=100*q(j,17:18);
    clr=K.navy;if j==2,clr=K.red;end
    [~,ib]=min(abs(v));level=v(ib);
    h(j)=b.line(c0,[t(1) t(end)],level*[1 1],clr,'-','none',[],1.34);
    if j>1,b.dot(c0,t(1),level,clr,'o',4.5,'white');end
    if j<3,b.dot(c0,t(end),level,clr,'o',4.5,'white');end
    U=[U;t([1 end]) v q(j,[8 9])];
end
set(c0,'YTick',0:10:30)
b.key(a,u,{'Air, 32 to 64 angles'});b.key(c0,h([1 2]),{'Same end','M31 to M36'});
b.data('a',T,'fraction coarse_I fine_I gain_bp old_id new_id')
b.data('b',U,'left right change_min_pp change_max_pp old_id new_id')
a=b.ax('c',1,2,'','Grid pairs (%)',[16.8 3.7 9 10.8]);
T=[];clr={K.red,K.green,K.purple,K.gray};marks={'s','^','d','o'};
lkey={'Worse','Better','Both','Same'};hk=gobjects(1,4);
for j=1:3
    v=R(R(:,2)==n(j),:);bad=v(:,7)>0;good=v(:,8)>0;
    count=[nnz(bad&~good) nnz(good&~bad) nnz(good&bad) nnz(~good&~bad)];
    assert(sum(count)==height(v))
    for k=1:4
        x=j+.176*(k-2.5);y=count(k)*100/height(v);
        b.range(a,x,0,y,clr{k},1.45);
        hk(k)=b.dot(a,x,y,clr{k},marks{k},4.4);
        b.mark(a,x,y+5.98,string(count(k)),K.ink,'center',8.3);
        T=[T;n(j) k x count(k) height(v) y];
    end
end
set(a,'XLim',[.48 3.52],'XTick',1:3,'XTickLabel',delta,'YLim',[-2 70],'YTick',0:15:60);
b.key(a,hk,lkey);b.data('c',T,'grid class display_x count total percent');
a=b.ax('d',2,2,'','Mean path length (%)',[16.9 3.8 9 10.8]);
T=[];clr={K.red,K.green};
for j=1:3
    v=S(S(:,2)==n(j),:);x=j+.237*(-1:1);
    for k=1:3
        y=v(k,10:11)*100;
        h(1)=b.range(a,x(k),0,y(1),clr{1},5.65);
        h(2)=b.range(a,x(k),y(1),sum(y),clr{2},5.65);
        b.mark(a,x(k),54,law{k},tone{k},'center',8.17);
        T=[T;v(k,1:3) x(k) y v(k,12)*100];
    end
end
set(a,'XLim',[.48 3.52],'XTick',1:3,'XTickLabel',delta,'YLim',[0 58],'YTick',0:10:50);
b.key(a,h(1:2),{'Worse','Better'});b.data('d',T,'law grid origins x worse_pct better_pct same_pct');
a=b.ax('e',1,3,'Dynamic loss change (pp)','',[21 3.7]);
end0=[52 18;18 52;13 18;18 18;52 52];T=[];lab={'31 to 36','36 to 31','29 to 36','36 to 36','31 to 31'};
Z=[F(:,10:11) F(:,17:18) ones(height(F),1);ceil(Q(:,8:9)/256) Q(:,11:12) 2*ones(height(Q),1)];
plot(a,[0 0],[.5 5.5],':','Color',K.axis);
for k=1:5
    for j=1:2
        v=Z(all(Z(:,1:2)==end0(k,:),2)&Z(:,5)==j,3:4)*100;
        y=6-k+.156*(3-2*j);x=[min(v(:,1)) max(v(:,2))];
        b.range(a,y,x(1),x(2),tone{j},1.42,true);
        if diff(x)<1.04
            b.dot(a,mean(x),y,tone{j},'|',4.35);
        else
            h(j)=b.dot(a,x,[y y],tone{j},pt{j},3.5,'white');
        end
        T=[T;end0(k,:) j size(v,1) y x];
    end
end
set(a,'XLim',[-36 36],'XTick',-30:15:30,'YLim',[.49 5.51],'YTick',1:5,'YTickLabel',fliplr(lab));
b.key(a,h(1:2),{'Intervals','Boundaries'});b.data('e',T,'from_section to_section domain count display_y lower_pp upper_pp');
a=b.ax('f',2,3,'Grid origin (°)','Signed path share (per 1000)',[17.5 3.6]);
T=[];clr={K.red,K.green};
plot(a,[-.62 10.39],[0 0],'-','Color',K.axis,'LineWidth',.7);
for k=1:3
    v=F(F(:,2)==32&F(:,1)==k&F(:,10)~=F(:,11),:);
    for j=1:2
        w=v(v(:,14)==3-2*j,:);if isempty(w),continue,end
        x=w(:,3)*360/256+.247*(k-2);y=1e3*w(:,14).*(w(:,7)-w(:,6));
        b.range(a,x,min(0,y),max(0,y),clr{j},1.05);
        h(k)=b.dot(a,x,y,tone{k},pt{k},4.4);
        T=[T;w(:,[1 3 6 7 10 11 14]) x y];
    end
end
set(a,'XLim',[-.62 10.39],'XTick',(0:7)*360/256,'XTickLabel',{'0','1.41','2.81','4.22','5.63','7.03','8.44','9.84'},'YLim',[-5.1 27],'YTick',-5:5:25);
b.key(a,h,law);b.data('f',T,'law offset left right from_section to_section sign x signed_width_thousandths');
b.finish()
end
