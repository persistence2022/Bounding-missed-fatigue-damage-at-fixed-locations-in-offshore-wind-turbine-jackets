function fj_figsettings(c,id)
b=fj_plate(c,id,3,59);K=b.c;p="results/readings/integer/";
C=b.read(p+"caps.csv");Q=b.read(p+"requirements.csv");E=b.read(p+"critical.csv");
R=b.read(p+"retained.csv");F=b.read(p+"proof.csv");T=b.read(p+"trace.csv");
tone={K.navy,K.I};shape={'o','s'};style={'-','--'};h=gobjects(1,2);
a=b.ax('a',1,1,'M36 angle (°)','CP loss to sampled peak (bp)',[16.9 3.5]);
w=C(:,1)>=354.34&C(:,1)<358.96;x=C(w,1);y=1e4*(1-C(w,4:5));
t=plot(a,[354.3 359],[10 10],':','Color',K.axis,'LineWidth',1.02);
for j=1:2
    h(j)=b.line(a,x,y(:,j),tone{j},style{j},shape{j},3*j:13:numel(x),1.15);
end
set(a,'XLim',[354.3 359.05],'XTick',355:359,'YLim',[-1 35],'YTick',0:5:35)
b.key(a,[h t],{'Case A','Case B','Target'});
b.data('a',[x y],'angle sample_loss_A_bp sample_loss_B_bp')
a=b.ax('b',2,1,'M36 centre (°)','Error radius (°)',[16.2 3.6]);B=[];
for v=355:358
    plot(a,[v v],[.5 2.5],':','Color',K.rule,'LineWidth',.9)
end
for j=1:2
    q=Q(Q(:,2)==j+5&ismember(Q(:,1),[.5 1]),:);y=3-2*q(:,1)+(1.5-j)*.324;
    h(j)=b.range(a,y,q(:,4),q(:,5),tone{j},1.95,true);
    for k=1:2
        pts=q(k,6):q(k,7);t=b.dot(a,pts,0*pts+y(k),K.ink,'d',5.25,'white');
        B=[B;q(k,:) y(k)];
    end
end
set(a,'XLim',[354.52 358.65],'YLim',[.5 2.5],'XTick',355:358,'YTick',[1 2],'YTickLabel',{'1.0','0.5'})
b.key(a,[h t],{'Case A','Case B','Integers'});
b.data('b',B,'radius scenario section lower upper first last y')
a=b.ax('c',1,2,'Single M36 centre (°)','Five-point radius (°)',[16.9 3.5]);
q=Q(Q(:,1)==0&ismember(Q(:,2),[6 7]),:);
l=max(q(:,4));r=min(q(:,5));x=[l;(l+r)/2;r];y=[0;(r-l)/2;0];
t=b.line(a,x,y,K.red,'--','none',[],1.25);
v=E(:,3);u=E(:,4);
b.range(a,v,zeros(size(v)),u,K.rule,1.12);
h(1)=b.dot(a,v(1:2),u(1:2),K.navy,'s',5.9);
h(2)=b.dot(a,v(3),u(3),K.green,'o',6.0);
dx=[-.09 .1 0];
for j=1:3
    b.mark(a,v(j)+dx(j),u(j)+.101,compose('%.3f',u(j)),K.ink,'center',8.32);
end
set(a,'XLim',[355.48 357.72],'XTick',355.5:.5:357.5,'YLim',[-.035 1.27],'YTick',0:.2:1.2)
b.key(a,[t h],{'Outer bound','Integer','Free angle'});
b.data('c',[x y E(:,[1 3 4 5])],'bound_centre limit policy proven_centre radius policy_limit')
a=b.ax('d',2,2,'M31 arc start (°)','CP margin (bp)',[16.1 3.9]);
t=T(T(:,1)==2&T(:,2)==2&T(:,5)==1024,:);q=F(F(:,1)==2&F(:,2)==2,:);
idx=unique(t(:,3));x=(idx-1)*360/1024;Y=zeros(numel(x),3);
for k=1:numel(x)
    Y(k,:)=[min(t(t(:,3)==idx(k),11:12),[],1) min(q(q(:,3)==idx(k),12))];
end
Y=1e4*(Y-.999-2e-9);
plot(a,[305 336],[0 0],'-','Color',K.axis,'LineWidth',.88);
h(1)=b.line(a,x,Y(:,1),K.red,'--','s',3:9:numel(x),1.06);
h(2)=b.line(a,x,Y(:,2),K.purple,':','d',6:9:numel(x),1.1);
h(3)=b.line(a,x,Y(:,3),K.green,'-','o',9:9:numel(x),1.08);
set(a,'XLim',[305 336],'XTick',305:5:335,'YLim',[-6 9.5],'YTick',-6:3:9);
b.key(a,h,{'Initial','Reweighted','Refined'});
b.data('d',[idx x Y],'parent start_deg initial_bp updated_bp final_bp')
a=b.ax('e',1,3,'M36 setting (°)','Loss ceiling (bp)',[16.9 3.6]);
q=R([6 1 3 2],:);x=(1:4)';Y=1e4*(1-q(:,4:6));B=[];
colors={K.navy,K.purple,K.green};shape={'o','s','^'};
t=plot(a,[.5 4.5],[10 10],':','Color',K.axis,'LineWidth',.98);
for j=1:3
    xx=x+.205*(j-2);h(j)=b.dot(a,xx,Y(:,j),colors{j},shape{j},5.05,'white');
    B=[B;q(:,1:3) j*ones(4,1) xx Y(:,j)];
end
set(a,'XLim',[.5 4.5],'XTick',1:4,'XTickLabel',{'356','357','356.6','356 + 357'},...
    'YLim',[min(Y,[],'all')-.35 10.28])
b.key(a,[h t],{'Air','CP','Free','Target'});
b.data('e',B,'plan radius size law x upper_loss_bp')
a=b.ax('f',2,3,'Independent error radius (°)','',[19.5 3.1]);
A=[4 5 0 E(1,4);4 6 E(1,5) R(2,2);3 5 0 E(2,4);3 6 E(2,5) R(2,2);...
    2 5 0 R(3,2);1 5 0 E(3,4)];
colors={K.green K.navy};shape={'o','s'};h=gobjects(1,2);
for j=1:2
    q=A(A(:,2)==4+j,:);y=q(:,1)+.179*(3-2*j)*(q(:,1)>2);
    h(j)=b.range(a,y,q(:,3),q(:,4),colors{j},2.05,true);
    b.dot(a,q(:,3),y,colors{j},shape{j},4.65);
    b.dot(a,q(:,4),y,colors{j},shape{j},4.65);
    for i=1:2
        val=q(i,5-j);
        if j==1,b.mark(a,val+.027,y(i),compose('%.3f',val),colors{j},'left',8.27);
        else,b.mark(a,val-.027,y(i),compose('%.3f',val),colors{j},'right',8.27);end
    end
end
set(a,'XLim',[-.04 1.095],'XTick',0:.2:1,'YLim',[.42 4.58],'YTick',1:4,...
    'YTickLabel',{'Free angle','0.1° grid','1° grid','Keep five'})
b.key(a,h,{'Five points','Six points'});
b.data('f',A,'row minimum_count left_deg right_deg')
b.finish()
end
