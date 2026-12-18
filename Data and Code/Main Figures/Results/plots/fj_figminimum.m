function fj_figminimum(c,id)
b=fj_plate(c,id,3,58);K=b.c;p="results/readings/";
Q=b.read(p+"design_1024/guarantees.csv");G=b.read(p+"frontier/frontier.csv");
Z=b.read(p+"frontier/proof.csv");A=b.read(p+"frontier/overlap.csv");R=b.read(p+"precision/coverage.csv");
a=b.ax('a',1,1,'','Guaranteed retention (%)',[17 3.4 9 10]);
spec=[1 3 4 5 6];ids=[8 64 1024];tint={K.gray,K.purple,K.navy};sym={'o','s','^'};
plot(a,[.5 5.5],[90 90],':','Color',K.axis,'LineWidth',.9)
T=[];h=gobjects(1,3);
for j=1:3
    xx=(1:5)'+.21*(j-2);v=Q(Q(:,1)==ids(j),:);v=v(spec,:);
    h(j)=b.dot(a,xx,100*v(:,4),tint{j},sym{j},4.9,'white');
    T=[T;v(:,1:6) xx];
end
set(a,'XLim',[.5 5.5],'XTick',1:5,'XTickLabel',{'I, 1','D, 1','Both, 1','Both, 2','Both, 3'},'YLim',[45 105],'YTick',50:10:100)
for k=1:5
    z=T(T(:,1)==1024&T(:,2)==spec(k),:);y=100*z(4);
    b.mark(a,k,y-6.7+13.4*(k==3),compose('%.2f',floor(100*y)/100),K.navy,'center',8.2);
end
b.key(a,h,{'8 angles','64 angles','1024 angles'});
b.data('a',T,'grid plan sites lower fixed_upper best_upper x')
a=b.ax('b',2,1,'Number of fixed points','Minimum worst loss (bp)',[16.8 3.5]);
x=G(3:5,1);v=1e4*(1-G(3:5,[3 2]));
t=plot(a,[2.6 5.4],[10 10],'--','Color',K.axis,'LineWidth',.9);
b.range(a,x,v(:,1),v(:,2),K.rule,2.2);
u=b.dot(a,x,v(:,1),K.red,'d',5.3,'white');z=b.dot(a,x,v(:,2),K.green,'o',5.05);
set(a,'XLim',[2.6 5.4],'XTick',3:5,'YLim',[-1.6 43],'YTick',0:10:40);
b.mark(a,3.87,v(2,1)-3.4,compose('%.4f',floor(1e4*v(2,1))/1e4),K.red,'right',8.35);
b.mark(a,4.88,v(3,2)-3.8,compose('%.4f',ceil(1e4*v(3,2))/1e4),K.green,'right',8.35);
b.key(a,[u z t],{'Lower','Upper','Target'});
b.data('b',G,'points lower_retained upper_retained gap')
a=b.ax('c',1,2,'M31 arc start (°)','CP margin (bp)',[17.6 3.5]);
plot(a,[304 336],[0 0],'-','Color',K.axis,'LineWidth',.83);T=[];
cols={K.gray,K.purple,K.green};pt={'^','s','o'};ls={':','--','-'};
for k=1:3
    z=Z(Z(:,1)==k+2&Z(:,2)==2,:);[ar,~,idx]=unique(z(:,3));
    x=(ar-1)*360/1024;y=1e4*(accumarray(idx,z(:,5),[],@min)-.999);
    h(k)=b.line(a,x,y,cols{k},ls{k},pt{k},[1 2*k+12:12:numel(x)-6 numel(x)],1.08);
    T=[T;[(k+2)*ones(numel(x),1) ar x y]];
end
set(a,'XLim',[304 336],'XTick',305:5:335,'YLim',[-31 13],'YTick',-30:10:10)
b.key(a,h,{'3 points','4 points','5 points'});
b.data('c',T,'points arc start_deg guaranteed_minus_target_bp')
a=b.ax('d',2,2,'Scenario pair','Loss lower bound (bp)',[18 3.5]);
q=sortrows(A(A(:,2)<=5,:),3,'descend');x=(1:10)';y=1e4*(1-q(:,3));assert(min(y)>10)
set(a,'YScale','log','YMinorTick','off','YMinorGrid','off','XLim',[.5 10.5],...
    'XTick',x,'XTickLabel',string(q(:,1))+"·"+string(q(:,2)),'YTick',[10 100 1000 5000],...
    'YTickLabel',{'10','100','1000','5000'},'YLim',[6 8200])
t=plot(a,[.5 10.5],[10 10],'--','Color',K.axis,'LineWidth',.93);
b.range(a,x,10*ones(10,1),y,K.rule,1.03);
g=b.dot(a,x,y,K.red,'d',4.93,'white');b.mark(a,.88,25,compose('Min %.4f',floor(1e4*min(y))/1e4),K.red,'left',8.5);
b.key(a,[g t],{'One common point','Target'});
b.data('d',[x q y],'rank first second overlap section angle width required_loss_bp')
a=b.ax('e',1,3,'Independent angular error (°)','CP worst loss (bp)',[17.3 3.5]);
colors={K.navy,K.red};pt={'o','s'};h=gobjects(1,2);T=[];
plot(a,[.75 6.25],[10 10],':','Color',K.axis,'LineWidth',1.01)
for i=1:2
    q=R(R(:,2)==2&R(:,1)==i,:);y=1e4*(1-q(:,[12 7]));
    xx=(1:6)'+(i-1.5)*.20;
    b.range(a,xx,y(:,1),y(:,2),colors{i},1.05);
    h(i)=b.dot(a,xx,y(:,2),colors{i},pt{i},4.35);
    T=[T;[q(:,1:3) xx y]];
end
set(a,'XLim',[.64 6.36],'YLim',[0 70],'XTick',1:6,'XTickLabel',{'0','0.25','0.5','1','2','3'})
b.key(a,h,{'Original centres','Nearest degree'});
b.data('e',T,'design law radius plotted_x lower_loss_bp upper_loss_bp')
a=b.ax('f',2,3,'','Worst loss at 0.5° (bp)',[17 3.4 9 10]);
t=plot(a,[.5 3.5],[10 10],':','Color',K.axis,'LineWidth',1.01);T=[];
for i=1:2
    q=R(R(:,1)==i&R(:,3)==.5,:);x=q(:,2)+.205*(i-2);y=1e4*(1-q(:,[12 7]));
    b.range(a,x,y(:,1),y(:,2),colors{i},1.59);
    h(i)=b.dot(a,x,y(:,1),colors{i},pt{i},4.62,'white');
    b.dot(a,x,y(:,2),colors{i},pt{i},4.62);
    T=[T;[q(:,1:3) x y]];
end
set(a,'XLim',[.5 3.5],'XTick',1:3,'XTickLabel',{'Air','CP','Free'},'YLim',[5.5 12],'YTick',6:12)
v=R(R(:,2)==2&R(:,3)==.5,:);assert(isequal(v(:,1),[1;2]))
b.mark(a,1.73,9.60,compose('%.4f',ceil(1e8*(1-v(1,7)))/1e4),K.navy,'right',8.35);
b.mark(a,2.07,10.65,compose('%.4f',floor(1e8*(1-v(2,12)))/1e4),K.red,'left',8.35);
r=b.read(p+"integer/retained.csv");q=r(r(:,1)==1,:);
assert(q(2)==.5 && q(3)==5)
x=(1:3)'+.205;y=1e4*(1-q(4:6)');
u=b.dot(a,x,y,K.green,'^',5.28);
b.mark(a,2.28,9.44,compose('%.4f',ceil(y(2)*1e4)/1e4),K.green,'left',8.35);
b.data('f_repair',[(1:3)' x y],'law x upper_loss_bp')
b.key(a,[h u t],{'Original','Nearest','357°','Target'});
b.data('f',T,'design law radius x lower_loss_bp upper_loss_bp')
b.finish()
end
