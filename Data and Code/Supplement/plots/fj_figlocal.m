function fj_figlocal(c,id)
b=fj_plate(c,id,3,56);
k=b.c;root="results/factors/";
a0=readtable(b.path(root+"damage_screen.csv"),'TextType','string');
g=b.read(root+"grid.csv");q=b.read(root+"continuous.csv");
p=b.read(root+"tie.csv");t=b.read(root+"retention.csv");
d=b.read(root+"subdivision.csv");
assert(size(a0,1)==6&&size(g,1)==70&&isequal(g(:,1),q(:,1)))
assert(size(t,1)==192&&size(d,1)==7&&abs(min(t(:,12))-d(7,3))<1e-12)
x=g(:,2);tie=p(2);
assert(isequal(t(:,3),repmat((1:3)',64,1)))
a=b.ax('a',1,1,'Transfer model and fatigue curve','Damage relative to peak (%)',[14 3 9 13]);
set(a,'XLim',[.45 6.55],'XTick',1:6,'XTickLabel',{'D air','D CP','D free','I air','I CP','I free'},'YLim',[0 36],'YTick',0:6:36)
z=[a0.equal_share_percent a0.grid_share_upper_pct a0.arc_share_upper_pct];assert(all(z(:,3)>=z(:,2)&z(:,2)>=z(:,1)))
for i=1:6
    b.range(a,i,z(i,1),z(i,3),k.rule,1.1);
end
h1=b.dot(a,(1:6)',z(:,1),k.navy,'o',4.7);
h2=b.dot(a,(1:6)'-.085,z(:,2),k.purple,'s',4.5,'white');
h3=b.dot(a,(1:6)'+.085,z(:,3),k.green,'^',5);
b.key(a,[h1 h2 h3],{'Equal shares','Grid cap','Arc cap'});
b.data('a',[(1:6)' z],'case_id equal_pct grid_upper_pct arc_upper_pct')
a=b.ax('b',2,1,'Increase in M31 factors (%)','Static peak gap × 1000',[13.5 4 9 13]);
sel=x>=.24&x<=.346;
set(a,'XLim',[.25 .337],'XTick',.25:.02:.33,'YLim',[-3.6 4.2],'YTick',-3:1:4)
b.band(a,tie,.31,[-3.6 4.2],k.panel);
b.line(a,[.25 .337],[0 0],k.gray,':','none',[],.8);
X=x(sel);L=1000*q(sel,7);H=1000*q(sel,8);
b.range(a,X,L,H,k.green,1.4);
h1=b.line(a,X,1000*g(sel,11),k.I,'-','s',[3 9 13 18]);
h2=b.line(a,X,L,k.green,'--','none',[],.82);
b.line(a,X,H,k.green,'--','none',[],.82);
b.dot(a,tie,0,k.I,'d',5.2);
b.mark(a,.257,2.53,'M31 leads',k.ink,'left');
b.mark(a,.331,-2.5,'M36 leads',k.ink,'right');
b.key(a,[h1 h2],{'64 angles','Continuous bounds'});
b.data('b',[X g(sel,11) q(sel,7:8)],'gain_pct grid_gap continuous_lower continuous_upper')
a=b.ax('c',1,2,'Comparison at 0.3000%','Static damage difference × 1000',[14 3 9 13]);
j=find(g(:,1)==1.003);assert(isscalar(j))
z=1000*[q(j,5:6)-g(j,10);q(j,2:3)-g(j,9);g(j,11)*[1 1];q(j,7:8)];
set(a,'XLim',[.48 4.52],'XTick',1:4,'XTickLabel',{'M36 gain','M31 gain','Grid gap','Arc gap'},'YLim',[-.95 2.9],'YTick',-.5:.5:2.5)
b.line(a,[.48 4.52],[0 0],k.gray,'-','none',[],.75);
for i=1:4
    color=k.green;if i==3,color=k.I;end
    b.range(a,i,0,max(0,z(i,1)),k.pale,7);
    if i==4,b.range(a,i,z(i,2),0,k.pale,7);end
    h2=b.range(a,i,z(i,1),z(i,2),color,1.35);
    for u=1:2,b.line(a,i+[-.122 .122],z(i,u)*[1 1],color,'-','none',[],1.1);end
end
h1=b.dot(a,3,z(3,1),k.I,'s',4.6);

b.key(a,[h1 h2],{'Grid value','Continuous bounds'});
b.data('c',[(1:4)' z/1000],'case_id lower upper')
a=b.ax('d',2,2,'Increase in M31 factors (%)','Dynamic loss on grid (%)',[13.5 4 9 13]);
set(a,'XLim',[0 .4],'XTick',0:.1:.4,'YLim',[39 81],'YTick',40:10:80)
b.band(a,tie,.31,[39 81],k.panel);
L=x<tie;H=x>tie;
xa=[x(L);tie];ya=[g(L,8);p(5)];xb=[tie;x(H)];yb=[p(6);g(H,8)];
h1=b.line(a,xa,ya,k.navy,'-','o',4:10:numel(xa));
h2=b.line(a,xb,yb,k.I,'-','s',6:7:numel(xb));
b.dot(a,tie,p(5),k.navy,'o',4.6);b.dot(a,tie,p(6),k.I,'s',4.6);
b.dot(a,.3,g(j,8),k.I,'d',5.3);
b.mark(a,.027,67.4,'74.0623%',k.navy,'left');
b.mark(a,.312,55.1,'44.2377%',k.I,'left');
b.key(a,[h1 h2],{'M36 selected','M31 selected'});
b.data('d',[[xa;xb] [ya;yb] [36*ones(size(xa));31*ones(size(xb))]],'increase_pct loss_pct selected_member')
a=b.ax('e',1,3,'Increase in M31 factors (%)','Loss bound at M31 (bp)',[14 3 9 13]);
set(a,'XLim',[0 .4],'XTick',0:.1:.4,'YLim',[6.28 7.7],'YTick',6.4:.2:7.6,'YTickLabel',compose('%.1f',6.4:.2:7.6))
pal={k.navy,k.purple,k.green};style={'-','--','-.'};mark={'o','s','^'};
e=reshape(1e4*(1-t(:,9)),3,[])';
r=t(1:3:end,1:2);x2=100*reshape((r-1)',[],1);
for j=1:3
    ys=repelem(e(:,j),2,1);
    h(j)=b.line(a,x2,ys,pal{j},style{j},mark{j},12:24:125);
end
b.key(a,h,{'Air','CP','Free'});
b.data('e',[r e],'first_gain last_gain air_bp cp_bp free_bp')
a=b.ax('f',2,3,'Number of gain intervals','Loss bound for five points (bp)',[13.5 4 9 13]);
set(a,'YScale','log','YMinorGrid','off','YMinorTick','off','YLim',[5 115],'YTick',[6 10 20 40 80],'YTickLabel',{'6','10','20','40','80'},'XLim',[.72 7.3],'XTick',1:7,'XTickLabel',compose('%d',d(:,1)))
h1=b.line(a,1:7,d(:,4),k.D,'-','o',1:7,1.35);
h2=b.line(a,[.72 7.3],[10 10],k.red,'--','none',[],1.12);
b.mark(a,6.97,15.6,compose('%.4f bp',ceil(d(7,4)*1e4)/1e4),k.D,'right');
b.key(a,[h1 h2],{'Upper bound','Target'});
b.data('f',d,'intervals increment_pct lower loss_bp law')
b.finish()
end
