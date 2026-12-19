function fj_figrounding(c,id)
b=fj_plate(c,id,2,62);
k=b.c;root="results/factors/";
z=b.read(root+"state_contrasts.csv");
d=b.read(root+"state_damage.csv");
m=b.read(root+"state_margins.csv");
r=b.read(root+"state_radius.csv");
v=b.read(root+"state_vertices.csv");
ls=b.read(root+"state_loss.csv");
p=b.read(root+"state_inputs.csv");
assert(isequal(size(v),[2772 14])&&isequal(d(:,1),z(:,1)))
assert(all(m(:,6)>0)&&all(r(:,2:5)>0,'all'))
a=b.ax('a',1,1,'Hub wind speed (m/s)','Annual damage contrast',[14 4 9 13]);
set(a,'XLim',[2.6 25.4],'XTick',4:2:24,'YLim',[-1.75 1.75],'YTick',-1.5:.5:1.5,'YTickLabel',replace(compose('%g',-1.5:.5:1.5),'-','−'))
b.line(a,[2.6 25.4],[0 0],k.gray,'-','none',[],.75);
h1=b.line(a,z(:,1),z(:,3),k.I,'-','s',1:11);
h2=b.line(a,z(:,1),z(:,4),k.green,'--','o',1:11);
b.key(a,[h1 h2],{'Grid, M31 over M36','Arc, M36 over M31'});
b.data('a',z,'hub_ms probability grid_M31 arc_M36')
a=b.ax('b',2,1,'Probability radius (per 100,000)','Minimum lead × 10,000',[14 4 9 13]);
set(a,'XLim',[-.1 5.18],'XTick',0:5,'YLim',[0 5.65],'YTick',0:5)
h1=b.line(a,r(:,1)*1e5,1e4*r(:,2),k.I,'-','s',1:8:41);
h2=b.line(a,r(:,1)*1e5,1e4*r(:,3),k.green,'--','o',1:8:41);
b.mark(a,4.93,2.52,compose('%.4f',floor(1e8*r(end,3))/1e4),k.green,'right');
b.mark(a,4.93,.42,compose('%.4f',floor(1e8*r(end,2))/1e4),k.I,'right');
b.key(a,[h1 h2],{'Grid at 0.2750%','Arc at 0.3000%'});
b.data('b',r(:,1:3),'probability_radius lower_grid lower_arc')
a=b.ax('c',1,2,'Increase in M31 factors (%)','Static search',[18 4 9 13]);
set(a,'XLim',[.24 .335],'XTick',[.24 .26 .28 .30 .32],'XTickLabel',compose('%.2f',[.24 .26 .28 .30 .32]),'YLim',[.35 2.78],'YTick',[1 2],'YTickLabel',{'Arc','Grid'},'YGrid','off')
b.band(a,.275,.3,[.35 2.78],k.panel);
b.mark(a,.2875,2.58,'Different ends',k.navy,'center',8.2);
s=[.25625 .275;.300 .320];lo=.24;hi=.335;
for i=1:2
    yy=3-i;u=s(i,1);w=s(i,2);
    ha=b.line(a,[lo u],[yy yy],k.navy,'-','o',2,1.5);
    hb=b.line(a,[w hi],[yy yy],k.I,'-','s',1,1.5);
    hc=b.line(a,[u w],[yy yy],k.gray,':','none',[],1.1);
    fmt='%.4f';if i==1,fmt='%.5f';end
    b.mark(a,u-.001,yy-.34,compose(fmt,u),k.navy,'right',8.1);
    b.mark(a,w+.001,yy-.34,compose('%.4f',w),k.I,'left',8.1);
end
b.key(a,[ha hb hc],{'M36','M31','Switch interval'});
b.data('c',[(1:2)' s m([4 6],6) m([5 7],6)],'search left_pct right_pct lead_left lead_right')
a=b.ax('d',2,2,'Original loss (%)','Loss at 0.3000% (%)',[16.5 5 9 13]);
set(a,'XLim',[74.0512 74.0735],'YLim',[44.232 44.2435],'XTick',[74.053 74.059 74.065 74.071],'YTick',[44.233 44.236 44.239 44.242])
x=v(:,12)*100;y=v(:,13)*100;
j=convhull(x,y);
assert(max(abs(p(:,12)-z(:,2)))<1e-13&&abs(sum(p(:,13))-1)<1e-13)
q=d(:,2:4)'*p(:,13);
nom=ls(1:2,2)*100;raw=100*(1-q(1:2)/q(3));
assert(abs(raw(1)-74.0604)<5e-5 && abs(raw(1)-nom(1))>1e-3)
assert(max(abs([min(x) max(x);min(y) max(y)]-100*ls(1:2,3:4)),[],'all')<1e-9)
assert(all(inpolygon([nom(1) raw(1)],[nom(2) raw(2)],x(j),y(j))))
ha=patch(a,x(j),y(j),[.84 .92 .94],'EdgeColor',k.D,'LineWidth',1.05);
hb=b.dot(a,nom(1),nom(2),k.navy,'o',5.4);
hc=b.dot(a,raw(1),raw(2),k.I,'d',5.4,'white');
b.key(a,[ha hb hc],{'Feasible pairs','Table S1','Unrounded'});
b.data('d',[x(j) y(j) j],'original_pct raised_pct vertex')
b.data('weights',[nom' 1;raw' 2],'original_pct raised_pct rule')
b.finish()
end
