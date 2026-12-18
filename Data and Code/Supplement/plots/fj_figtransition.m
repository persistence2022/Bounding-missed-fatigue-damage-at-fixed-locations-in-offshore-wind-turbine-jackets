function fj_figtransition(c,id)
b=fj_plate(c,id,3,55);K=b.c;root="results/studies/R_D/";
prod=root+"product/";src=prod+"slice/";target=3392;
m=b.read(src+"settings.csv");f=m(1,8);t=m(1,2);w=m(1,6);
assert(max(abs(m(1,2:8)-m(2,2:8))./m(1,2:8))<1e-10 && abs(m(1,6)-m(2,6))<1e-10)
Z=b.read(root+"shared/certificates.csv");Z=Z(Z(:,1)==target,:);
[~,j]=unique(Z(:,3));Z=Z(j,:);v=sqrt(Z(:,3:4));
x=v./(100+v);x(end,2)=1;assert(all(x(1:end-1,2)==x(2:end,1)) && x(1,1)==0)
a=b.ax('a',1,1,'Normalized knee range','Minimum certified excess (%)',[17 3.5]);
y=100*(Z(:,5)-1);set(a,'YScale','log','YMinorGrid','off','YMinorTick','off',...
    'XLim',[-.01 1.01],'YLim',[.002 19],'YTick',[.01 .1 1 10],'YTickLabel',{'0.01','0.1','1','10'},'XTick',0:.2:1)
g=b.band(a,x(end,1),1,[.002 19],K.panel);
for j=1:size(Z,1)
    h=b.line(a,x(j,:),[y(j) y(j)],K.navy,'-','none',[],1.6);
    if j>1,plot(a,[x(j,1) x(j,1)],y(j-1:j),':','Color',K.rule,'LineWidth',.73);end
end
b.mark(a,.856,.016,sprintf('%.4f%%',y(end)),K.navy,'center',8.5);
b.key(a,[h g],{'Opponent bound','Unbounded interval'});
b.data("a",[Z(:,3:4) x y],'z0 z1 x0 x1 excess_pct')
a=b.ax('b',2,1,'Weight of the lower knee (%)','Weight of the 6 m/s record (%)',[17.2 3.5]);
B=b.read(src+"band.csv");B=B(B(:,1)>=.48 & B(:,1)<=.58,:);X=B(:,1)*100;Y=B(:,2:3)*100;ok=B(:,6)==1;
assert(all(ismember(B(:,4),[3391 2913])) && all(B(:,5)==1089))
patch(a,[X(ok);flipud(X(ok))],[Y(ok,1);flipud(Y(ok,2))],[1 1 1],'EdgeColor','none','FaceColor',K.pale);
h=b.line(a,X,Y(:,2),K.navy,'-','none',[],1.15);
j=B(:,4)==3391;k=b.line(a,X(j),Y(j,1),K.purple,'--');
l=b.line(a,X(~j),Y(~j,1),K.green,'-.');
h0=b.dot(a,t*100,w*100,K.red,'d',5.7);
set(a,'XLim',[48 58],'XTick',48:2:58,'YLim',[89.42 90.21],'YTick',89.5:.2:90.1)
b.key(a,[h k l h0],{'18','53','46','Witness'});
b.data("b",[X Y B(:,4:6)],'low_pct wind6_min_pct wind6_max_pct lower_position upper_position feasible')
a=b.ax('c',1,2,'Smoothing exponent','Absolute margin (%)',[17 3.5]);
P=b.read(prod+"smooth.csv");P=P(P(:,1)==target,:);
P=[P;target Inf m(1,8:10)];y=100*(1-P(:,5));x=(1:numel(y))';
set(a,'YScale','log','YMinorGrid','off','YMinorTick','off','YLim',[.0011 14],...
    'XLim',[.54 numel(x)+.46],'YTick',[.002 .01 .1 1 10],...
    'YTickLabel',{'0.002','0.01','0.1','1','10'},'XTick',x,'XTickLabel',[string(P(1:end-1,2));"Sharp"])
for j=1:numel(y)
    plot(a,[j j],[.0011 abs(y(j))],'-','Color',K.rule,'LineWidth',1.2);
end
j=y>0;h=b.dot(a,x(~j),abs(y(~j)),K.gray,'o',5.55,'white');p=b.dot(a,x(j),y(j),K.red,'d',5.55);
b.key(a,[h p],{'Another location leads','Target leads'});
b.data("c",[x P(:,[2 4]) y],'index exponent runner signed_margin_pct')
a=b.ax('d',2,2,'Angle around each section (°)','Change from grid peak (%)',[17.2 3.5]);
D=b.read(src+"angles.csv");q=D(:,1)==18 & D(:,2)==2048 & (D(:,3)>=354.375|D(:,3)==0);
r=D(:,1)==53 & D(:,2)==128 & (D(:,3)>=348.75|D(:,3)==0);
W=D(q|r,[1:3 4]);W(W(:,3)==0,3)=360;W=sortrows(W,[1 3]);s=W(:,1)==18;old=mod(W(:,3),5.625)==0;
z=100*(W(:,4)/f-1);
plot(a,[348 361],[0 0],'-','Color',K.axis,'LineWidth',.7);
p=b.line(a,W(s,3),z(s),K.navy,'-','none',[],1.3);
h=b.line(a,W(~s,3),z(~s),K.purple,'--','s',1:5,1.12);
g=b.dot(a,W(old,3),z(old),K.red,'o',4.9,'white');
b.dot(a,W(old&~s&W(:,3)==354.375,3),z(old&~s&W(:,3)==354.375),K.red,'d',5.7);
set(a,'XLim',[348.25 360.52],'XTick',350:2:360,'YLim',[-.34 .305],'YTick',-.3:.1:.3)
b.key(a,[p h g],{'J6-M36','J23-M35','64 points'});
b.data("d",[W z old],'section grid degrees score excess_pct initial')
a=b.ax('e',1,3,'Points around J6-M36','Change from grid peak (%)',[17 4.4]);
Q=b.read(src+"levels.csv");G=Q(Q(:,1)==1&Q(:,2)==18,:);lo=100*(G(:,4)/f-1);hi=100*(G(:,6)/f-1);x=(1:numel(lo))';
r=Q(Q(:,1)==1 & Q(:,2)==53 & Q(:,3)==128,:);v=100*(r(6)/f-1);
plot(a,[.65 numel(x)+.35],[0 0],'-','Color',K.axis,'LineWidth',.66)
a0=b.line(a,[.65 numel(x)+.35],[v v],K.purple,':','none',[],1.14);
p=b.line(a,x,hi,K.navy,'--','s');h=b.line(a,x,lo,K.navy,'-','o');
set(a,'XLim',[.65 numel(x)+.35],'XTick',x,'XTickLabel',string(G(:,3)),'YLim',[-.061 .817],'YTick',0:.2:.8)
b.key(a,[h p a0],{'Sample','Upper','J23-M35 upper'});
b.data("e",[G(:,3) lo hi v+0*x],'grid sample_pct upper_pct other_upper_pct')
a=b.ax('f',2,3,'Angle at J6-M36 (°)','Points around J6-M36',[17.2 3.5]);
R=[];t=G(:,3);ac=b.read(src+"intervals.csv");
ac=ac(ac(:,1)==1,:);g=b.band(a,min(ac(:,4)),max(ac(:,5)),[.5 6.5],K.pale);
for j=1:numel(t)
    q=D(D(:,1)==18 & D(:,2)==t(j) & D(:,6)>=max(D(D(:,2)<=t(j),4)),:);
    start=q(:,3);L=360/t(j);start(start<90)=start(start<90)+360;start=sort(start);
    v=7-j;
    for i=1:numel(start)
        h=b.line(a,[start(i),start(i)+L],[v v],K.navy,'-','none',[],2.8);
    end
    p=b.dot(a,G(j,5)+(G(j,5)==0)*360,v,K.red,'d',4.9);
    R=[R;repmat([t(j) v G(j,5)],numel(start),1),start,start+L];
end
set(a,'YLim',[.45 6.55],'YTick',1:6,'YTickLabel',string(flipud(t)),'XLim',[348 366.4],...
    'XTick',348:3:366,'XTickLabel',{'348','351','354','357','0','3','6'})
b.key(a,[h p g],{'Possible arc','Sample peak','Final arcs'});
b.data("f",R,'grid ordinate sample_deg from_unwrapped to_unwrapped')
b.finish()
end
