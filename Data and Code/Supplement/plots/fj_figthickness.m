function fj_figthickness(c,id)
b=fj_plate(c,id,3,60);K=b.c;
root="results/mapping/thickness/";
P=b.read(root+"path.csv");H=b.read(root+"profiles.csv");O=b.read(root+"knots.csv");
M=b.read(root+"slopes.csv");R=b.read(root+"residual.csv");G=b.read(root+"stations.csv");
assert(height(P)==18 && height(H)==9 && height(O)==height(M)+1)
Z=P(P(:,1)==3&P(:,2)==1&P(:,3)==1,:);assert(Z(10)>0)
sym={'o','s'};tint={K.navy,K.purple};tags={'T','R','W'};x=(1:3)';
for j=1:2
    u=P(P(:,2)==j&P(:,3)==1,:);v=P(P(:,2)==j&P(:,3)==2,:);
    a=b.ax(char('a'+j-1),j,1,'','Effective knee (MPa)',[15.7 4 9 9]);
    h=gobjects(1,3);y=[u(:,8:9) v(:,8:9) u(:,7)];assert(isequal(u(:,7),v(:,7)))
    for i=1:3
        h(3)=plot(a,i+[-.33 .33],y(i,[5 5]),'-','LineWidth',1.35,'Color',K.red);
        for k=1:2
            xx=i+.3*(k-1.5);
            plot(a,[xx xx],y(i,2*k+[-1 0]),'-','LineWidth',1.7,'Color',tint{k})
            b.dot(a,xx,y(i,2*k-1),tint{k},sym{k},4.2,'white');
            h(k)=b.dot(a,xx,y(i,2*k),tint{k},sym{k},4.2);
        end
    end
    set(a,'XLim',[.5 3.5],'XTick',x,'XTickLabel',tags,'YLim',[min(y(:))-.09*range0(y) max(y(:))+.09*range0(y)])
    b.key(a,h,{'Air','CP','Switch'});
    b.data(char('a'+j-1),[x y],'study air_no air_full cp_no cp_full switch_MPa')
end
a=b.ax('c',1,2,'Exponent fraction','Ratio excess (%)',[17.6 4.4]);
y=100*(O(:,4)./O(:,3)-1);l=[min(y)-.10*range0(y) max(y)+.10*range0(y)];
plot(a,[0 1],[0 0],':','Color',K.axis,'LineWidth',.82);
h(2)=plot(a,Z(10)*[1 1],l,'--','Color',K.red,'LineWidth',1.2);
h(1)=b.line(a,O(:,1),y,K.navy,'-','none',[],1.2);
b.dot(a,Z(10),0,K.red,'o',4.4);set(a,'XLim',[0 1],'YLim',l,'XTick',0:.2:1)
b.key(a,h(1:2),{'M31 relative to M36','Switch'});
b.data('c',[O y],'fraction squared_scale M36 M31 excess_pct')
a=b.ax('d',2,2,'Exponent fraction','Fifth-power share (%)',[16.3 4.5]);
m=1+log(mean(M(:,3:4),2))/(2*log(Z(4)));assert(issorted(M(:,1))&&all(m>=M(:,1)-1e-12 & m<=M(:,2)+1e-12))
x=[M(:,1:2) m];u=100*M(:,11:12);
h=gobjects(1,2);tone={K.navy,K.green};sym={'o','s'};
for k=1:2
    plot(a,x(:,3),u(:,k),'-','Color',tone{k},'LineWidth',1);
    ii=1+4*(k-1):8:size(x,1);h(k)=b.dot(a,x(ii,3),u(ii,k),tone{k},sym{k},3.65,'white');
end
set(a,'XLim',[-.02 1.02],'YLim',[min(u(:))-.13*range0(u) max(u(:))+.13*range0(u)],'XTick',0:.2:1)
b.key(a,h,{'M36','M31'});
b.data('d',[x u M(:,13:14)],'start stop fraction M36_pct M31_pct elasticity determinant')
a=b.ax('e',1,3,'Exponent fraction','Damage difference',[19.15 4.35]);
x=H(:,1);d=H(:,7)-H(:,3);q=H(:,11:12);v=H(:,8)-H(:,4);
plot(a,[0 1],[0 0],':','Color',K.axis,'LineWidth',.83)
h(1)=b.line(a,x,d,K.gray,'--','s',[],1);
h(2)=errorbar(a,x,v,v-q(:,1),q(:,2)-v,'LineStyle','-','LineWidth',1.08,'CapSize',5.5,...
    'Color',K.D,'Marker','o','MarkerSize',4.6,'MarkerFaceColor','white');
m=[d;q(:)];set(a,'XLim',[-.045 1.045],'YLim',[min(m)-.15*range0(m) max(m)+.15*range0(m)],'XTick',0:.25:1)
a.YAxis.Exponent=0;set(a,'YTick',(-4:2:6)*.001,'YTickLabel',compose('%.3f',(-4:2:6)*.001));
b.key(a,h,{'64 angles','2048 angles and arc bounds'});
b.data('e',[x d v q],'fraction difference_64 difference_2048 lower upper')
a=b.ax('f',2,3,'Exponent fraction','Angular shift (°)',[16.5 4.4]);
q=G(G(:,1)==18,:);u=G(G(:,1)==52,:);m=[q(:,7)-q(:,4) u(:,7)-u(:,4)];
for j=1:2
    h(j)=b.line(a,x,m(:,j),tone{j},'-',sym{j},[],1.05);
end
l=[min([0;m(:)]) max([0;m(:)])];set(a,'XTick',0:.25:1,'XLim',[-.04 1.04],'YLim',l+[-.14 .14]*max(.18,range0(l)))
b.key(a,h,{'M36','M31'});
b.data('f',[x q(:,[4 7]) u(:,[4 7]) m],'fraction M36_64 M36_2048 M31_64 M31_2048 shift_M36 shift_M31')
b.data('checks',[Z(10) R],'lambda rest_section rest_upper minimum_scaled ratio excluded')
b.finish()
end
function z=range0(y)
z=max(y(:))-min(y(:));if z==0,z=1;end
end
