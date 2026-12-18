function fj_figranges(c,id)
b=fj_plate(c,id,3,58);K=b.c;base="results/mechanism/";
dir0=base+"T/spectrum/";B=b.read(dir0+"ranges.csv");A=b.read(dir0+"annual.csv");
H=b.read(dir0+"terms.csv");R=readtable(b.path(dir0+"records.csv"),'TextType','string');
sites=[2914 3319];col={K.D,K.red,K.D,K.red};pt={'o','o','d','d'};ls={'-','--',':','-.'};
for i=1:2
    if i==1,j=4;yl='Cumulative cycles (million)';lim=[-.9 72];cap=165;
    else,j=7;yl='Cumulative damage in air';lim=[-.1 7.5];cap=465;end
    a=b.ax(char('a'+i-1),i,1,'Range threshold (MPa)',yl,[16.3 4]);T=[];h=gobjects(1,4);
    for k=1:4
        v=sites(ceil(k/2));q=3*mod(k-1,2);
        y=B(B(:,1)==v&B(:,2)==q,:);z=A(A(:,1)==v&A(:,2)==q,:);
        assert(isequal(y(:,3),(0:500)')&&z(7)<500)
        x=(0:500)';V=[0;cumsum(y(1:end-1,j))];assert(abs(V(end)/z(j+(j==7))-1)<1e-9)
        if i==1,V=V/1e6;end
        m=x<=cap;ix=round((.055+.045*(k-1):.21:.99)*cap);
        h(k)=b.line(a,x(m),V(m),col{k},ls{k},pt{k},ix,1.07);
        T=[T;[y(:,1:2) x V m]];
    end
    set(a,'XLim',[0 cap],'YLim',lim)
    b.key(a,h,{'58 D','58 Rev','31 D','31 Rev'});
    b.data(char('a'+i-1),T,'position branch threshold_MPa below_threshold drawn')
end
a=b.ax('c',1,2,'Mean wind speed (m/s)','M31 minus M58 in air',[17.1 3.2]);x=(4:2:24)';Y=zeros(11,2);
for j=1:2
    v=H(H(:,3)==3*(j-1),:);z=v(v(:,2)==sites(2),:);w=v(v(:,2)==sites(1),:);
    assert(isequal(z(:,1),w(:,1),R.slot))
    Y(:,j)=accumarray(R.group,R.weight.*(z(:,9)-w(:,9)));
end
d=bar(a,x,Y,.88,'EdgeColor','none');d(1).FaceColor=K.D;d(2).FaceColor=K.red;
set(a,'XLim',[2.9 25.1],'XTick',x,'YLim',[-.6 .22],'YTick',-.6:.2:.2);
b.key(a,d,{'D','Matched reversal'});b.data('c',[x Y],'speed_m_s D reversal')
A=[];tags=["T","R","W"];for k=1:3
    z=b.read(base+tags(k)+"/spectrum/contrast.csv");
    z=z(z(:,1)==3,:);A=[A;k*ones(height(z),1) z];
end
a=b.ax('d',2,2,'','M31 to M58 ratio',[16.5 3 9 9]);tint={K.navy,K.purple,K.green};pt={'o','s','^'};h=gobjects(1,3);
plot(a,[-.49 4.49],[1 1],'-','Color',K.axis,'LineWidth',.85);T=[];
for k=1:3
    z=A(A(:,1)==1&A(:,3)==k,:);x=z(:,4)+.165*(k-2);y=z(:,8);
    h(k)=b.dot(a,x,y,tint{k},pt{k},4.75);
    T=[T;[z(:,3:6) x y]];
end
set(a,'XLim',[-.49 4.49],'XTick',0:4,'XTickLabel',{'D','I','K','K − B','A'},'YLim',[.38 2.45],'YTick',.5:.5:2.5);
b.key(a,h,{'Air','CP','Free'});b.data('d',T,'law branch reference rival x matched_ratio')
a=b.ax('e',1,3,'','Change in log ratio',[16.5 3.5 9 9]);q=A(A(:,3)==1&A(:,4)==3,:);
y=q(:,[15 16 12 13]);assert(all(abs(sum(y,2)-q(:,9))<1e-11))
w=bar(a,1:3,y,'stacked','EdgeColor','none','BarWidth',.5);cols={K.gray,K.navy,K.purple,K.orange};
for k=1:4,w(k).FaceColor=cols{k};end
set(a,'XLim',[.4 3.6],'XTick',1:3,'XTickLabel',tags,'YLim',[0 .83],'YTick',0:.2:.8)
b.key(a,w,{'Count','Mean','Shape','Knee'});
b.data('e',[q(:,[1 5 6]) y q(:,9)],'series reference rival count mean shape knee total')
a=b.ax('f',2,3,'','M31 to M58 ratio',[16.5 3.5 9 9]);T=[];
plot(a,[.48 6.52],[1 1],':','Color',K.axis,'LineWidth',1)
for l=1:3
    z=A(A(:,3)==l&A(:,4)==3,:);
    x=[1:3 4:6]'+.18*(l-2);y=[z(:,7);z(:,8)];
    h(l)=b.dot(a,x,y,tint{l},pt{l},4.7);
    T=[T;[z(:,[1 3 5 6 7 8])]];
end
b.mark(a,2,.706,'D',K.D,'center',8.5,'bold');b.mark(a,5,1.253,'Matched reversal',K.red,'center',8.5,'bold');
set(a,'XLim',[.48 6.52],'XTick',1:6,'XTickLabel',[tags tags],'YLim',[.46 1.31],'YTick',.5:.2:1.3)
b.key(a,h,{'Air','CP','Free'});
b.data('f',T,'series law reference rival D reversal')
b.finish()
end
