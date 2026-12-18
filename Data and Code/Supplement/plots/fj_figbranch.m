function fj_figbranch(c,id)
b=fj_plate(c,id,3,61);K=b.c;
base="results/local/";p=base+"branch/";
J=readtable(b.path(base+"locations.csv"),'TextType','string','VariableNamingRule','preserve');
A=b.read(base+"T/fixed.csv");B=b.read(p+"draws.csv");C=b.read(p+"contributions.csv");R=b.read(p+"rates.csv");
assert(isequal(J.position,A(:,1)) && height(B)==80004)
I=J.construction=="C"&J.face=="host"&J.wall==1;
tint={K.I,K.D,K.purple,K.green};pt={'s','o','d','^'};ls={'--','-',':','-.'};lab={'I','D','U','E'};
host=[0 36];yname={'Annual chord damage','Annual M36 damage'};zone=[94.9 120;184.9 207];peaks=[2996 3431];
for j=1:2
    a=b.ax(char('a'+j-1),j,1,'M26 angular station (°)',yname{j},[15.2 4.4]);
    ii=find(I & J.parent==host(j)&J.theta_deg>=zone(j,1)&J.theta_deg<=zone(j,2));
    x=J.theta_deg(ii);q=A(ii,1+3*(7:10));
    assert(all(abs(diff(x)-360/1024)<1e-12) && any(ii==peaks(j)))
    h=gobjects(1,4);
    plot(a,J.theta_deg(peaks(j))*[1 1],[0 max(q(:))*1.075],':','LineWidth',.92,'Color',K.axis);
    for k=[1 4 3 2]
        h(k)=b.line(a,x,q(:,k),tint{k},ls{k},pt{k},(4*k-2:17:numel(x)-5),1.06);
    end
    set(a,'XLim',[x(1)-.8 x(end)+.95],'YLim',[-.025 1.105]*max(q(:)))
    b.key(a,h,lab);
    b.data(char('a'+j-1),[ii x q ii==peaks(j)],'position angle I D U E paired')
end
Y=zeros(11,4);x=(4:2:24)';freq=zeros(4,2);win=zeros(4,1);values=zeros(4,2);
for k=1:4
    u=C(C(:,1)==k+6,:);Y(:,k)=accumarray(u(:,3),u(:,7));
    z=B(B(:,1)==k+6,:);v=R(R(:,1)==k+6,:);
    assert(all(ismember(z(:,3),peaks)) && abs(z(1,7)-sum(Y(:,k)))<1e-10)
    for j=1:2,freq(k,j)=sum(v(v(:,2)==peaks(j),3));end
    win(k)=z(1,3);values(k,:)=z(1,5:6);
end
a=b.ax('c',1,2,'Mean wind speed (m/s)','Annual contribution',[16.3 4.2]);
h=bar(a,x,Y(:,2:4),.99,'EdgeColor','none');
for k=1:3,h(k).FaceColor=tint{k+1};end
plot(a,[2.93 25.07],[0 0],'-','Color',K.axis,'LineWidth',.77)
set(a,'XLim',[2.93 25.07],'XTick',x,'YLim',1.13*[min(Y(:,2:4),[],'all') max(Y(:,2:4),[],'all')])
b.key(a,h,lab(2:4));
b.data('c',[x Y],'speed_m_s I D U E')
a=b.ax('d',2,2,'Mean wind speed (m/s)','Cumulative difference',[16.3 4.2]);
V=cumsum(Y);h=gobjects(1,3);
plot(a,[3.25 24.75],[0 0],':','Color',K.axis,'LineWidth',.87);
for k=2:4,h(k-1)=b.line(a,x,V(:,k),tint{k},ls{k},pt{k},1:11,1.19);end
set(a,'XLim',[3.25 24.75],'XTick',x,'YLim',1.13*[min(V(:,2:4),[],'all') max(V(:,2:4),[],'all')])
b.key(a,h,lab(2:4));
b.data('d',[x V],'speed_m_s I D U E')
a=b.ax('e',1,3,'Annual damage difference','Cumulative frequency (%)',[16.3 4.2]);u=[];
r=unique([1 50:50:20000]');s=100*r/20000;
plot(a,[0 0],[0 100],':','Color',K.axis,'LineWidth',.87)
for k=2:4
    y=sort(B(B(:,1)==k+6&B(:,2)>0,7));
    h(k-1)=b.line(a,y(r),s,tint{k},ls{k},pt{k},(10:60:370)+5*k,1.15);
    u=[u;[repmat(k+6,numel(r),1) r y(r) s]];
end
set(a,'YLim',[-3 103],'YTick',0:25:100)
b.key(a,h,lab(2:4));
b.data('e',u,'variant rank difference cumulative_pct')
b.data('draws',B(:,[1:3 5:7]),'variant draw position chord M36 difference')
a=b.ax('f',2,3,'','Selection frequency (%)',[16.3 4.2 9 9]);
h=bar(a,1:4,100*freq/20000,.85,'EdgeColor','none');
h(1).FaceColor=K.gray;h(2).FaceColor=K.navy;
for k=1:4
    y=100*freq(k,:)/20000;
    b.mark(a,k+.19,y(2)+6.2,compose('%g',y(2)),K.navy,'center',8.5);
end
set(a,'XTick',1:4,'XTickLabel',lab,'XLim',[.49 4.6],'YLim',[0 115],'YTick',0:25:100)
b.key(a,h,{'Chord','M36'});
b.data('f',[(7:10)' values win freq],'variant chord M36 winner n_chord n_M36')
b.finish()
end
