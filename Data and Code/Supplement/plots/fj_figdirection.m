function fj_figdirection(c,id)
b=fj_plate(c,id,3,59);K=b.c;p="results/mechanism/T/";
s=p+"direction/";Z=b.read(s+"switch.csv");H=b.read(s+"pair.csv");Q=b.read(s+"rare.csv");X=b.read(s+"allocations.csv");
C=b.read(p+"matched/samples.csv");G=readtable(b.path(p+"records.csv"),'TextType','string');
law={'Air','CP','Free'};col={K.navy,K.purple,K.green};pt={'o','s','^'};ls={'-','--',':'};
a=b.ax('a',1,1,'','Pair contrast (%)',[17.3 3.5 9 9]);
plot(a,[-.5 3.5],[0 0],'-','LineWidth',.85,'Color',K.axis);h=gobjects(1,3);T=[];
for l=1:3
    M=H(H(:,2)==l&H(:,1)<4,:);x=M(:,1)+.18*(l-2);
    w=Z(Z(:,1)==0&Z(:,2)==l,5);v=100*M(:,5:7)/w;
    b.range(a,x,v(:,2),v(:,3),col{l},1.12);
    h(l)=b.dot(a,x,v(:,1),col{l},pt{l},4.7);
    T=[T;[M(:,1:4) x v]];
end
set(a,'XLim',[-.5 3.5],'XTick',0:3,'XTickLabel',{'D','I','K','K − B'},'YLim',[-65 25],'YTick',-60:20:20)
b.key(a,h,law);b.data('a',T,'branch law reference rival x initial_pct min_pct max_pct')
a=b.ax('b',2,1,'','First switch (%)',[17.3 3.5 9 9]);
plot(a,[-.5 4.5],[100 100],':','Color',K.axis,'LineWidth',.94);T=[];
for l=1:3
    z=Z(Z(:,2)==l,:);x=z(:,1)+.273*(l-2);d=.068;
    w=100*z(:,[7 12]);miss=isnan(w);w(miss)=112;
    ok=~any(miss,2);plot(a,[x(ok)-d x(ok)+d]',w(ok,:)','LineWidth',.84,'Color',K.rule)
    b.dot(a,x-d,w(:,1),col{l},pt{l},3.85,'white');
    h(l)=b.dot(a,x+d,w(:,2),col{l},pt{l},3.85);
    T=[T;[z(:,1:4) x-d x+d z(:,[6:7 11:14]) w]];
end
set(a,'XLim',[-.5 4.5],'XTick',0:4,'XTickLabel',{'D','I','K','K − B','A'},...
    'YLim',[-4 122],'YTick',[0:25:100 112],'YTickLabel',{'0','25','50','75','100','None'})
g=b.dot(a,NaN,NaN,K.axis,'o',4.4,'white');f=b.dot(a,NaN,NaN,K.axis,'o',4.4);
b.key(a,[h g f],[law {'Point','End'}]);
b.data('b',T,'branch law initial_point section x1 x2 first rho_point lower upper challenger winner y1 y2')
z=Z(Z(:,1)==3&Z(:,2)==1,:);q=X(X(:,1)==3&X(:,2)==1&X(:,3)==z(13),4:end)';
p0=ones(33,1)/3;p1=p0+(q-p0)/z(12);assert(min(p1)>-1e-9)
p1=reshape(max(0,p1),3,[]);p1=p1./sum(p1,1);p1=p1(:);
v=reshape(C(:,15),3840,33).*(3*G.weight');candidates=[p0 q p1];values=v*candidates;
[~,ref]=max(values);assert(ref(1)==3319&&ref(2)==z(14))
b.data('weights',[(1:33)' G.weight candidates],'slot blocks equal witness full')
T=[];sites=[52 46];lbl={'M31 angle (°)','M58 angle (°)'};
for j=1:2
    sec=sites(j);ix=64*(sec-1)+(1:64);x=(0:63)'*360/64;u=values(ix,:);
    T=[T;[ix' x u]];
    a=b.ax(char('b'+j),j,2,lbl{j},'Matched damage in air',[17 3.5]);
    if j==1,lim=[250 360];else,lim=[130 240];end
    x=[x;360];u=[u;u(1,:)];
    mask=x>=lim(1)-4&x<=lim(2)+4;
    tone={K.gray,K.red,K.D};sym={'s','d','o'};line0={'--','-','-.'};
    for k=1:3
        h(k)=b.line(a,x(mask),u(mask,k),tone{k},line0{k},sym{k},k+1:4:nnz(mask)-1,1.09);
    end
    set(a,'XLim',lim,'YLim',[3.35 5.7],'YTick',3.5:.5:5.5);
    b.key(a,h,{'Equal','Switch','Full shift'});
end
b.data('cd',T,'position angle_deg equal switch full')
a=b.ax('e',1,3,'Adjustable share (%)','Advantage at 180° (%)',[17.5 3.5]);T=[];
plot(a,[-1 101],[0 0],'-','Color',K.axis,'LineWidth',.87);
E=b.read(p+"effective.csv");
for l=1:3
    u=reshape(E(:,11+l),3840,33).*(3*G.weight');r=u(2913,:)-u(2914,:);
    start=sum(r)/3;last=sum(max(reshape(r,3,[]),[],1));
    rho=-start/(last-start);assert(abs(rho-Z(Z(:,1)==0&Z(:,2)==l,7))<1e-8)
    x=sort([0 .14*l rho 1])';y=100*(start+(last-start)*x)/Q(l,4);
    h(l)=b.line(a,100*x,y,col{l},ls{l},pt{l},2,1.16);
    T=[T;[repmat(l,4,1) x y]];
end
set(a,'XLim',[-1 101],'XTick',0:20:100)
b.key(a,h,law);b.data('e',T,'law rho largest_advantage_pct')
a=b.ax('f',2,3,'Independent resamples','No switch observed (%)',[17.1 4.5]);
plot(a,[2 2],[-4 104],':','LineWidth',.87,'Color',K.axis);T=[];
for l=1:3
    x=unique(round(logspace(3,6,201)))';y=100*exp(x*log1p(-Q(l,[11 10])));
    assert(max(y(:,2)-y(:,1))<.01)
    h(l)=b.line(a,x/10000,y(:,1),col{l},ls{l},pt{l},(10:46:196)+4*(l-2));
    b.dot(a,2,100*Q(l,15),col{l},pt{l},4.8);
    T=[T;[repmat(l,height(y),1) x y]];
end
set(a,'XScale','log','XLim',[.086 116],'XTick',[.1 1 2 10 100],...
    'XTickLabel',{'1k','10k','20k','100k','1M'},'YLim',[-4 104],'YTick',0:20:100,'XMinorTick','off')
b.key(a,h,law);b.data('f',T,'law draws lower_pct upper_pct')
b.data('events',Q,'law reference alternate peak other_upper total switches retained uncertain lower upper guard loss_lower loss_upper none_lower none_upper')
b.finish()
end
