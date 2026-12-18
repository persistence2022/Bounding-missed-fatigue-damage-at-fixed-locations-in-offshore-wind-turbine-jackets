function fj_figorigin(c,id)
b=fj_plate(c,id,3,61);K=b.c;
p="results/mapping/transfer/";O=b.read(p+"origins.csv");C=b.read(p+"brackets.csv");L=b.read(p+"summary.csv");
tone={K.navy,K.purple,K.green};pt={'o','s','^'};style={'-','--',':'};law={'Air','CP','Free'};
phases={'0','1.40625','2.8125','4.21875'};n=[8 16 32 64];h=gobjects(1,3);
a=b.ax('a',1,1,'Angles per end','Switch advance (per 1000)',[16.9 4 9 13]);T=[];
for j=1:3
    r=O(O(:,1)==j&O(:,3)==0,:);assert(isequal(r(:,2)',n))
    x=(1:4)'+(j-2)*.139;lo=1e3*(C(j,4)-r(:,8));hi=1e3*(C(j,5)-r(:,8));
    h(j)=b.line(a,x,lo,tone{j},style{j},pt{j},[],1.16);
    T=[T;r(:,1:3) x r(:,8) lo hi];
end
set(a,'XLim',[.65 4.34],'XTick',1:4,'XTickLabel',string(n),'YLim',[3.4 12.6],'YTick',4:2:12)
b.key(a,h,law);b.data('a',T,'law grid offset x grid_event advance_min_thousandths advance_max_thousandths');
a=b.ax('b',2,1,'Grid origin as a fraction of pitch','',[18.6 3 8 12]);
cats={'Early','Late','M31 only','M29 first'};color={K.green,K.red,K.gray,K.purple};mark={'o','s','x','d'};
lab=strings(12,1);T=[];a.YGrid='off';w=gobjects(1,4);
for j=1:12
    g=n(ceil(j/3));k=mod(j-1,3)+1;y=13-j;
    if j==4||j==10,b.band(a,-.027,1.018,[y-2.48 y+.48],K.panel);end
    z=O(O(:,1)==k&O(:,2)==g,:);x=z(:,3)*g/256;
    c0=ones(size(x));c0(z(:,9)>0)=2;c0(z(:,7)==0)=3;c0(z(:,5)==13)=4;
    lab(y)=string(g)+"  "+law{k};T=[T;z(:,1:4) x y+0*x z(:,5:9) c0];
    for m=1:4
        tr=c0==m;if ~any(tr),continue,end
        w(m)=b.dot(a,x(tr),0*x(tr)+y,color{m},mark{m},3.1+(m>1)*1.24);
    end
end
set(a,'XLim',[-.027 1.018],'XTick',0:.25:1,'YLim',[.48 12.52],'YTick',1:12,'YTickLabel',lab,'FontSize',8.22)
b.key(a,w,cats);b.data('b',T,'law grid offset degrees fraction row first last changes switch side class');
a=b.ax('c',1,2,'Path fraction','CP grid origin (°)',[22.2 4 9 13]);
q=L(L(:,1)==2&L(:,2)==64,:);left=.5617;right=.5683;T=[];
for k=1:4
    y=5-k;x=q(k,6);
    plot(a,[left x],[y y],'-','Color',K.navy,'LineWidth',2.2);
    plot(a,[x right],[y y],'--','Color',K.green,'LineWidth',2.2);
    h(1)=b.dot(a,x,y,K.purple,'s',5.1,'white');
    T=[T;y q(k,[4 6 7 8 5]) C(2,4:5)];
end
h(2)=plot(a,mean(C(2,4:5))*[1 1],[.58 4.44],':','Color',K.red,'LineWidth',1.35);
b.mark(a,left+.00018,3.47,'M36',K.navy,'left',8.5,'bold');
b.mark(a,.56778,3.47,'M31',K.green,'center',8.5,'bold');
set(a,'XLim',[left right],'XTick',.562:.002:.568,'YLim',[.47 4.5],'YTick',1:4,'YTickLabel',fliplr(phases),'YGrid','off')
b.key(a,h(1:2),{'64 angles','Continuous'});
b.data('c',T,'row offset_deg grid_switch left right side continuous_min continuous_max')
a=b.ax('d',2,2,'Grid origin (°)','Static peak loss bound (bp)',[16.9 4 9 13]);T=[];
for j=1:3
    r=L(L(:,1)==j&L(:,2)==64,:);x=(1:4)'+(j-2)*.195;y=1e4*r(:,12);
    b.range(a,x,zeros(4,1),y,tone{j},1.46);
    h(j)=b.dot(a,x,y,tone{j},pt{j},4.65);
    T=[T;r(:,[1 2 3 4 5 7 8]) x y];
end
set(a,'XLim',[.52 4.5],'XTick',1:4,'XTickLabel',phases,'YLim',[-.8 20.5],'YTick',0:5:20)
b.key(a,h,law);b.data('d',T,'law grid offset degrees side left right display_x error_bound_bp');
for j=1:2
    side=2*j-3;
    if j==1
        ax=b.ax('e',1,3,'Angles per end','Dynamic loss reduction (pp)',[17.7 4]);
        lim=[26.65 32.92];ticks=27:32;
    else
        ax=b.ax('f',2,3,'Angles per end','Dynamic loss increase (pp)',[17.7 4]);
        lim=[30.15 30.93];ticks=30.2:.2:30.8;
    end
    T=[];
    for k=1:3
        for t=1:4
            v=L(L(:,1)==k&L(:,2)==n(t)&L(:,5)==side,13:14);
            if isempty(v),continue,end
            x=t+(k-2)*.208;
            y=100*(-side)*v;lo=min(y,[],'all');hi=max(y,[],'all');
            b.range(ax,x,lo,hi,tone{k},1.38);
            b.dot(ax,x,lo,tone{k},pt{k},4.4,'white');
            h(k)=b.dot(ax,x,hi,tone{k},pt{k},4.25);
            T=[T;k n(t) side size(y,1) x lo hi];
        end
    end
    set(ax,'XLim',[.55 4.45],'XTick',1:4,'XTickLabel',string(n),'YLim',lim,'YTick',ticks)
    b.key(ax,h,law);keys=["e" "f"];
    b.data(keys(j),T,'law grid side origins x lower_pp upper_pp')
end
b.finish()
end
