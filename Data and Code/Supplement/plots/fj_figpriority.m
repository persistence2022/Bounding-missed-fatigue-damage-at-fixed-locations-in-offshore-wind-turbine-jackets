function fj_figpriority(c,id)
b=fj_plate(c,id,3,64);K=b.c;root="results/mapping/priority/";
P=b.read(root+"grids.csv");Y=b.read(root+"origins.csv");T=b.read(root+"index_error.csv");
L=b.read(root+"leads.csv");R=b.read(root+"robust.csv");
assert(height(P)==336&&height(Y)==64&&height(R)==28)
clr={K.gray,K.I,K.green,K.navy};mk={'x','^','v','s'};label={'Neither','Exit','Entry','Both'};
names={'Air','CP','Free'};legs=cell(1,9);
for r=1:9,legs{r}=[names{mod(r-1,3)+1} '  ' num2str(8*2^floor((r-1)/3))];end
for q=1:2
    tag=char('a'+q-1);
    z=P(P(:,4)==q-1,:);x=z(:,3);y=10-z(:,1)-3*log2(z(:,2)/8);v=z(:,8)+2*z(:,9);
    a=b.ax(tag,q,1,'Coarse-grid origin index','',[17.4 2.7 8.8 12.6]);
    a.YGrid='off';
    for i=1:9
        right=32/2^floor((i-1)/3)-.5;
        if mod(i,2)==0,b.band(a,-.5,right,10-i+[-.49 .49],K.panel);end
        plot(a,[-.5 right],10-[i i],'-','Color',K.grid,'LineWidth',.5);
    end
    hh=gobjects(0,1);s={};
    for r=0:3
        pick=v==r;if ~any(pick),continue,end
        o=r+1;face=clr{o};if o==2||o==3,face='white';end
        hh(end+1)=b.dot(a,x(pick),y(pick),clr{o},mk{o},3.02,face);
        s{end+1}=label{o};
    end
    set(a,'XLim',[-.8 31.8],'XTick',[0:4:28 31],'YLim',[.45 9.55],...
        'YTick',1:9,'YTickLabel',fliplr(legs),'TickLength',[.008 .008])
    b.key(a,hh,s);b.data(tag,[z(:,[1:4 8:11]) y v],...
        'law grid offset arbitrary leave enter increase decrease row code')
end
A=Y(Y(:,4)==0,:);E=Y(Y(:,4)==1,:);x=A(:,1);
assert(isequal(x,(0:31)')&&isequal(E(:,1),x))
a=b.ax('c',1,2,'Common origin index','Worst increase (pp)',[16 3.2]);
v=100*A(:,12:13);y=100*E(:,12:13);
h=bar(a,x-.21,v(:,2),.52,'FaceColor',K.navy,'EdgeColor','none');
u=b.dot(a,x+.24,y(:,1),K.I,'v',3.1,K.I);
set(a,'XLim',[-.9 31.9],'YLim',[0 39],'XTick',[0:4:28 31],'YTick',0:8:32)
b.key(a,[h u],{'Fixed upper','Independent lower'});
b.data('c',[x A(:,2) v y 100*A(:,17:18) x-.21 x+.24],...
    'start degrees fixed_lo_pp fixed_hi_pp arbitrary_lo_pp arbitrary_hi_pp absolute_lo_pp absolute_hi_pp x_fixed x_independent')
a=b.ax('d',2,2,'Common origin index','Worst increase (pp)',[17 3.1]);
idx=find(A(:,8)==0);p=x(idx);w=v(idx,:);
assert(isequal(p,(28:31)'))
y0=min(w(:,2));
u=plot(a,[27.55 31.45],y0*[1 1],'--','Color',K.green,'LineWidth',1);
b.range(a,p,w(:,1),w(:,2),K.navy,1.2);
h=b.dot(a,p,w(:,2),K.navy,'o',4.4);
for n=1:numel(p)
    b.mark(a,p(n),w(n,2)+.00155,sprintf('%.4f',ceil(1e4*w(n,2))/1e4),K.ink,'center',8.45);
end
set(a,'XLim',[27.55 31.45],'XTick',28:31,'YLim',[1.082 1.0975],'YTick',1.082:.004:1.096,'YTickLabel',{'1.082','1.086','1.090','1.094'})
b.key(a,[h u],{'Fixed upper','Minimum upper'});
b.data('d',[p w 100*A(idx,[17 18])],'start increase_lo_pp increase_hi_pp abs_lo_pp abs_hi_pp')
a=b.ax('e',1,3,'Nominal origin index','Worst increase (pp)',[16 3.2]);
hh=gobjects(1,3);M=[];tones={K.navy,K.purple,K.I};pt={'o','s','^'};
for n=0:2
    z=T(T(:,1)>=28&T(:,2)==n,:);u=z(:,1)+.22*(n-1);
    b.range(a,u,zeros(height(z),1),100*z(:,5),tones{n+1},1.1);
    hh(n+1)=b.dot(a,u,100*z(:,5),tones{n+1},pt{n+1},4.7,tones{n+1});
    M=[M;z(:,1:3) u 100*z(:,4:5)];
end
set(a,'XLim',[27.48 31.52],'YLim',[-1 38],'XTick',28:31,'YTick',0:8:32)
b.key(a,hh,{'Exact','±1 index','±2 indices'});
b.data('e',M,'start radius no_exit x lo_pp hi_pp')
a=b.ax('f',2,3,'Smaller static lead (%)','Increase in loss (pp)',[17 3.2]);
a.XGrid='on';a.GridColor=K.grid;
z=100*L(:,[9 15]);r=100*R(:,[10 16]);
h=b.dot(a,z(:,1),z(:,2),'#839DAC','o',3.55,'white');
u=b.dot(a,r(:,1),r(:,2),K.I,'d',4.5,K.I);
set(a,'XScale','log','XLim',[1.4e-4 8.5],'XTick',[.001 .01 .1 1],...
    'XTickLabel',{'0.001','0.01','0.1','1'},'XMinorTick','off','XMinorGrid','off',...
    'YLim',[26 33.3],'YTick',26:2:32)
b.key(a,[h u],{'All exit examples','By origin'});
b.data('f',[L(:,1:6) z ismember(L(:,1),R(:,2))],...
    'id law grid offset coarse fine lead_lo_pct increase_lo_pp selected')
b.data('examples',[R(:,1:7) r],'start id law grid offset coarse fine lead_lo_pct increase_lo_pp')
b.finish()
end
