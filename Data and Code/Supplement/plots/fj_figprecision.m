function fj_figprecision(c,id)
b=fj_plate(c,id,3,58);K=b.c;p="results/readings/";
G=b.read(p+"design_1024/offset.csv");S=b.read(p+"design_1024/scores.csv");
Z=b.read(p+"precision/coverage.csv");A=b.read(p+"precision/witness.csv");P=b.read(p+"precision/shares.csv");
leg={'I, M36','I, M31','D, M58'};tint={K.navy,K.green,K.D};mk={'o','s','d'};ln={'-','--','-.'};h=gobjects(1,3);
a=b.ax('a',1,1,'Offset from centre (°)','Arc retention floor (%)',[17.7 3.5]);T=[];
plot(a,[-11 11],[99 99],':','Color',K.axis,'LineWidth',.9);
for j=1:3
    q=S(S(:,1)==j,:);g=G(G(:,1)==1024&G(:,2)==j,:);x=mod(q(:,2)-g(4)+180,360)-180;
    [x,i]=sort(x);q=q(i,:);i=abs(x)<11;y=100*min(q(i,9:11),[],2);r=x(i);
    h(j)=b.line(a,r,y,tint{j},ln{j},mk{j},2*j:10:nnz(i),1.11);
    T=[T;[q(i,1:2) r y]];
end
set(a,'XLim',[-11 11],'XTick',-10:5:10,'YLim',[94.6 100.28],'YTick',95:100)
b.key(a,h,leg);b.data('a',T,'ring arc_start offset lower_pct')
a=b.ax('b',2,1,'Certified offset (°)','',[14.7 3.7]);
plot(a,[0 0],[.5 3.5],':','Color',K.axis,'LineWidth',.85)
tone={K.gray K.navy};shape={'s','o'};grids=[8 1024];u=gobjects(1,2);T=[];
for j=1:2
    v=G(G(:,1)==grids(j),:);y=4-v(:,2)+.152*(3-2*j);
    u(j)=b.range(a,y,-v(:,6),v(:,7),tone{j},1.74,true);
    b.dot(a,-v(:,6),y,tone{j},shape{j},4.3,'white');
    b.dot(a,v(:,7),y,tone{j},shape{j},4.3,'white');
    T=[T;[v(:,[1 2 4]) y -v(:,6) v(:,7:8)]];
end
set(a,'XLim',[-10.2 13.5],'XTick',-10:5:10,'YLim',[.5 3.5],'YTick',1:3,'YTickLabel',fliplr(leg))
b.key(a,u,{'8 angles','1024 angles'});
b.data('b',T,'grid ring angle y left right symmetric')
labels=["Error about original centres (°)","Error about rounded centres (°)"];
for j=1:2
    a=b.ax(char('b'+j),j,2,labels(j),'CP loss ceiling (bp)',[17.6 3.5]);
    q=Z(Z(:,1)==j&Z(:,2)==2,:);
    allowance=min(q(:,4:6),[],2)-q(:,7);assert(all(abs(allowance-2e-9)<1e-12))
    y=1e4*(1-q(:,4:6)+allowance);x=q(:,3);
    plot(a,[-.1 3.1],[10 10],':','Color',K.axis,'LineWidth',.95)
    for k=1:3,h(k)=b.line(a,x,y(:,k),tint{k},ln{k},mk{k},1:6,1.1);end
    set(a,'XLim',[-.1 3.1],'YLim',[-3 71],'YTick',0:15:60,'XTick',0:.5:3)
    b.key(a,h,leg);
    b.data(char('b'+j),[q(:,1:3) y],'design law radius M36_bp M31_bp M58_bp')
end
v=Z(Z(:,1)==2&Z(:,2)==2&Z(:,3)==.5,:);r=find(A(:,2)==1&A(:,3)==2&A(:,4)==v(8)&abs(A(:,17)-v(12))<1e-12);
assert(isscalar(r)&&A(r,4)==4005&&A(r,5)==355.5&&P(r,1)==r)
w=readtable(b.path("results/mechanism/T/records.csv"),'TextType','string');
a=b.ax('e',1,3,'M36 angle (°)','Retention against rival (%)',[17.8 3.4]);
D=b.read(p+"profiles/I18/grid_1024.csv");x=D(1:1024,2);
Y=reshape(D(:,4),1024,[])*(3*w.weight.*P(r,2:end)');y=100*Y/A(r,10);[peak,j]=max(y);
assert(abs(peak-100)<1e-7)
i=x>=353.4;x=x(i);y=y(i);plot(a,[353.4 359.9],[99.9 99.9],'--','LineWidth',.81,'Color',K.axis);
f=b.line(a,x,y,K.navy,'-','o',1:2:numel(x),1.1);
guard=A(r,17)-max(A(r,12:16));assert(abs(guard-2e-9)<1e-12)
cap=min(1,A(r,12:16)+guard);
assert(abs(max(cap)-v(12))<1e-12)
v=100*cap(1);z=b.dot(a,A(r,5),v,K.red,'d',5.8);
set(a,'XLim',[353.4 359.9],'XTick',354:359,'YLim',[min(y)-.06 100.05])
b.key(a,[f z],{'Grid value','Cap at 355.5°'});
b.data('e',[x y],'angle_degrees retained_pct')
b.data('reference',[A(r,1:4) j A(r,10) peak P(r,2:end)],strjoin(["case map law vertex maximum_index scale maximum_pct" "share_"+(1:33)]," "))
a=b.ax('f',2,3,'Reading','Required loss (bp)',[18 3.5]);x=(1:5)';y=1e4*(1-cap');
set(a,'YScale','log','YLim',[5.1 12000],'YTick',[10 100 1000 10000],'YTickLabel',{'10','100','1000','10000'},...
    'YMinorTick','off','YMinorGrid','off','XTick',x,'XTickLabel',{'M36','M31a','M31b','M31c','M58'},'XLim',[.5 5.5])
t=plot(a,[.5 5.5],[10 10],'--','Color',K.axis,'LineWidth',.99);
b.range(a,x,10*ones(5,1),y,K.rule,1.12);
z=b.dot(a,x,y,K.red,'d',5.12);assert(y(1)>10&&y(1)<11)
b.mark(a,1.24,18,compose('%.4f',floor(1e4*y(1))/1e4),K.red,'left',8.35);
b.key(a,[z t],{'Loss floor','Target'});
b.data('f',[x A(r,5:9)' cap' y],'site angle upper_score lower_loss_bp')
b.finish()
end
