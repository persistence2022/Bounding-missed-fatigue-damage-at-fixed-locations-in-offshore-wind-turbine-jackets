function fj_figmeasured(c,id)
b=fj_plate(c,id,3,57);K=b.c;src="results/observation/";
T=b.read(src+"fixed.csv");P=b.read(src+"pooled.csv");C=b.read(src+"cost.csv");D=b.read(src+"records.csv");
assert(height(T)==64 && max(abs(T(1:32,3:4)./T(33:end,3:4)-1),[],'all')<1e-8 && all(C(:,14)==0))
colors={K.navy,K.green};ls={'-','--'};pt={'o','s'};labels={'Cubic','Fifth power'};
a=b.ax('a',1,1,'Sensor direction (°)','Relative accumulated sum (%)',[17 4]);h=gobjects(2,1);
r=T([1:32 1],:);x=(0:32)'*360/64;z=r(:,3:4)./max(r(:,3:4));
for k=1:2
    h(k)=b.line(a,x,100*z(:,k),colors{k},ls{k},pt{k},1+2*(k-1):4:33,1.16);
    [~,i]=max(z(:,k));b.dot(a,x(i),100*z(i,k),colors{k},pt{k},5.2);
end
set(a,'XLim',[-3 183],'XTick',0:30:180,'YLim',[0 107],'YTick',0:20:100)
b.key(a,h,labels);b.data('a',[x r(:,3:4) z],'angle_deg M3 M5 fraction3 fraction5');
a=b.ax('b',2,1,'Critical direction (°)','Share of records (%)',[17 4]);
v=zeros(32,2);
for k=1:2
    q=D(D(:,3)==2*k+1,:);assert(all(q(:,4)<=32))
    v(:,k)=accumarray(q(:,4),1,[32 1])/height(q);
end
h=bar(a,x(1:32),100*v,.9,'EdgeColor','none');h(1).FaceColor=K.navy;h(2).FaceColor=K.green;
set(a,'XLim',[-4 182],'XTick',0:30:180,'YLim',[0 110*max(v,[],'all')])
b.key(a,h,labels);b.data('b',[x(1:32) v],'angle_deg cubic fifth');
a=b.ax('c',1,2,'Fraction of records (%)','Eight-direction loss (%)',[17 4]);p=[];h=gobjects(1,2);
for k=1:2
    q=D(D(:,3)==2*k+1,:);[w,ix]=sort(q(:,9));s=(1:height(q))'/height(q);
    h(k)=b.line(a,100*s,100*w,colors{k},ls{k},pt{k},round(linspace(2,height(q)-1,7)));
    p=[p;q(ix,[2 3]) s w];
end
set(a,'XLim',[-1 102],'XTick',0:20:100,'YLim',[-.05 1.09]*max(.01,max(p(:,4)))*100)
b.key(a,h,labels);b.data('c',p,'record order cdf loss');
a=b.ax('d',2,2,'Largest loss for two powers (%)','Loss over full family (%)',[17 4]);
q=P(P(:,1)>0,:);w=max(reshape(q(:,10),2,[]),[],1)';y=1-C(:,22);
assert(all(y+1e-7>=w) && all(abs(C(:,22)-C(:,23))<1e-7))
u=1.09*100*max([.01;w;y]);plot(a,[0 u],[0 u],':','Color',K.axis,'LineWidth',.95)
p1=b.dot(a,w(C(:,4)<8)*100,y(C(:,4)<8)*100,K.gray,'s',4.6,'white');
p2=b.dot(a,w(C(:,4)==8)*100,y(C(:,4)==8)*100,K.D,'o',4.25,'white');
set(a,'XLim',[-.035*u u],'YLim',[-.045*u u])
b.key(a,[p1 p2],{'1 to 7 records','8 records'});
b.data('d',[C(:,1:4) w y 1-C(:,23)],'group first last records dual_power full_upper full_lower')
a=b.ax('e',1,3,'Records per group','Eligible directions',[17 4]);tab=[];
n=unique(C(:,4));w=zeros(numel(n),3);
for k=1:numel(n)
    v=C(C(:,4)==n(k),11);w(k,:)=[min(v) median(v) max(v)];
    tab=[tab;n(k) length(v) w(k,:)];
end
for j=1:length(n),plot(a,[n(j) n(j)],w(j,[1 3]),'Color',K.aqua,'LineWidth',2);end
p=b.dot(a,n,w(:,2),K.navy,'o',5.25);
set(a,'XLim',[.52 8.48],'YLim',[0 max(w(:,3))*1.11+1],'XTick',1:8);
b.key(a,p,{'Median and range'});b.data('e',tab,'records groups min median max');
a=b.ax('f',2,3,'Group rank within each method (%)','Direct counts requested (%)',[17 4]);track=[];h=gobjects(1,3);
col={K.gray,K.purple,K.green};line0={':','--','-'};pt={'^','s','o'};
for k=1:3
    [v,j]=sort(C(:,4+k)./C(:,8));x=(1:length(v))'/length(v);
    h(k)=b.line(a,x*100,v*100,col{k},line0{k},pt{k},round(linspace(k,length(v)-k+1,7)),1.12);
    track=[track;k+zeros(size(v)) C(j,1) x v C(j,8)];
end
set(a,'XLim',[-2 102],'YLim',[0 105],'YTick',0:20:100,'XTick',0:20:100)
b.key(a,h,{'Single','Mixture','Spectrum'});
b.data('f',track,'method group rank fraction complete')
b.finish()
end
