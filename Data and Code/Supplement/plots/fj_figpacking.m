function fj_figpacking(c,id)
b=fj_plate(c,id,3,60);K=b.c;p="results/readings/";
G=b.read(p+"frontier/adverse.csv");Q=b.read(p+"frontier/cover.csv");P=b.read(p+"frontier/proof.csv");
a=b.ax('a',0,1,'Scenario number','Share in each state (%)',[15.7 3.1]);
V=reshape(G(:,7:end)',3,[])';x=reshape((1:11)'+13*(0:5),[],1);assert(all(abs(sum(V,2)-1)<1e-10))
t=bar(a,x,100*V,'stacked','EdgeColor','none','BarWidth',.8);
tone={K.navy,K.aqua,K.purple};for j=1:3,t(j).FaceColor=tone{j};end
set(a,'XLim',[0 77],'YLim',[0 104],'YTick',0:25:100,'XTick',6:13:71,'XTickLabel',string(1:6))
b.key(a,t,{'R07','R08','R09'});
b.data('a',[repelem((1:6)',11) repmat((4:2:24)',6,1) x V],'scenario m_s x share_7 share_8 share_9')
a=b.ax('b',1,2,'Angle from nominal centre (°)','Scenario number',[16.4 3.4]);
tone={K.navy,K.D,K.green};names={'M36','M58','M31'};m={'o','d','s'};centres=[356.484375 183.1640625 318.1640625];
plot(a,[0 0],[.46 6.54],':','Color',K.axis,'LineWidth',.93);
T=[];h=gobjects(1,3);
for j=1:6
    mask=Q(:,j+3)>=.999;r=Q(mask,:);k=min(j,3);sec=[18 46 52];
    assert(all(r(:,1)==sec(k))&&all(diff(r(:,2))==r(1,3)))
    left=r(1,2)-centres(k);right=r(end,2)+r(end,3)-centres(k);
    h(k)=plot(a,[left right],[j j],'-','LineWidth',1.63,'Color',tone{k},'Marker',m{k},'MarkerFaceColor','white','MarkerSize',4.7);
    T=[T;j sec(k) centres(k) left right height(r)];
end
set(a,'XLim',[-22 22],'XTick',-20:10:20,'YLim',[.46 6.54],'YTick',1:6,'YDir','reverse')
b.key(a,h,names);b.data('b',T,'scenario section origin_deg start_offset end_offset surviving_arcs')
a=b.ax('c',2,2,'M31 arc start (°)','Loss floor (bp)',[17.5 3.5]);tint={K.navy,K.purple,K.green};pt={'o','s','^'};ls={'-','--',':'};
r=Q(Q(:,1)==52&Q(:,2)>297&Q(:,2)<339,:);x=r(:,2);
plot(a,[297 339],[10 10],'-','LineWidth',.87,'Color',K.axis);T=[];
for j=1:3
    y=max(0,1e4*(1-r(:,6+j-1)));
    h(j)=b.line(a,x,y,tint{j},ls{j},pt{j},11*j:68:numel(x));
    T=[T;y'];
end
set(a,'XLim',[297 339],'XTick',300:5:335,'YLim',[-.7 22],'YTick',0:5:20)
b.key(a,h,{'Case 3','Case 4','Case 5'});
b.data('c',[x T'],'start_deg case3_bp case4_bp case5_bp')
a=b.ax('d',1,3,'M31 arc start (°)','Mixture weight (%)',[17.4 3.5]);
r=P(P(:,1)==5&P(:,2)==2&P(:,4)==1,:);x=(r(:,3)-1)*360/1024;w=100*r(:,8:11);assert(max(abs(sum(w,2)-100))<1e-9)
tint={K.navy,K.D,K.purple,K.green};h=gobjects(1,4);pt={'o','d','s','^'};ls={':','--','-.','-'};
for k=1:4,h(k)=b.line(a,x,w(:,k),tint{k},ls{k},pt{k},3*k:14:numel(x),1.01);end
set(a,'XLim',[304 336],'XTick',305:5:335,'YLim',[-5 106],'YTick',0:25:100)
b.key(a,h,{'36','31a','31b','31c'});
b.data('d',[r(:,1:4) x w],'size law arc corner angle M36 M31a M31b M31c')
a=b.ax('e',2,3,'Angular intervals per end','CP bracket width (bp)',[17.4 3.5]);T=[];res=[256 512 1024];
for n=res
    q=b.read(p+"design_"+n+"/enclosures.csv");q=q(q(:,2)==2&ismember(q(:,1),1:3),:);
    T=[T;[q 1e4*(q(:,8:9)./q(:,7)-1)]];
end
tone=tone([1 3 2]);m=m([1 3 2]);u=gobjects(1,3);
for k=1:3
    v=T(T(:,1)==k,:);z=(1:3)'+.18*(k-2);
    b.range(a,z,v(:,11),v(:,10),tone{k},.99);
    u(k)=b.dot(a,z,v(:,10),tone{k},m{k},4.55,'white');
    b.dot(a,z,v(:,11),tone{k},m{k},4.55);
end
set(a,'XLim',[.55 3.45],'XTick',1:3,'XTickLabel',string(res),'YScale','log',...
    'YMinorTick','off','YMinorGrid','off','YLim',[.18 18],'YTick',[.2 .5 1 2 5 10],'YTickLabel',{'0.2','0.5','1','2','5','10'})
b.key(a,u,{'I, M36','I, M31','D, M58'});
b.data('e',T,'ring law n simple_arcs shared_arcs sample_angle sample upper_simple upper_shared simple_bp shared_bp')
b.finish()
end
