function fj_figexchange(c,id)
b=fj_plate(c,id,3,59);K=b.c;
base="results/local/exchange/";s=base+"T/";
L=b.read(s+"loads.csv");X=b.read(base+"swaps.csv");Q=b.read(s+"paired.csv");
R=b.read(s+"maxima.csv");F=b.read(base+"frontier.csv");G=b.read(s+"guarantee.csv");
assert(height(X)==10&&height(L)==330&&height(Q)==540&&height(G)==1728)
x=(1:10)';tint={K.green,K.purple};yl={'Force change (%)','Moment change (%)'};
for j=1:2
    a=b.ax(char('a'+j-1),j,1,'Exchange index',yl{j},[16 4]);
    y=reshape(100*L(:,7+2*j),10,[])';
    q=[min(y);median(y);max(y)]';
    for k=1:10,h(1)=plot(a,[k k],q(k,[1 3]),'-','LineWidth',1.7,'Color',K.rule);end
    h(2)=b.dot(a,x,q(:,2),tint{j},'o',4.6);
    set(a,'XTick',x,'XLim',[.4 10.6],'YLim',[0 1.10*max(q(:))])
    b.key(a,h,{'Min to max','Median'});
    b.data(string(char('a'+j-1)),[X(:,[1 4 5]) q],'exchange member_a member_b min_pct median_pct max_pct')
end
b.data('records',L(:,[1 2 9:12]),'record exchange force_ratio force_peak_mn moment_ratio moment_peak_mnm')
a=b.ax('c',1,2,'Exchange index','Relative peak damage',[16 4]);
d=R(R(:,1)==8,:);m=reshape(d(:,7),11,[])';v=m(:,2:end)./m(:,1);q=[min(v);median(v);max(v)]';
assert(all(reshape(d(:,5),11,[])==(0:10)','all'))
plot(a,[.4 10.6],[1 1],':','Color',K.axis,'LineWidth',.92)
for k=1:10,h(1)=plot(a,[k k],q(k,[1 3]),'-','LineWidth',1.7,'Color',K.rule);end
h(2)=b.dot(a,x,q(:,2),K.D,'o',4.55);
set(a,'XTick',x,'XLim',[.4 10.6],'YLim',[.91*min([1;q(:)]) 1.08*max([1;q(:)])])
b.key(a,h,{'Min to max','Median'});
b.data('c',[x q],'exchange min median max')
a=b.ax('d',2,2,'Exchange index','Worst location loss (%)',[16 4]);
q=Q(Q(:,1)==8,:);u=100*(1-min(reshape(q(:,7),10,[]),[],2));v=100*(1-min(reshape(q(:,8),10,[]),[],2));
assert(all(u<=v+1e-7));z=100*(1-min(G(G(:,1)==8&G(:,5)==0,9)));
h(3)=plot(a,[.4 10.6],z*[1 1],'--','Color',K.red,'LineWidth',1.1);
for k=1:10,plot(a,k+[.16 -.16],[u(k) v(k)],'-','Color',K.rule,'LineWidth',1.2);end
h(1)=b.dot(a,x-.16,v,K.gray,'s',5.15,'white');h(2)=b.dot(a,x+.16,u,K.D,'o',4.3);
set(a,'XTick',x,'XLim',[.4 10.6],'YLim',[-.055 1.13]*max([.05;v;z]))
b.key(a,h,{'Initial','Pair','All states'});
b.data('d',[x v u z*ones(10,1)],'exchange original_loss_pct pair_loss_pct full_loss_pct')
a=b.ax('e',1,3,'Extra cuts observed','Guaranteed loss (%)',[16 4]);
masks=F(F(:,1)==0&F(:,2)==0,:);z=[];
for j=0:5
    q=masks(masks(:,4)==j,:);loss=100*(1-q(:,5));
    dx=linspace(-.41,.41,height(q))';if height(q)==1,dx=0;end
    z=[z;q(:,3:4) j+dx loss 100*(1-q(:,6))];
end
h(1)=b.dot(a,z(:,3),z(:,5),K.gray,'s',3.4,'white');
h(2)=b.dot(a,z(:,3),z(:,4),K.green,'.',6.7);
set(a,'XTick',0:5,'XLim',[-.45 5.45],'YLim',[-.055 1.12]*max([.05;z(:,5)]))
b.key(a,h(1:2),{'Initial site','Common site'});
b.data('e',z,'mask n display_x common_loss_pct initial_loss_pct')
a=b.ax('f',2,3,'','Extra cuts required',[15 4 9 10]);
f=b.read(base+"minimum.csv");levels=[1 8;1 9;1 10;2 8;3 8;0 0];q=[];
for k=1:6
    w=f(f(:,1)==levels(k,1)&f(:,2)==levels(k,2),:);
    assert(isequal(w(:,3),[.99;.95;.9]))
    q=[q;w(:,4)'];
end
col={K.navy,K.purple,K.green};pt={'o','s','^'};
for k=1:3,h(k)=b.dot(a,(1:6)'+.215*(k-2),q(:,k),col{k},pt{k},4.9,'white');end
set(a,'XTick',1:6,'XTickLabel',{'T D','T U','T E','R D','W D','All'},'XLim',[.45 6.55],'YLim',[-.35 4.35],'YTick',0:4)
b.key(a,h,{'99%','95%','90%'});
b.data('f',[levels q],'cohort variant keep99 keep95 keep90')
b.finish()
end
