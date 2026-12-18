function fj_figsample(c,id)
b=fj_plate(c,id,3,58);K=b.c;
root="results/";paths=["D","I"];labels={'Air','CP','Free'};colors={K.D,K.I};sy={'o','s'};
cols={K.D,K.purple,K.green};pt={'o','s','^'};ls={'-','--',':'};
L=b.read(root+"studies/T_D/locations.csv");ends=L([2881;2945],3:4);
assert(isequal(ends,[14 58;15 59]));endtags={'M58','M59','Both'};
for j=1:2
    src=root+"pairs/T_"+paths(j)+"_from_T_"+paths(3-j)+"/";
    P{j}=b.read(src+"percentiles.csv");E{j}=b.read(src+"deletion.csv");
    Q{j}=b.read(src+"point.csv");
    assert(height(P{j})==54 && height(E{j})==99)
end
for t=1:2
    if t==1,metric=3;scale=1;yl='Annual peak damage';key={'D','I'};
    else,metric=9;scale=100;yl='Location loss (%)';key={'D at I choice','I at D choice'};end
    a=b.ax(char('a'+t-1),t,1,'',yl,[17 4 9 10]);tab=[];h=gobjects(1,2);
    for j=1:2
        u=P{j};u=u(u(:,2)==metric,:);v=E{j};
        assert(max(abs(u(:,3)-Q{j}(:,metric+1)))<1e-10)
        lo=accumarray(v(:,2),v(:,3+metric),[3,1],@min);
        hi=accumarray(v(:,2),v(:,3+metric),[3,1],@max);
        x=u(:,1)+.32*(j-1.5);tab=[tab;repmat(j,3,1) x u(:,[1 3:6]) lo hi];
        y=scale*u(:,3:6);
        for k=1:3
            plot(a,[x(k) x(k)],y(k,[2 4]),'LineWidth',1.25,'Color',colors{j});
            plot(a,x(k)+[-.066 .066],y(k,[3 3]),'LineWidth',1.2,'Color',colors{j});
            plot(a,[x(k) x(k)]+.08,scale*[lo(k) hi(k)],'LineWidth',2,'Color',K.gray);
        end
        h(j)=b.dot(a,x,y(:,1),colors{j},sy{j},4.8,'white');
    end
    hi=max(tab(:,4:end),[],'all')*scale;
    set(a,'XLim',[.55 3.5],'XTick',1:3,'XTickLabel',labels,'YLim',[-.03 1.095]*hi);
    b.key(a,h,key);b.data(string(char('a'+t-1)),tab,'reference x law estimate q025 q50 q975 drop_min drop_max');
end
p=root+"stability/T_D/";M=b.read(p+"samples.csv");A=b.read(p+"sampling.csv");R=b.read(p+"radius.csv");G=b.read(p+"curve.csv");
a=b.ax('c',1,2,'','Draws selecting an end (%)',[17 4 9 10]);
N=b.read(root+"stability/T_I/samples.csv");assert(height(M)==60000 && isequal(M(:,1:2),N(:,1:2)))
assert(isequal(L([1089 3265],3:4),[6 36;22 31]))
m=zeros(3,3);g=(.5:.005:1.6)';v=zeros(numel(g),3);w=[];
for e=1:3
    q=M(:,1)==e;assert(nnz(q)==20000&&all(M(q,4)==2914))
    n=N(q,5);assert(all(n==18|n==52))
    m(e,:)=100*[mean(M(q,5)==46) mean(n==18) mean(n==52)];
    loss=M(q,7);assert(all(loss>0 & M(q,6)==0 & M(q,8)==0))
    v(:,e)=100*mean(loss>g'/100,1)';
    assert(abs(v(101,e)-100*A(A(:,1)==e&A(:,2)==2,7))<1e-10)
    w=[w;M(q,[1 2 5]) N(q,5) 100*loss];
end
u=bar(a,1:3,m,.86,'EdgeColor','none');u(1).FaceColor=K.D;u(2).FaceColor=K.navy;u(3).FaceColor=K.green;
set(a,'XLim',[.5 3.5],'YLim',[0 105],'XTick',1:3,'XTickLabel',labels,'YTick',0:20:100);
b.key(a,u,{'D  M58','I  M36','I  M31'});b.data('c',[(1:3)' m],'law D_J14_M58 I_J6_M36 I_J22_M31');
a=b.ax('d',2,2,'Loss threshold at M59 (%)','Draws above threshold (%)',[17 4]);
h=gobjects(1,3);palette={K.navy,K.purple,K.green};
plot(a,[1 1],[-4 104],':','Color',K.axis,'LineWidth',.89)
for e=1:3
    pos=unique([find(v(:,e)<=80,1) find(v(:,e)<=23,1) 101]);
    h(e)=b.line(a,g,v(:,e),palette{e},ls{e},pt{e},pos);
end
set(a,'XLim',[.52 1.6],'XTick',.6:.2:1.6,'YLim',[-4 105],'YTick',0:20:100);
b.key(a,h,labels);b.data('d',[g v],'threshold_pct air cp free');
b.data('d_full',w,'law draw D_end I_end D_loss_when_M59_pct')
a=b.ax('e',1,3,'Range perturbation bound (%)','Largest loss in air (%)',[17 4]);
v=G(G(:,1)==1&G(:,2)<=3&G(:,3)<=.05+1e-10,:);
for g=1:3
    r=v(v(:,2)==g,:);
    h(g)=b.line(a,100*r(:,3),100*r(:,8),cols{g},ls{g},pt{g},2*g:9:height(r));
end
set(a,'XLim',[-.06 5.1],'YLim',[-.04 1.09]*max(100*v(:,8)),'XTick',0:5)
b.key(a,h,endtags);b.data('e',v,'law group epsilon own outside pos_own pos_outside loss');
a=b.ax('f',2,3,'','Range margin for 5% loss (%)',[17 4 9 10]);u=R(R(:,5)==.05&R(:,2)<=3,:);
for g=1:3
    r=u(u(:,2)==g,:);assert(all(r(:,12)-r(:,11)<1e-10));x=(1:3)'+.21*(g-2);
    for e=1:3,plot(a,[x(e) x(e)],100*r(e,9:10),'-','LineWidth',1.28,'Color',cols{g});end
    h(g)=b.dot(a,x,100*r(:,12),cols{g},pt{g},4.9,'white');
end
set(a,'XLim',[.5 3.5],'YLim',[-.05 1.07]*100*max(u(:,10)),'XTick',1:3,'XTickLabel',labels)
b.key(a,h,endtags);b.data('f',u(:,[1:6 9:12 15:16]),'law group first last loss initial cubic_or_fifth_lower cubic_or_fifth_upper lower upper own outside');
b.finish()
end
