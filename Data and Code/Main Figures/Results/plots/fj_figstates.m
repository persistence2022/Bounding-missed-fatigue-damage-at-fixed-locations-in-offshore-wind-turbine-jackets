function fj_figstates(c,id)
b=fj_plate(c,id,4,49.25);K=b.c;p="results/resampling/";
Q=b.read(p+"state/switch.csv");A=b.read(p+"state/nominal.csv");Z=b.read(p+"state/vertices.csv");
E=b.read("results/mapping/azimuth/256/segment/ends.csv");
S=b.read("results/stability/T_I/selection.csv");S=S(S(:,2)==18,:);
h=gobjects(1,3);lcl={K.navy,K.purple,K.green};pt={'o','s','^'};leg={'Air','CP','Free'};
t0=max(A(:,[4 6]),[],2);T=[];a=b.ax('a',1,1,'Mean wind speed (m/s)','Annual contrast by state (%)',[17.9 3.4]);
plot(a,[3.17 24.83],[0 0],'-','Color',K.axis,'LineWidth',.76)
for l=1:3
    z=Q(Q(:,1)==l,:);v=100*z(:,13:15)/t0(l);x=z(:,3)+.5*(l-2);
    b.range(a,x,v(:,2),v(:,3),lcl{l},1.04);
    h(l)=b.dot(a,x,v(:,1),lcl{l},pt{l},3.92,'white');
    T=[T;[z(:,1:3) x v]];
end
set(a,'XLim',[3.17 24.83],'XTick',4:2:24,'YLim',[-8 18],'YTick',-5:5:15)
b.key(a,h,leg);b.data('a',T,'law group m_s x equal_pct low_pct high_pct')
a=b.ax('b',2,1,'Mean wind speed (m/s)','Adjustable share (%)',[17 3.4]);
plot(a,[3.17 24.83],[100 100],':','Color',K.axis,'LineWidth',.89);T=[];
for l=1:3
    z=Q(Q(:,1)==l,:);x=z(:,3)+.52*(l-2);ok=z(:,6)==1;assert(all(z(~ok,6)==-1))
    y=100*z(:,7:8);y(~ok,:)=112;
    b.range(a,x(ok),zeros(nnz(ok),1),y(ok,1),lcl{l},.73);
    h(l)=b.dot(a,x(ok),y(ok,2),lcl{l},pt{l},4.4);
    b.dot(a,x(~ok),y(~ok,1),lcl{l},pt{l},4.05,'white');
    T=[T;[z(:,1:9) x y]];
end
set(a,'XLim',[3.17 24.83],'XTick',4:2:24,'YLim',[-2 120],...
    'YTick',[0:25:100 112],'YTickLabel',{'0','25','50','75','100','None'})
b.key(a,h,leg);b.data('b',T,'law group m_s first target code lo hi record x plotted_lo plotted_hi')
a=b.ax('c',1,2,'Allocation at 6 m/s','M36 minus M31 (%)',[17 3.4]);T=[];
plot(a,[-.5 3.5],[0 0],'-','Color',K.axis,'LineWidth',.82);
for l=1:3
    z=Z(Z(:,1)==l&Z(:,2)==2,:);r=[A(l,4:7);z(:,4:7)];
    v=100*(r(:,1:2)-r(:,[4 3]))/t0(l);x=(0:3)'+.18*(l-2);
    b.range(a,x,min(0,v(:,1)),max(0,v(:,2)),lcl{l},.87);
    h(l)=b.dot(a,x,v(:,1),lcl{l},pt{l},4.65);
    T=[T;[l*ones(4,1) (0:3)' x v]];
end
set(a,'XLim',[-.5 3.5],'XTick',0:3,'YLim',[-6.65 10.8],'XTickLabel',{'Equal','R07','R08','R09'})
b.key(a,h,leg);b.data('c',T,'law state_choice x lower_pct upper_pct')
a=b.ax('d',2,2,'Loss in D at the switch (%)','',[13.6 3.8]);
ends=[52 18];tone={K.green,K.navy};u=gobjects(1,2);
for k=1:2
    r=E(E(:,2)==ends(k),:);v=100*r(:,12:13);y=(3:-1:1)';
    u(k)=b.range(a,y,v(:,1),v(:,2),tone{k},2.1,true);
    for j=1:3
        b.dot(a,v(j,:),[y(j) y(j)],tone{k},'|',6.1);
        lab=sprintf('%.2f to %.2f',floor(v(j,1)*100)/100,ceil(v(j,2)*100)/100);
        b.mark(a,mean(v(j,:)),y(j)+.34,lab,tone{k},'center',8.4);
    end
end
set(a,'XLim',[33 83],'YLim',[.5 3.72],'YTick',1:3,'YTickLabel',fliplr(leg),'XTick',35:10:80)
b.key(a,u,{'I selects M31','I selects M36'});
b.data('d',E(:,[1 2 5 6 12 13]),'law section fraction_low fraction_high loss_low loss_high')
p1="results/mapping/priority/";G=b.read(p1+"summary.csv");
fix0=G(G(:,1)>0&G(:,2)==0,:);any0=G(G(:,1)>0&G(:,2)==1,:);
T=[fix0(:,[1 3 10]) any0(:,10)];
assert(isequal(T(:,1),[8;16;32])&&all(fix0(:,3)==any0(:,3)))
a=b.ax('e',1,3,'Coarse grid (settings)','Two-way M31 cases',[16.6 3.6]);
clr={K.navy,K.orange};h0=gobjects(1,2);
for j=1:2
    xs=(1:3)'+.17*(2*j-3);
    h0(j)=bar(a,xs,T(:,j+2),.31,'FaceColor',clr{j},'EdgeColor','none');
    for k=1:3
        b.mark(a,xs(k),T(k,j+2)+5.1,string(T(k,j+2)),K.ink,'center',8.6,'bold');
    end
end
set(a,'XLim',[.45 3.55],'XTick',1:3,'XTickLabel',compose('%d (%d)',T(:,1),T(:,2)),...
    'YLim',[0 68],'YTick',0:15:60)
b.key(a,h0,{'Fixed priority','Independent ties'});
b.data('e',T,'grid settings fixed_both independent_both')
a=b.ax('f',2,3,'Angles per end','Loss in D (%)',[17.8 3.6]);
p2=b.read(p1+"paired.csv");y=100*mean(p2(:,15:16),2);
assert(isequal(y(2:4),y(6:8))&&all(p2(:,2)==2)&&all(p2(:,1)==repelem([15;31],4)))
v0=gobjects(1,3);v0(1)=b.line(a,[1 2],y([1 2]),K.I,'-','s',1,1.42);
v0(2)=b.line(a,[1 2],y([5 6]),K.green,'--','^',1,1.35);
v0(3)=b.line(a,2:4,y(2:4),K.navy,'-','o',1:3,1.4);
b.mark(a,.95,47,'M31',K.ink,'center',8.6);
b.mark(a,1.49,78.4,'M36',K.ink,'center',8.6);
b.mark(a,3.47,46.8,'M31',K.ink,'center',8.6);
set(a,'XLim',[.55 4.38],'XTick',1:4,'XTickLabel',{'8','16','32','64'},'YLim',[30 84],'YTick',30:10:80)
b.key(a,v0,{'Start 15','Start 31','Shared'});
b.data('f',[p2(:,[1:9 15:16]) y],'start law case_id side grid offset id256 section degrees loss_lo loss_hi mid_pct')
a=b.ax('g',1,4,'','M36 selected by I (%)',[17.2 3.8 9 10]);T=[];clr={K.gray,K.purple,K.navy};
for l=1:3
    D=b.read(p+"law_"+l+"/intervals.csv");z=D([1 3 5],:);
    assert(isequal(z(:,1),[8;64;0])&&isequal(z(:,3),[6;7;7]))
    T=[T;[l*ones(3,1) z(:,[1 3 7:12])]];
end
Y=zeros(3,4);
for k=1:3
    q=T(k:3:end,:);shift=[-.3 -.1 .3];x=(1:3)'+shift(k);v=100*q(:,8:9);
    b.range(a,x,v(:,1),v(:,2),clr{k},1.7);
    h(k)=b.dot(a,x,v(:,1),clr{k},pt{k},4.7,'white');
    if k==3
        for t=1:3,b.mark(a,x(t)-.015,v(t,2)+8.45,compose('%.2f',floor(v(t,1)*100)/100),K.navy,'center',8.3);end
    end
    if k<3,Y(:,2*k-1:2*k)=v;else,Y=v(:,1)-Y(:,[2 4]);end
end
u=b.dot(a,(1:3)'+.1,100*S(:,4),K.red,'x',5.7);
set(a,'XLim',[.47 3.53],'XTick',1:3,'XTickLabel',leg,'YLim',[29 106],'YTick',30:15:90)
b.key(a,[h u],{'8','64','Continuous','Sample'});
b.data('g',T,'law grid depth count M36 M31 unclassified lower upper')
b.data('draws',S,'law section count share')
a=b.ax('h',2,4,'','Disagreement lower bound (%)',[17.8 3.6 9 10]);
assert(all(Y>0,'all'))
w=bar(a,1:3,Y,.73,'EdgeColor','none');w(1).FaceColor=clr{1};w(2).FaceColor=clr{2};
set(a,'XLim',[.48 3.52],'XTick',1:3,'XTickLabel',leg,'YLim',[0 6.2],'YTick',0:1:6)
b.key(a,w,{'8 vs continuous','64 vs continuous'});
b.data('h',[(1:3)' Y],'law minimum_8_pct minimum_64_pct')
b.finish()
end
