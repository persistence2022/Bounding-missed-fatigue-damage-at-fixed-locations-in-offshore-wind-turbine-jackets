function fj_figfactor(c,id)
b=fj_plate(c,id,3,58);K=b.c;p="results/mechanism/T/";
Z=b.read(p+"energy.csv");G=readtable(b.path(p+"records.csv"),'TextType','string');
Y=b.read(p+"interaction.csv");J=b.read(p+"matched/decisions.csv");U=b.read(p+"spectrum/contrast.csv");
R=Z(Z(:,2)==2,:);assert(all(R(:,1)==G.slot)&&all(abs(R(:,3)./R(:,11)-1)<1e-10))
x=(4:2:24)';e=zeros(11,3);
for j=1:3,e(:,j)=accumarray(G.group,G.weight.*R(:,j+5));end
assert(max(abs(sum(e(:,1:2),2)./e(:,3)-1))<1e-10)
a=b.ax('a',1,1,'Mean wind speed (m/s)','Share of field error (%)',[16.6 3.5]);
v=100*e(:,1:2)./e(:,3);k=bar(a,x,v,.7,'stacked','EdgeColor','none');k(1).FaceColor=K.green;k(2).FaceColor=K.red;
set(a,'XLim',[2.8 25.2],'XTick',x,'YLim',[0 103],'YTick',0:20:100)
b.key(a,k,{'Within span (A)','Outside span (B)'});
b.data('a',[x e v],'speed_m_s A2 B2 difference2 within_pct outside_pct')
a=b.ax('b',2,1,'Residual multiplier','Damage at D peak (%)',[16.7 3.6]);
y=Y(Y(:,1)==2&Y(:,2)==1,:);w=100*[y([9 5 7])' y([10 6 8])'];x=(-1:1)';
g=b.line(a,x,w(:,1),K.I,'--','s');f=b.line(a,x,w(:,2),K.green,'-','d');
d0=b.dot(a,1,100,K.D,'o',5.3);set(a,'XLim',[-1.27 1.27],'YLim',[0 110],'XTick',x,'YTick',0:20:100);
b.key(a,[g f d0],{'From I','From K','D'});
b.data('b',[x w],'coefficient I_plus_coefficient_B_pct K_plus_coefficient_B_pct')
law={'Air','CP','Free'};color={K.navy,K.purple,K.green};mark={'o','s','^'};
for j=1:2
    if j==1,ix=[10 11];yl='Damage at D peak (%)';lim=[-9 270];ticks=0:50:250;
    else,ix=[6 7];yl='Location loss in D (%)';lim=[-4 83];ticks=0:20:80;
    end
    a=b.ax(char('b'+j),j,2,'',yl,[17.3 3.6 9 9.5]);h=gobjects(1,3);
    if j==1,plot(a,[.5 4.5],[100 100],':','Color',K.axis,'LineWidth',1.05);end
    for l=1:3
        z=J(J(:,2)==l,:);v=100*z(:,ix);xx=z(:,1)+.254*(l-2);d=.062;
        plot(a,[xx-d xx+d]',v','LineWidth',.94,'Color',color{l});
        b.dot(a,xx-d,v(:,1),color{l},mark{l},4.65,'white');
        h(l)=b.dot(a,xx+d,v(:,2),color{l},mark{l},4.55);
    end
    set(a,'XLim',[.5 4.5],'XTick',1:4,'XTickLabel',{'I','K','K − B','A'},'YLim',lim,'YTick',ticks)
    raw=b.dot(a,NaN,NaN,K.axis,'o',4.65,'white');scaled=b.dot(a,NaN,NaN,K.axis,'o',4.55);
    b.key(a,[h raw scaled],[law {'Raw','Matched'}]);
    xx=J(:,1)+.254*(J(:,2)-2);
    b.data(char('b'+j),[J(:,1:5) xx-d xx+d 100*J(:,ix)],'branch law reference raw_point matched_point x_raw x_matched raw_pct matched_pct')
end
a=b.ax('e',1,3,'','Log ratio of rival to reference',[17.2 3.5 9 9.5]);
z=U(U(:,1)==3&U(:,2)==1&U(:,3)==3,:);assert(z(4)==2914&&z(5)==3319)
v=[log(z(6)) z(14:15) z(11:12)];w=cumsum(v);assert(abs(w(end)-log(z(7)))<1e-10)
plot(a,[.48 6.52],[0 0],'-','Color',K.axis,'LineWidth',.8)
cl={K.D K.gray K.navy K.purple K.orange K.red};
for j=1:6
    if j<=5,r=w(j);t=r-v(j);else,r=w(end);t=0;end
    xx=j+[-.32 .32 .32 -.32];patch(a,xx,[t t r r],[1 1 1],'FaceColor',cl{j},'EdgeColor','none')
    if j<=5,plot(a,[j+.32 j+.68],[r r],'--','Color',K.axis,'LineWidth',.81);end
end
set(a,'XLim',[.48 6.52],'XTick',1:6,'XTickLabel',{'D','Count','Mean','Shape','Knee','Final'},'YLim',[-.68 .20],'YTick',-.6:.2:.2)
b.data('e',[(1:5)' v' w'],'term increment cumulative_log')
a=b.ax('f',2,3,'','Rival to reference ratio',[17.2 3.5 9 9.5]);
h=gobjects(1,3);M=[];
plot(a,[.53 5.47],[1 1],':','Color',K.axis,'LineWidth',1.02)
for l=1:3
    z=U(U(:,1)==3&U(:,2)==l&U(:,3)==3,:);
    r=[z(6)*exp([0 z(10) z(11) z(10)+z(11)]) z(7)]';
    xx=(1:5)'+(l-2)*.156;
    b.range(a,xx,min(r,1),max(r,1),color{l},.95);
    h(l)=b.dot(a,xx,r,color{l},mark{l},4.7);
    M=[M;[l*ones(5,1) (1:5)' xx r]];
end
set(a,'XLim',[.53 5.47],'XTick',1:5,'XTickLabel',{'D','V only','H only','Both','Final'},'YLim',[.48 1.18],'YTick',.5:.1:1.1)
b.key(a,h,law);b.data('f',M,'law term x rival_over_reference')
b.finish()
end
