function fj_figeffects(c,id)
b=fj_plate(c,id,3,58);K=b.c;
path="results/mechanism/";seq=["T","R","W"];law={'Air','CP','Free'};
col={K.navy,K.purple,K.green};pt={'o','s','^'};J=[];F=[];
for k=1:3
    p=path+seq(k)+"/";r=b.read(p+"interaction.csv");t=b.read(p+"direction/field.csv");
    J=[J;[k*ones(height(r),1) r]];F=[F;[k*ones(height(t),1) t]];
end
for i=1:2
    if i==1,yl='Damage interaction (%)';lim=[-33 39];ticks=-30:15:30;
    else,yl='Loss interaction (pp)';lim=[-84 8];ticks=-80:20:0;end
    a=b.ax(char('a'+i-1),i,1,'',yl,[17 3 9 14]);
    plot(a,[.5 7.5],[0 0],'-','Color',K.axis,'LineWidth',.84)
    h=gobjects(1,3);T=[];
    for l=1:3
        q=J(J(:,3)==l,:);x=q(:,1)+4*(q(:,2)-1)+.185*(l-2);y=100*q(:,13+i);
        b.range(a,x,min(y,0),max(y,0),col{l},.91);
        h(l)=b.dot(a,x,y,col{l},pt{l},4.7);
        T=[T;[q(:,1:4) x y]];
    end
    set(a,'XLim',[.5 7.5],'XTick',[1:3 5:7],'XTickLabel',{'T','R','W','T','R','W'},'YLim',lim,'YTick',ticks);
    plot(a,[4 4],lim,'Color',K.rule,'LineWidth',.8);
    labels={'Nominal','Effective'};
    yy=repmat(lim(1)-.239*diff(lim),1,2);
    for k=1:2,b.mark(a,2+4*(k-1),yy(k),labels{k},K.axis,'center',8.5,'bold');end
    b.key(a,h,law);
    b.data(char('a'+i-1),T,'series metric law reference x effect_points')
end
X=b.read(path+"T/direction/local.csv");G=readtable(b.path(path+"T/records.csv"),'TextType','string');
q=[2914 3319];cc={K.D,K.green};mk={'d','s'};pattern={'-.','--'};
for i=1:2
    if i==1,yl='Local covariance ratio (%)';lim=[-5 7];y0=0;
    else,yl='Matched damage ratio in air';lim=[.48 1.75];y0=1;end
    a=b.ax(char('c'+i-1),i,2,'Mean wind speed (m/s)',yl,[17 3.4]);
    plot(a,[3.28 24.72],y0*[1 1],':','Color',K.axis,'LineWidth',1);
    h=gobjects(1,2);T=[];
    for k=1:2
        r=X(X(:,1)==1&X(:,2)==q(k),:);assert(isequal(r(:,3),G.slot))
        if i==1,z=100*r(:,4);else,z=r(:,7)./r(:,6);end
        w=reshape(z,3,11);x=(4:2:24)'+(k-1.5)*.46;
        v=median(w,1)';lo=min(w,[],1)';hi=max(w,[],1)';
        b.range(a,x,lo,hi,cc{k},1.1);
        h(k)=b.line(a,x,v,cc{k},pattern{k},mk{k},[],1.02);
        T=[T;[q(k)*ones(11,1) (4:2:24)' x w' v]];
    end
    set(a,'XLim',[3.28 24.72],'XTick',4:2:24,'YLim',lim)
    b.key(a,h,{'M58 at 185.625°','M31 at 303.75°'});
    b.data(char('c'+i-1),T,'position m_s x R07 R08 R09 median')
end
a=b.ax('e',0,3,'Brace end index','Same signs (%)',[17.1 3.5]);
X=b.read(path+"T/direction/points.csv");T=[];h=gobjects(1,3);
for l=1:3
    q=X(X(:,1)==l,:);assert(all(q(:,5)==0))
    v=sum(reshape(q(:,4),64,60))';x=(1:60)'+.22*(l-2);
    y=100*v/(33*64);b.range(a,x,zeros(60,1),y,K.rule,.55);
    h(l)=b.dot(a,x,y,col{l},pt{l},3.3,'white');
    T=[T;[repmat(l,60,1) (1:60)' v x y]];
end
set(a,'XLim',[.1 60.9],'XTick',[1 5:5:60],'YLim',[-1 25.6],'YTick',0:5:25)
b.key(a,h,law);
b.data('e',T,'law section same_sign x percent')
b.data('field',F,'series law cells resolved opposite same near_zero min_change max_change')
b.finish()
end
