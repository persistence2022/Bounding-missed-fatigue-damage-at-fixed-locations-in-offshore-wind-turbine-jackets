function fj_figambiguity(c,id)
b=fj_plate(c,id,2,65);K=b.c;
base="results/local/exchange/";s=base+"T/";r=base+"radius/";
J=readtable(b.path("results/local/locations.csv"),'TextType','string','VariableNamingRule','preserve');
P=b.read(s+"profiles.csv");L=b.read(s+"loads.csv");R=b.read(s+"register.csv");
F=b.read(r+"frontier.csv");Q=b.read(r+"thresholds.csv");
Y=reshape(P(P(:,1)==8,4),height(J),11);idx=J.construction=="C"&J.wall==1;
Y=Y(idx,[1 6]);Z=Y./max(Y,[],1);[z,i]=max(min(Z,[],2));[~,w]=max(Z(:,1));
assert(height(Y)==1729 && .92<z && z<.93)
a=b.ax('a',1,1,'Initial recovery (%)','Recovery after exchange (%)');
u=100*Z;sel=all(u>=70,2);x=[70 102];
b.band(a,95,102,[95 102],K.pale);
for k=[90 95]
    plot(a,[k k 102],[102 k k],':','Color',K.axis,'LineWidth',.87)
end
h(1)=b.dot(a,u(sel,1),u(sel,2),K.gray,'o',3.95,'white');
h(2)=b.dot(a,u(w,1),u(w,2),K.D,'s',5.45);
h(3)=b.dot(a,u(i,1),u(i,2),K.red,'^',5.6);
set(a,'XLim',x,'YLim',x,'XTick',70:5:100,'YTick',70:5:100)
b.key(a,h,{'Sites','Initial best','Joint best'});
b.data('a',[J.position(idx) Y Z sel (1:height(Y))'==w (1:height(Y))'==i],...
    'position initial exchanged recovery_initial recovery_exchanged shown initial_peak joint_best')
a=b.ax('b',2,1,'Mean wind speed (m/s)','Half distance (%)');
q=L(L(:,2)==5,:);assert(height(q)==33 && all(q(:,1)==R(:,6)))
v=100*q(:,[9 11])/sqrt(8);x=2*R(:,3)+2+.39*(R(:,4)-8);
[z,i]=max(v(:,2));assert(i==19 && abs(z-max(v,[],'all'))<1e-10)
for j=1:numel(x)
    plot(a,[x(j) x(j)],v(j,:),'-','Color',K.rule,'LineWidth',.78)
end
h(1)=b.dot(a,x,v(:,1),K.green,'o',3.65,'white');h(2)=b.dot(a,x,v(:,2),K.purple,'s',3.3);
b.mark(a,x(i),z+.46,"16 m/s, R07",K.purple,'center',8.5);
set(a,'XLim',[2.8 25.2],'XTick',4:2:24,'YLim',[0 6.2],'YTick',0:6)
b.key(a,h(1:2),{'Force','Moment'});
b.data('b',[R(:,[6 3 4]) x v],'slot group realization displayed_speed force_pct moment_pct')
F=F(F(:,1)==0&F(:,2)==0,:);Q=Q(Q(:,9)==31,:);
a=b.ax('c',1,2,'Extra cuts observed','Feasible cut sets');
tint={K.navy,K.purple,K.green};pt={'o','s','^'};ls={'-','--',':'};
n=zeros(6,3);assert(height(F)==96 && height(Q)==270)
for k=1:3
    g=F(F(:,3)==k,:);assert(height(g)==32)
    for j=0:5,n(j+1,k)=sum(g(:,6)==j&g(:,7)>0);end
    u=(0:5)'+.215*(k-2);
    for j=1:6
        if n(j,k)>0,plot(a,[u(j) u(j)],[0 n(j,k)],'-','Color',tint{k},'LineWidth',1.34);end
    end
    h(k)=b.dot(a,u,n(:,k),tint{k},pt{k},4.75,'white');
end
set(a,'XLim',[-.45 5.45],'XTick',0:5,'YLim',[-.28 max(n(:))+.6],'YTick',0:max(n(:)))
b.key(a,h,{'99%','95%','90%'});
b.data('c',[(0:5)' [1 5 10 10 5 1]' n],'extra available keep99 keep95 keep90')
a=b.ax('d',2,2,'Observation error bound (%)','Conditions meeting target',[15.7 5]);
assert(all((Q(:,12)==Q(:,13))|abs(Q(:,13)-Q(:,12))<1e-8))
e=100*Q(:,12);t=unique([0;e(isfinite(e));12.5]);y=zeros(height(t),3);
plot(a,z*[1 1],[41 94],':','Color',K.axis,'LineWidth',.86);
for k=1:3
    v=e(Q(:,7)==k);assert(length(v)==90)
    y(:,k)=sum(t<v',2);
    [x,w]=stairs(t,y(:,k));h(k)=b.line(a,x,w,tint{k},ls{k},'none',[],1.65-.19*k);
end
set(a,'XLim',[0 12.5],'XTick',0:2:12,'YLim',[41 94],'YTick',45:5:90)
b.key(a,h,{'99%','95%','90%'});
b.data('d',[t y],'error_pct keep99 keep95 keep90')
b.data('d_all',Q(:,[1:8 12:18]),'condition cohort variant sequence wall law level target lower upper pair conflict cut slot block')
b.finish()
end
