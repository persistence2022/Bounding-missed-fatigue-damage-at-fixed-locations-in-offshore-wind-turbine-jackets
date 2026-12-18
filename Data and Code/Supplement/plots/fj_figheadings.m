function fj_figheadings(c,id)
b=fj_plate(c,id,3,58);K=b.c;p="results/readings/design_1024/challenge/";
Y=b.read(p+"year.csv");S=b.read(p+"states.csv");I=b.read(p+"individual.csv");
A=b.read(p+"realizations.csv");L=b.read("results/studies/T_I/locations.csv");
G=readtable(b.path("results/mechanism/T/records.csv"),'TextType','string');
a=b.ax('a',1,1,'','Largest annual loss (bp)',[17.3 3.4 9 10]);T=[];h=gobjects(1,3);
grids=[8 64 1024];tone={K.gray,K.purple,K.navy};pt={'o','s','^'};labels={'T I','T D','R I','R D','W I','W D'};
for j=1:3
    w=Y(Y(:,3)==grids(j),:);x=(1:6)'+.229*(j-2);d=2*w(:,1)+w(:,2)-2;
    lo=1e4*(1-accumarray(d,w(:,11),[],@min));hi=1e4*(1-accumarray(d,w(:,10),[],@min));
    b.range(a,x,lo,hi,tone{j},1);
    h(j)=b.dot(a,x,hi,tone{j},pt{j},4.65,'white');
    T=[T;[repelem((1:3)',2) repmat([1;2],3,1) repmat(grids(j),6,1) x lo hi]];
end
set(a,'XLim',[.47 6.53],'XTick',1:6,'XTickLabel',labels,'YLim',[-2 49],'YTick',0:10:40)
b.key(a,h,{'8 angles','64 angles','1024 angles'});
b.data('a',T,'series map grid x loss_lower_bp loss_upper_bp')
a=b.ax('b',2,1,'Mean wind speed (m/s)','Annual CP share (%)',[17 3.5]);
y=Y(Y(:,1)==1&Y(:,2)==1&Y(:,3)==1024&Y(:,4)==2,:);w=A(A(:,1)==1&A(:,2)==1&A(:,4)==1024,:);
z=w(w(:,5)==y(5),:);assert(isequal(z(:,3),G.slot))
v=G.weight.*z(:,8);assert(abs(sum(v)/y(7)-1)<1e-10)
x=(4:2:24)';v=100*reshape(v,3,11)'/y(7);g=bar(a,x,v,.69,'stacked','EdgeColor','none');palette={K.navy,K.aqua,K.purple};
for k=1:3,g(k).FaceColor=palette{k};end
set(a,'XLim',[2.8 25.2],'XTick',x,'YLim',[0 1.08*max(sum(v,2))])
b.key(a,g,{'R07','R08','R09'});b.data('b',[x v],'m_s R07_pct R08_pct R09_pct')
a=b.ax('c',1,2,'Mean wind speed (m/s)','CP loss floor in I (%)',[17 3.4]);
q=S(S(:,1)==1&S(:,2)==1&S(:,3)==1024&S(:,4)==2,:);z=I(I(:,1)==1&I(:,2)==1&I(:,3)==1024&I(:,4)==2,:);
x=(4:2:24)';y=100*(1-reshape(z(:,11),3,11)');u=100*(1-q(:,10));yr=[min(y,[],2) max(y,[],2)];
plot(a,[3.32 24.68],[1 1],':','Color',K.axis,'LineWidth',.86);
k=b.range(a,x-.19,yr(:,1),yr(:,2),K.gray,1.32);
b.dot(a,x-.19,yr(:,2),K.gray,'s',3.9,'white');e=b.dot(a,x+.19,u,K.I,'s',4.5);
set(a,'XLim',[3.32 24.68],'XTick',x,'YLim',[-2 42],'YTick',0:10:40)
b.key(a,[k e],{'Single records','State average'});
b.data('c',[x y u],'m_s R07 R08 R09 mean_field')
a=b.ax('d',2,2,'Mean wind speed (m/s)','CP loss floor in I (%)',[17 3.4]);
T=[];tone={K.navy,K.I};pt={'o','d'};style={'-','--'};g=gobjects(1,2);
for i=1:2
    q=S(S(:,1)==i+1&S(:,2)==1&S(:,3)==1024&S(:,4)==2,:);
    g(i)=b.line(a,x,100*(1-q(:,10)),tone{i},style{i},pt{i},i:2:11);
    T=[T;[q(:,1) x q(:,6) q(:,7) 100*(1-q(:,10))]];
end
set(a,'XLim',[3.32 24.68],'XTick',x,'YLim',[-1.4 28],'YTick',0:5:25)
b.key(a,g,{'R at 0°','W at 45°'});
b.data('d',T,'series m_s target chosen_section floor_pct')
seq=["T","W"];idx=[23 11];section=[17 53];
for j=1:2
    a=b.ax(char('d'+j),j,3,'Local angle (°)','Record CP damage ratio',[17.6 3.5]);
    group=2*j-1;z=I(I(:,1)==group&I(:,2)==1&I(:,3)==1024&I(:,4)==2&I(:,5)==idx(j),:);
    w=b.read("results/studies/"+seq(j)+"_I/record_values.csv");w=w(w(:,2)==idx(j),:);
    assert(height(w)==3840&&isequal(w(:,1),L(:,1)))
    i=z(7);assert(ceil(i/64)==section(j)&&z(8)==52&&abs(w(i,6)/z(9)-1)<1e-9)
    x=(0:64)'*360/64;first=(section(j)-1)*64+[1:64 1];second=51*64+[1:64 1];
    y=[w(first,6) w(second,6)]/z(9);
    rivalColors={K.axis,K.purple};
    f=b.line(a,x,y(:,1),rivalColors{j},'-','o',1:8:65);
    t=b.line(a,x,y(:,2),K.green,'--','s',4:8:65);
    m=A(A(:,1)==group&A(:,2)==1&A(:,3)==idx(j)&A(:,4)==1024&A(:,5)==52,:);
    assert(abs(m(8)/z(9)-z(11))<1e-9);
    r=b.dot(a,m(6),m(8)/z(9),K.red,'d',5.4);
    set(a,'XLim',[-4 364],'XTick',0:60:360,'YLim',[-.04 1.085],'YTick',0:.25:1)
    name="J"+L(i,3)+"-M"+L(i,4);b.key(a,[f t r],{name,'J22-M31','Selected'});
    b.data(char('d'+j),[first' second' x y],'rival_id M31_id angle_deg rival M31')
    b.data("read_"+j,[group idx(j) i z(9) m(5:6) m(8) z(11)],'series slot reference scale end angle value upper')
end
b.finish()
end
