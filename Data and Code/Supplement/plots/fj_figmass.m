function fj_figmass(c,id)
b=fj_plate(c,id,2,63);K=b.c;p="results/resampling/";
Q=[];G=[];
for l=1:3
    k=p+"law_"+l+"/";Z=b.read(k+"intervals.csv");X=b.read(k+"buckets.csv");
    assert(all(Z(:,7)==27^11)&all(Z(:,7)==sum(Z(:,8:10),2)))
    Q=[Q;[repmat(l,5,1) (1:5)' Z]];G=[G;[repmat(l,height(X),1) X]];
end
assert(isequal(Q(1:5,3:5),[8 11 6;64 11 6;64 11 7;0 11 6;0 11 7]))
law={'Air','CP','Free'};cc={K.navy,K.purple,K.green};mk={'o','s','^'};sty={'-','--',':'};
h=gobjects(1,3);codes={'8, 6','64, 6','64, 7','C, 6','C, 7'};
for j=1:2
    if j==1,yl='Unresolved mass (%)';else,yl='Join time (s)';end
    a=b.ax(char('a'+j-1),j,1,'Angles and prefix length',yl,[18 3.4]);T=[];
    for l=1:3
        t=Q(Q(:,1)==l,:);x=t(:,2)+.207*(l-2);
        if j==1,y=100*t(:,12)./t(:,9);else,y=t(:,17);end
        assert(all(y>0))
        h(l)=b.dot(a,x,y,cc{l},mk{l},4.7,'white');
        T=[T;[t(:,[1:3 5 8 9 12]) x y]];
    end
    set(a,'XLim',[.5 5.5],'XTick',1:5,'XTickLabel',codes,'YScale','log','YMinorTick','off','YMinorGrid','off')
    if j==1
        set(a,'YLim',[5e-8 4.6],'YTick',[1e-7 1e-5 .001 .1 1],'YTickLabel',{'1e−7','1e−5','0.001','0.1','1'})
    else
        set(a,'YLim',[.72*min(T(:,end)) 1.47*max(T(:,end))],'YTick',[.3 1 3 10 30 100 300],...
            'YTickLabel',{'0.3','1','3','10','30','100','300'})
    end
    b.key(a,h,law);
    b.data(char('a'+j-1),T,'law setting grid prefix_length buckets total unresolved x value')
end
a=b.ax('c',1,2,'Bucket rank by unresolved mass','Cumulative share (%)',[17.4 3.4]);T=[];
for l=1:3
    q=sortrows(G(G(:,1)==l&G(:,2)==0&G(:,3)==7,:),10,'descend');
    assert(sum(q(:,7))==27^11&&sum(q(:,10))==Q(5*l,12))
    x=(1:height(q))';y=100*cumsum(q(:,10))/sum(q(:,10));
    h(l)=b.line(a,[0;x],[0;y],cc{l},sty{l},mk{l},3*l:26:height(q),1.12);
    T=[T;[q(:,[1 4 5]) x q(:,[7 10]) y]];
end
set(a,'XLim',[0 179],'XTick',0:30:170,'YLim',[-1 105],'YTick',0:25:100)
b.key(a,h,law);
b.data('c',T,'law anchor36 anchor31 rank total unresolved cumulative_pct')
a=b.ax('d',2,2,'','M36 mass minus sample (pp)',[17.7 3.6 9 9.5]);
A=b.read("results/stability/T_I/selection.csv");M=A(A(:,2)==18,4);clr={K.gray,K.purple,K.navy};T=[];
plot(a,[.5 3.5],[0 0],'-','Color',K.axis,'LineWidth',.89);
for k=1:3
    z=Q(Q(:,2)==2*k-1,:);x=(1:3)'+.205*(k-2);
    y=100*(z(:,13:14)-M);b.range(a,x,y(:,1),y(:,2),clr{k},1.32);
    h(k)=b.dot(a,x,y(:,1),clr{k},mk{k},4.65,'white');
    T=[T;[z(:,[1 3 5]) M x y]];
end
set(a,'XLim',[.5 3.5],'XTick',1:3,'XTickLabel',law,'YLim',[-4.15 3.05],'YTick',-4:1:3)
b.key(a,h,{'8','64','Continuous'});
b.data('d',T,'law grid prefix sample x lower_pp upper_pp')
b.finish()
end
