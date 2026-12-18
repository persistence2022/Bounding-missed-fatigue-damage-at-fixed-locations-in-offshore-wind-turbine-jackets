function fj_figshares(c,id)
b=fj_plate(c,id,3,61);K=b.c;
p="results/mapping/allshares/";N=b.read(p+"nodes.csv");S=b.read(p+"summary.csv");
C=b.read(p+"cases.csv");W=b.read(p+"strict.csv");E=b.read(p+"extrema.csv");
n=[8 16 32 64];delta={'8 to 16','16 to 32','32 to 64'};h=gobjects(1,3);
tone={K.purple,K.navy,K.green};pt={'d','o','s'};
a=b.ax('a',1,1,'Angles per end','Possible first choices (%)',[16.9 4 9 12.6]);T=[];
for j=1:4
    r=N(N(:,3)==n(j)&N(:,6)==1,:);ends=ceil(r(:,5)/256);classes=[13 18 52];
    assert(all(ismember(ends,classes)))
    for k=1:3
        x=j+.206*(k-2);count=nnz(ends==classes(k));y=count*100/height(r);
        b.range(a,x,0,y,tone{k},1.6);h(k)=b.dot(a,x,y,tone{k},pt{k},4.7);
        b.mark(a,x,y+7.58,string(count),K.ink,'center',8.4);
        T=[T;n(j) classes(k) count height(r) x y];
    end
end
set(a,'XLim',[.49 4.48],'XTick',1:4,'XTickLabel',string(n),'YLim',[-3 101],'YTick',0:20:100)
b.key(a,h,{'M29','M36','M31'});b.data('a',T,'grid section count total x percent');
a=b.ax('b',2,1,'','Candidate pairs',[16.8 3.9 9 10.3]);T=[];clr={K.navy,K.purple,K.gray};
for j=1:3
    v=C(C(:,3)==n(j),11);kinds=[1 2 0];
    for k=1:3
        x=j+.205*(k-2);y=nnz(v==kinds(k));
        b.range(a,x,0,y,clr{k},2.4);h(k)=b.dot(a,x,y,clr{k},pt{k},4.7);
        b.mark(a,x,y+53,string(y),K.ink,'center',8.4);
        T=[T;n(j) kinds(k) height(v) x y];
    end
end
set(a,'XLim',[.47 3.53],'XTick',1:3,'XTickLabel',delta,'YLim',[-21 650],'YTick',0:150:600)
b.key(a,h,{'Strict','Tie only','Excluded'});b.data('b',T,'grid status total x count');
a=b.ax('c',1,2,'Dynamic loss change (pp)','',[20.9 3.7]);T=[];
paths=[52 13;52 18;52 52;13 18;18 13;18 18;13 52;18 52];
labels={'31 to 29','31 to 36','31 to 31','29 to 36','36 to 29','36 to 36','29 to 31','36 to 31'};
b.band(a,-100*E(1,3),100*E(1,3),[.45 8.55],K.panel);
plot(a,[0 0],[.45 8.55],':','Color',K.axis,'LineWidth',.7);
clr={K.red,K.navy,K.green};
for j=1:8
    u=C(all(C(:,7:8)==paths(j,:),2)&C(:,11)>0,:);x=100*[min(u(:,16)) max(u(:,17))];y=9-j;
    assert(numel(unique(u(:,9)))==1);k=2-u(1,9);
    b.range(a,y,x(1),x(2),clr{k},1.73,true);
    if diff(x)>2.9
        h(k)=b.dot(a,x,[y y],clr{k},pt{k},3.9);
    else
        b.dot(a,x,[y y],clr{k},'|',4.75);
    end
    T=[T;paths(j,:) height(u) y u(1,9) x];
end
set(a,'XLim',[-39 39],'XTick',-30:15:30,'YLim',[.43 8.57],'YTick',1:8,'YTickLabel',fliplr(labels))
b.key(a,h,{'Exit M31','Other','Enter M31'});b.data('c',T,'from_section to_section count y class lower_pp upper_pp');
a=b.ax('d',2,2,'','Absolute change (pp)',[16.8 3.9 9 10.3]);T=[];
b.band(a,.49,3.51,[100*E(1,3) 100*E(2,2)],K.panel);
tone={K.navy,K.purple,K.green};pt={'o','s','^'};
for k=1:3
    r=S(S(:,1)==k,:);x=(1:3)'+.22*(k-2);
    b.dot(a,x,r(:,9)*100,tone{k},pt{k},4.85,'white');
    h(k)=b.dot(a,x,r(:,10)*100,tone{k},pt{k},4.85);
    T=[T;r(:,1:2) x 100*r(:,9:11)];
end
b.mark(a,2,14.22,'Excluded interval',K.ink,'center',8.38,'bold');
set(a,'XLim',[.49 3.51],'XTick',1:3,'XTickLabel',delta,'YLim',[-.73 29],'YTick',0:5:25)
b.key(a,h,{'Air','CP','Free'});b.data('d',T,'law grid x other_upper_pp switch_lower_pp separation_pp');
for j=1:2
    code=["e" "f"];if j==1,lab='M36 to M36 share (%)';else,lab='M31 to M36 share (%)';end
    a=b.ax(code(j),j,3,'Mean wind speed (m/s)',lab,[17.2 4 9 13]);
    r=W(E(j,4),:);z=C(r(1),:);assert(r(1)==E(j,5)&&r(2)==E(j,6)&&z(2)==2&&z(3)==8)
    m=100*reshape(r(9:end),3,11)';x=(4:2:24)';
    f=bar(a,x,m,.69,'stacked','LineWidth',.36,'EdgeColor','white');
    clr={K.navy,K.aqua,K.purple};
    for k=1:3,f(k).FaceColor=clr{k};end
    set(a,'XLim',[2.6 25.4],'XTick',4:2:24,'YLim',[0 105],'YTick',0:25:100)
    b.key(a,f,{'R07','R08','R09'});
    b.data(code(j),[x m repmat([z(1) 100*r(7:8) mod(z(5:6)-1,256)*360/256],11,1)],...
        'wind_m_s R07_pct R08_pct R09_pct case_id lower_pp upper_pp theta_old theta_new')
end
b.finish()
end
